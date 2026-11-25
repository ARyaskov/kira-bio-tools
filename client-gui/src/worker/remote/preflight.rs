use std::collections::BTreeMap;
use std::fmt::Write;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek};
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::atomic::AtomicBool;
use std::time::Duration;

use serde::Deserialize;
use serde_json::Value;
use sha2::{Digest, Sha256};

use super::{Config, check_stop};
use crate::worker::resources::Limits;

#[derive(Clone, Deserialize, PartialEq, Eq)]
pub(super) struct Preflight {
    kira_bt_version: String,
    reference_sha256: String,
    reference_fai_sha256: Option<String>,
    index_sha256: Option<String>,
    parameters_sha256: String,
    ploidy_sha256: Option<String>,
}

impl Preflight {
    pub(super) fn validate(&self) -> Result<(), String> {
        if self.kira_bt_version.is_empty()
            || ![
                Some(self.reference_sha256.as_str()),
                self.reference_fai_sha256.as_deref(),
                self.index_sha256.as_deref(),
                Some(self.parameters_sha256.as_str()),
                self.ploidy_sha256.as_deref(),
            ]
            .into_iter()
            .flatten()
            .all(|digest| digest.len() == 64 && digest.bytes().all(|byte| byte.is_ascii_hexdigit()))
        {
            return Err("The server returned invalid SOLID input verification data. Ask the operator to check the prepared batch.".into());
        }
        Ok(())
    }

    pub(super) fn same_reference_and_version(&self, other: &Self) -> bool {
        self.kira_bt_version == other.kira_bt_version
            && self.reference_sha256 == other.reference_sha256
            && self.reference_fai_sha256 == other.reference_fai_sha256
    }

    pub(super) fn verify_version(
        &self,
        config: &Config,
        root: &Path,
        stop: &AtomicBool,
    ) -> Result<(), String> {
        let reported = probe(config, root, stop, |command| {
            command.arg("--version");
        })?;
        if reported != format!("kira-bt {}", self.kira_bt_version) {
            return Err(format!(
                "The kira-bt version does not match the server job. Expected kira-bt {}, found \"{}\" at {}. Select the matching kira-bt executable in Settings.",
                self.kira_bt_version,
                reported,
                config.executable.display()
            ));
        }
        Ok(())
    }

    pub(super) fn verify_manifest(
        &self,
        mut manifest: Value,
        alignment: bool,
    ) -> Result<Value, String> {
        let mismatch = || {
            "SOLID parameters do not match the server assignment. Ask the operator to verify the prepared batch and restart the task.".to_owned()
        };
        if manifest.get("kira_bt_version").and_then(Value::as_str)
            != Some(self.kira_bt_version.as_str())
            || manifest.get("reference_sha256").and_then(Value::as_str)
                != Some(self.reference_sha256.as_str())
            || manifest.get("reference_fai_sha256").and_then(Value::as_str)
                != self.reference_fai_sha256.as_deref()
            || (alignment
                && manifest.get("index_sha256").and_then(Value::as_str)
                    != self.index_sha256.as_deref())
            || (!alignment
                && manifest.pointer("/ploidy/sha256").and_then(Value::as_str)
                    != self.ploidy_sha256.as_deref())
        {
            return Err(mismatch());
        }
        if manifest.get("parameters_sha256").and_then(Value::as_str)
            != Some(self.parameters_sha256.as_str())
        {
            return Err(mismatch());
        }
        manifest.sort_all_objects();
        let fields: BTreeMap<_, _> = manifest
            .as_object()
            .ok_or_else(mismatch)?
            .iter()
            .filter(|(key, _)| {
                key.as_str() != "parameters_sha256"
                    && !(alignment && matches!(key.as_str(), "sealed" | "jobs"))
            })
            .collect();
        let bytes = serde_json::to_vec(&fields).map_err(|error| error.to_string())?;
        if hex_digest(&Sha256::digest(bytes)) != self.parameters_sha256 {
            return Err(mismatch());
        }
        Ok(manifest)
    }

    pub(super) fn verify_alignment(
        config: &Config,
        root: &Path,
        stop: &AtomicBool,
    ) -> Result<(), String> {
        probe(config, root, stop, |command| {
            command
                .args(["solid-jobs", "check-alignment", "--jobs"])
                .arg(root)
                .arg("--reference")
                .arg(&config.reference);
            if let Some(index) = &config.index {
                command.arg("--index").arg(index);
            }
        })?;
        Ok(())
    }

    pub(super) fn verify_pileup_files(
        &self,
        config: &Config,
        root: &Path,
        stop: &AtomicBool,
    ) -> Result<(), String> {
        verify_file(
            &config.reference,
            Some(&self.reference_sha256),
            "reference FASTA",
            "Select the matching Reference FASTA in Settings.",
            stop,
        )?;
        let mut fai_path = config.reference.as_os_str().to_owned();
        fai_path.push(".fai");
        verify_file(
            Path::new(&fai_path),
            self.reference_fai_sha256.as_deref(),
            "reference FASTA index (.fai)",
            "Use the matching FASTA and .fai files for this server job.",
            stop,
        )?;
        verify_file(
            &root.join("ploidy.txt"),
            self.ploidy_sha256.as_deref(),
            "ploidy file",
            "Ask the operator to check the prepared batch.",
            stop,
        )
    }
}

pub(super) fn read_manifest(path: &Path) -> Result<Value, String> {
    let file =
        File::open(path).map_err(|error| format!("Could not open {}: {error}", path.display()))?;
    serde_json::from_reader(BufReader::new(file))
        .map_err(|error| format!("Invalid server manifest {}: {error}", path.display()))
}

fn verify_file(
    path: &Path,
    expected: Option<&str>,
    label: &str,
    correction: &str,
    stop: &AtomicBool,
) -> Result<(), String> {
    let found = match File::open(path) {
        Ok(mut file) => {
            let mut hash = Sha256::new();
            let mut buffer = vec![0; 1 << 20];
            loop {
                check_stop(stop).map_err(|error| error.to_string())?;
                let read = file.read(&mut buffer).map_err(|error| {
                    format!(
                        "Could not verify the {label} at {}: {error}. {correction}",
                        path.display()
                    )
                })?;
                if read == 0 {
                    break;
                }
                hash.update(&buffer[..read]);
            }
            Some(hex_digest(&hash.finalize()))
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => None,
        Err(error) => {
            return Err(format!(
                "Could not open the {label} at {}: {error}. {correction}",
                path.display()
            ));
        }
    };
    if found.as_deref() != expected {
        return Err(format!(
            "The {label} does not match the server job at {}. Expected {}, found {}. {correction}",
            path.display(),
            expected.unwrap_or("no file"),
            found.as_deref().unwrap_or("no file"),
        ));
    }
    Ok(())
}

fn hex_digest(digest: &[u8]) -> String {
    let mut output = String::with_capacity(digest.len() * 2);
    for byte in digest {
        write!(output, "{byte:02x}").expect("strings accept formatted bytes");
    }
    output
}

fn probe(
    config: &Config,
    root: &Path,
    stop: &AtomicBool,
    args: impl FnOnce(&mut Command),
) -> Result<String, String> {
    let error =
        |error: io::Error| format!("Could not verify {}: {error}", config.executable.display());
    check_stop(stop).map_err(error)?;
    let limits = Limits::new(config.cpu_percent, config.ram_percent).map_err(error)?;
    let mut command = limits.command(&config.executable);
    args(&mut command);
    let mut stdout = tempfile::tempfile_in(root).map_err(error)?;
    let mut stderr = tempfile::tempfile_in(root).map_err(error)?;
    command
        .env_remove("KIRA_SOLID_SERVER_TOKEN")
        .stdin(Stdio::null())
        .stdout(stdout.try_clone().map_err(error)?)
        .stderr(stderr.try_clone().map_err(error)?);
    let mut child = limits.spawn(command).map_err(error)?;
    let status = loop {
        if let Some(status) = child.try_wait().map_err(error)? {
            break status;
        }
        check_stop(stop).map_err(error)?;
        std::thread::sleep(Duration::from_millis(20));
    };
    let read = |file: &mut File| -> Result<String, String> {
        file.rewind().map_err(error)?;
        let mut bytes = Vec::new();
        file.take(16 * 1024)
            .read_to_end(&mut bytes)
            .map_err(error)?;
        Ok(String::from_utf8_lossy(&bytes).trim().to_owned())
    };
    if status.success() {
        return read(&mut stdout);
    }
    let message = read(&mut stderr)?;
    let message = if message.is_empty() {
        status.to_string()
    } else {
        message
    };
    Err(format!("Could not verify the server job: {message}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn alignment_checks_parameters_but_allows_new_shards_and_sealing() {
        let preflight = Preflight {
            kira_bt_version: "0.10.0".into(),
            reference_sha256: "1".repeat(64),
            reference_fai_sha256: None,
            index_sha256: None,
            ploidy_sha256: None,
            parameters_sha256: "97b9f31b8d4a72ee035ca2f67ca70a8d57d64a9975bb84430844d0f70e5bb8b3"
                .into(),
        };
        let mut manifest = json!({
            "version": 1,
            "sealed": false,
            "jobs": [],
            "settings": {"z": {"beta": 2, "alpha": 1}, "a": true},
            "index_sha256": null,
            "reference_fai_sha256": null,
            "kira_bt_version": "0.10.0",
            "reference_sha256": preflight.reference_sha256,
            "parameters_sha256": preflight.parameters_sha256,
        });
        assert!(preflight.verify_manifest(manifest.clone(), true).is_ok());
        manifest["sealed"] = true.into();
        manifest["jobs"] = json!([{"pair_count": 10}]);
        assert!(preflight.verify_manifest(manifest.clone(), true).is_ok());
        manifest["settings"]["z"]["alpha"] = 2.into();
        let error = preflight.verify_manifest(manifest, true).unwrap_err();
        assert!(error.contains("SOLID parameters do not match"));
    }
}
