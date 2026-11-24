use serde::{Deserialize, Serialize, de::DeserializeOwned};
use std::fs::{self, File};
use std::io::{self, BufReader, Write};
use std::path::Path;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    pub dark: bool,
    pub verbose: bool,
    pub job_directory: String,
    pub server_url: String,
    pub server_work_directory: String,
    pub reference_path: String,
    pub index_path: String,
    pub executable_path: String,
    pub worker_index: String,
    pub worker_count: String,
}

impl Default for Settings {
    fn default() -> Self {
        let command = if cfg!(windows) {
            "kira-bt.exe"
        } else {
            "kira-bt"
        };
        let executable_path = std::env::current_exe()
            .ok()
            .map(|path| path.with_file_name(command))
            .filter(|path| path.is_file())
            .map_or_else(
                || command.to_owned(),
                |path| path.to_string_lossy().into_owned(),
            );
        Self {
            dark: false,
            verbose: false,
            job_directory: String::new(),
            server_url: String::new(),
            server_work_directory: String::new(),
            reference_path: String::new(),
            index_path: String::new(),
            executable_path,
            worker_index: "0".to_owned(),
            worker_count: "1".to_owned(),
        }
    }
}

#[derive(Serialize, Deserialize)]
pub struct RunRecord {
    pub genome: String,
    pub sample: String,
    pub started: String,
    pub seconds: u64,
    pub status: String,
}

pub fn load<T: Default + DeserializeOwned>(path: &Path) -> Result<T, String> {
    match File::open(path) {
        Ok(file) => {
            serde_json::from_reader(BufReader::new(file)).map_err(|error| error.to_string())
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(T::default()),
        Err(error) => Err(error.to_string()),
    }
}

pub fn save(path: &Path, value: &impl Serialize) -> io::Result<()> {
    let directory = path.parent().unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(directory)?;
    let mut file = tempfile::NamedTempFile::new_in(directory)?;
    serde_json::to_writer_pretty(&mut file, value)?;
    writeln!(file)?;
    file.as_file().sync_all()?;
    file.persist(path).map_err(|error| error.error)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preferences_round_trip_and_replace() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("settings.json");
        assert!(!load::<Settings>(&path).unwrap().dark);
        let mut settings = Settings {
            dark: true,
            ..Settings::default()
        };
        save(&path, &settings).unwrap();
        settings.verbose = true;
        save(&path, &settings).unwrap();
        let restored: Settings = load(&path).unwrap();
        assert!(restored.dark && restored.verbose);
    }
}
