use std::fs::{self, File};
use std::io::{self, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use tempfile::NamedTempFile;

use super::{RESULTS_NAME, ResultBatch, same_bytes};

const POLICY: &str = "server-verification.json";
const VOTES: &str = "verification";

#[derive(Debug, PartialEq, Serialize, Deserialize)]
struct Settings {
    percent: u8,
    workers: usize,
}

pub(super) struct Policy {
    settings: Settings,
}

impl Policy {
    pub(super) fn open(
        root: &Path,
        requested: Option<u8>,
        workers: usize,
        leased: bool,
    ) -> Result<Option<Self>> {
        let path = root.join(POLICY);
        let exists = path.try_exists()?;
        if !exists {
            ensure!(
                !root.join(VOTES).try_exists()? && !root.join("pileup").join(VOTES).try_exists()?,
                "SOLID verification policy is missing for saved votes"
            );
            if requested.unwrap_or(0) == 0 {
                return Ok(None);
            }
            ensure!(
                !has_results(root)? && !has_results(&root.join("pileup"))?,
                "SOLID verification requires a batch without accepted pileup results"
            );
        }
        ensure!(
            workers >= 3 && leased,
            "SOLID verification requires leases and at least three worker slots"
        );
        let settings = if exists {
            let settings: Settings = serde_json::from_reader(BufReader::new(File::open(path)?))?;
            ensure!(
                (1..=100).contains(&settings.percent)
                    && settings.workers == workers
                    && requested.is_none_or(|percent| percent == settings.percent),
                "SOLID verification percentage and worker count must match the saved policy"
            );
            settings
        } else {
            let percent = requested.context("missing SOLID verification percentage")?;
            ensure!(
                (1..=100).contains(&percent),
                "invalid SOLID verification percentage"
            );
            let settings = Settings { percent, workers };
            let mut file = NamedTempFile::new_in(root)?;
            serde_json::to_writer(file.as_file_mut(), &settings)?;
            file.as_file().sync_all()?;
            file.persist_noclobber(path)?;
            settings
        };
        Ok(Some(Self { settings }))
    }
}

fn has_results(root: &Path) -> Result<bool> {
    let directory = root.join(RESULTS_NAME);
    let entries = match fs::read_dir(&directory) {
        Ok(entries) => entries,
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(false),
        Err(error) => return Err(error).with_context(|| format!("read {}", directory.display())),
    };
    for entry in entries {
        let name = entry?.file_name();
        if let Some(name) = name.to_str()
            && let Some(id) = name
                .strip_suffix(".vcf")
                .or_else(|| name.strip_suffix(".bcf"))
                .and_then(|id| id.parse::<usize>().ok())
            && (name == format!("{id:08}.vcf") || name == format!("{id:08}.bcf"))
        {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_policy_protects_existing_results_and_votes() -> Result<()> {
        for child in ["", "pileup"] {
            let directory = tempfile::tempdir()?;
            let root = directory.path();
            let data = root.join(child);
            let results = data.join(RESULTS_NAME);
            fs::create_dir_all(&results)?;
            fs::write(results.join("00000000.vcf"), b"accepted")?;
            assert!(Policy::open(root, Some(25), 3, true).is_err());
            assert!(!root.join(POLICY).exists());
            assert!(Policy::open(root, None, 3, true)?.is_none());

            fs::remove_file(results.join("00000000.vcf"))?;
            let ballots = data.join(VOTES);
            fs::create_dir_all(&ballots)?;
            assert!(Policy::open(root, None, 3, true).is_err());
            assert!(Policy::open(root, Some(50), 3, true).is_err());
            assert!(!root.join(POLICY).exists());

            fs::remove_dir(ballots)?;
            assert!(Policy::open(root, Some(25), 3, true)?.is_some());
            fs::write(results.join("00000000.vcf"), b"verified")?;
            assert!(Policy::open(root, None, 3, true)?.is_some());
        }
        Ok(())
    }
}

pub(super) struct Vote {
    pub(super) worker: usize,
    pub(super) token: String,
    pub(super) path: PathBuf,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Decision {
    Pending,
    Winner(usize),
    Disagreement,
}

#[derive(Default)]
struct Ballot {
    votes: Vec<Vote>,
    decision: Option<Decision>,
}

pub(super) struct Verification {
    root: PathBuf,
    results: ResultBatch,
    ballots: Vec<Option<Ballot>>,
}

impl Verification {
    pub(super) fn open(
        root: &Path,
        batch: &str,
        results: ResultBatch,
        policy: &Policy,
        tasks: usize,
    ) -> Result<Self> {
        let root = root.join(VOTES);
        fs::create_dir_all(&root)?;
        let mut ballots: Vec<Option<Ballot>> = (0..tasks).map(|_| None).collect();
        let mut ranked: Vec<_> = (0..tasks)
            .map(|task| {
                let mut hash = Sha256::new();
                hash.update(batch.as_bytes());
                hash.update((task as u64).to_le_bytes());
                (hash.finalize(), task)
            })
            .collect();
        ranked.sort_unstable();
        for (_, task) in ranked
            .into_iter()
            .take((tasks * usize::from(policy.settings.percent)).div_ceil(100))
        {
            ballots[task] = Some(Ballot::default());
        }
        for dir in fs::read_dir(&root)? {
            let dir = dir?;
            let task = dir
                .file_name()
                .to_str()
                .and_then(|name| name.parse::<usize>().ok())
                .context("invalid saved SOLID verification range")?;
            let Some(ballot) = ballots.get_mut(task).and_then(Option::as_mut) else {
                continue;
            };
            for entry in fs::read_dir(dir.path())? {
                let entry = entry?;
                let name = entry.file_name();
                let (worker, token) = name
                    .to_str()
                    .and_then(|name| name.strip_suffix(".vcf"))
                    .and_then(|name| name.split_once('_'))
                    .context("invalid saved SOLID verification vote")?;
                let Some((token, stamp)) = token.split_once('_') else {
                    continue;
                };
                if !entry.file_type()?.is_file()
                    || results.vote_stamp(task, File::open(entry.path())?)? != stamp
                {
                    continue;
                }
                let worker = worker.parse::<usize>()?;
                ensure!(
                    worker < policy.settings.workers
                        && token.len() == 32
                        && token.bytes().all(|byte| byte.is_ascii_hexdigit())
                        && ballot.votes.len() < 3
                        && ballot.votes.iter().all(|vote| vote.worker != worker),
                    "invalid or duplicate saved SOLID verification vote"
                );
                ballot.votes.push(Vote {
                    worker,
                    token: token.to_owned(),
                    path: entry.path(),
                });
            }
            ballot.decision = Some(decide(&ballot.votes)?);
        }
        Ok(Self {
            root,
            results,
            ballots,
        })
    }

    pub(super) fn sampled(&self, task: usize) -> bool {
        self.ballots[task].is_some()
    }

    pub(super) fn votes(&self, task: usize) -> &[Vote] {
        self.ballots[task]
            .as_ref()
            .map_or(&[], |ballot| &ballot.votes)
    }

    pub(super) fn decision(&self, task: usize) -> Decision {
        self.ballots[task]
            .as_ref()
            .and_then(|ballot| ballot.decision)
            .unwrap_or(Decision::Pending)
    }

    pub(super) fn disagreement(&self, task: usize) -> bool {
        self.decision(task) == Decision::Disagreement
    }

    pub(super) fn first_disagreement(&self) -> Option<usize> {
        self.ballots.iter().position(|ballot| {
            ballot.as_ref().and_then(|ballot| ballot.decision) == Some(Decision::Disagreement)
        })
    }

    pub(super) fn accept(
        &mut self,
        task: usize,
        worker: usize,
        token: &str,
        file: NamedTempFile,
    ) -> Result<Decision> {
        let ballot = self.ballots[task]
            .as_mut()
            .context("unsampled SOLID verification task")?;
        if let Some(saved) = ballot.votes.iter().find(|vote| vote.worker == worker) {
            let copy = File::open(file.path())?;
            ensure!(
                saved.token == token && same_bytes(&copy, &File::open(&saved.path)?)?,
                "worker slot already voted on SOLID range {task}"
            );
        } else {
            let dir = self.root.join(task.to_string());
            fs::create_dir_all(&dir)?;
            let stamp = self.results.vote_stamp(task, file.reopen()?)?;
            let path = dir.join(format!("{worker}_{token}_{stamp}.vcf"));
            file.persist_noclobber(&path)?;
            ballot.votes.push(Vote {
                worker,
                token: token.to_owned(),
                path,
            });
        }
        let decision = decide(&ballot.votes)?;
        ballot.decision = Some(decision);
        Ok(decision)
    }

    pub(super) fn publish(
        &self,
        batch: &ResultBatch,
        task: usize,
        winner: usize,
        destination: &Path,
    ) -> Result<()> {
        let source = &self.votes(task)[winner].path;
        if batch.valid(task, destination)? {
            ensure!(
                same_bytes(&File::open(source)?, &File::open(destination)?)?,
                "saved SOLID range {task} differs from the verification majority"
            );
        } else {
            let mut result = NamedTempFile::new_in(destination.parent().unwrap())?;
            io::copy(&mut File::open(source)?, result.as_file_mut())?;
            batch.publish(task, result, destination)?;
        }
        Ok(())
    }
}

fn decide(votes: &[Vote]) -> Result<Decision> {
    for (index, vote) in votes.iter().enumerate() {
        for previous in &votes[..index] {
            if same_bytes(&File::open(&vote.path)?, &File::open(&previous.path)?)? {
                return Ok(Decision::Winner(index));
            }
        }
    }
    Ok(if votes.len() == 3 {
        Decision::Disagreement
    } else {
        Decision::Pending
    })
}
