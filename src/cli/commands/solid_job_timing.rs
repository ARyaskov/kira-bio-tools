use std::fs::File;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Duration;

use anyhow::Result;
use serde::{Deserialize, Serialize};
use tempfile::NamedTempFile;

use super::RESULTS_NAME;

#[derive(Clone, Copy, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub(super) enum TimingSource {
    LocalCompute,
    RemoteCompute,
    LeaseToResult,
    AssignmentToResult,
}

impl TimingSource {
    pub(super) fn as_str(self) -> &'static str {
        match self {
            Self::LocalCompute => "local_compute",
            Self::RemoteCompute => "remote_compute",
            Self::LeaseToResult => "lease_to_result",
            Self::AssignmentToResult => "assignment_to_result",
        }
    }
}

#[derive(Serialize, Deserialize)]
pub(super) struct JobTiming {
    pub(super) worker: usize,
    pub(super) source: TimingSource,
    pub(super) elapsed_ms: u64,
}

impl JobTiming {
    pub(super) fn elapsed(worker: usize, source: TimingSource, duration: Duration) -> Self {
        Self {
            worker,
            source,
            elapsed_ms: u64::try_from(duration.as_millis()).unwrap_or(u64::MAX),
        }
    }
}

fn location(root: &Path, task: usize, replica: Option<usize>) -> PathBuf {
    let name = match replica {
        Some(worker) => format!("{task:08}.timing.{worker}.json"),
        None => format!("{task:08}.timing.json"),
    };
    root.join(RESULTS_NAME).join(name)
}

fn load(path: &Path) -> Result<Option<JobTiming>> {
    let input = match File::open(path) {
        Ok(file) => file,
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(error.into()),
    };
    Ok(Some(serde_json::from_reader(input.take(4096))?))
}

fn save(path: &Path, timing: JobTiming, replace: bool) -> Result<()> {
    let mut temp = NamedTempFile::new_in(path.parent().unwrap())?;
    serde_json::to_writer(temp.as_file_mut(), &timing)?;
    temp.write_all(b"\n")?;
    if replace {
        temp.persist(path)?;
    } else if let Err(error) = temp.persist_noclobber(path)
        && error.error.kind() != io::ErrorKind::AlreadyExists
    {
        return Err(error.into());
    }
    Ok(())
}

pub(super) fn read(root: &Path, task: usize) -> Result<Option<JobTiming>> {
    load(&location(root, task, None))
}

pub(super) fn record_local(root: &Path, task: usize, worker: usize, elapsed: Duration) {
    record(
        root,
        task,
        None,
        JobTiming::elapsed(worker, TimingSource::LocalCompute, elapsed),
    );
}

pub(super) fn record(root: &Path, task: usize, replica: Option<usize>, timing: JobTiming) {
    if let Err(error) = save(&location(root, task, replica), timing, replica.is_none()) {
        eprintln!("[KIRA_SOLID] failed to record timing for job {task}: {error}");
    }
}

pub(super) fn publish_replica(root: &Path, task: usize, worker: usize) {
    match load(&location(root, task, Some(worker))) {
        Ok(Some(timing)) => {
            if let Err(error) = save(&location(root, task, None), timing, false) {
                eprintln!("[KIRA_SOLID] failed to record timing for job {task}: {error}");
            }
        }
        Ok(None) => {}
        Err(error) => eprintln!("[KIRA_SOLID] failed to read timing for job {task}: {error}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn winning_replica_timing_is_independent_of_earlier_attempts() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let root = directory.path();
        std::fs::create_dir(root.join(RESULTS_NAME))?;
        assert!(read(root, 0)?.is_none());
        for (worker, elapsed_ms) in [(1, 12), (2, 55)] {
            record(
                root,
                0,
                Some(worker),
                JobTiming {
                    worker,
                    source: TimingSource::RemoteCompute,
                    elapsed_ms,
                },
            );
        }
        assert!(read(root, 0)?.is_none());
        publish_replica(root, 0, 2);
        publish_replica(root, 0, 1);
        let accepted = read(root, 0)?.unwrap();
        assert_eq!(
            (
                accepted.worker,
                accepted.elapsed_ms,
                accepted.source.as_str()
            ),
            (2, 55, "remote_compute")
        );
        record_local(root, 1, 0, Duration::from_millis(32));
        let local = read(root, 1)?.unwrap();
        assert_eq!(
            (local.worker, local.elapsed_ms, local.source.as_str()),
            (0, 32, "local_compute")
        );
        Ok(())
    }
}
