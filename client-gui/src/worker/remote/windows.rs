use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io;
use std::path::Path;
use std::sync::mpsc::Sender;

use super::{Event, is_window_file};

pub(super) struct WindowCache<'a> {
    directory: &'a Path,
    sizes: BTreeMap<String, u64>,
}

impl<'a> WindowCache<'a> {
    pub(super) fn new(directory: &'a Path) -> Self {
        Self {
            directory,
            sizes: BTreeMap::new(),
        }
    }

    pub(super) fn prepare(
        &mut self,
        files: &[String],
        events: &Sender<Event>,
        mut download: impl FnMut(&str, &Path) -> Result<u64, String>,
    ) -> Result<(), String> {
        let required: BTreeSet<_> = files.iter().map(String::as_str).collect();
        if required.len() != files.len() || !required.iter().all(|name| is_window_file(name)) {
            return Err("Invalid genomic window files in pileup claim.".into());
        }
        for (name, _) in self
            .sizes
            .extract_if(.., |name, _| !required.contains(name.as_str()))
        {
            if let Err(error) = fs::remove_file(self.directory.join(&name))
                && error.kind() != io::ErrorKind::NotFound
            {
                return Err(format!("Could not evict {name}: {error}"));
            }
        }
        for name in files {
            let path = self.directory.join(name);
            let cached = self.sizes.get(name).copied().filter(|size| {
                fs::symlink_metadata(&path).is_ok_and(|meta| meta.is_file() && meta.len() == *size)
            });
            let (action, bytes) = if let Some(size) = cached {
                ("reused", size)
            } else {
                self.sizes.remove(name);
                let parent = path.parent().unwrap();
                fs::create_dir_all(parent).map_err(|error| error.to_string())?;
                let partial = tempfile::NamedTempFile::new_in(parent)
                    .map_err(|error| format!("Cannot create temporary BAM for {name}: {error}"))?;
                let size = download(name, partial.path())?;
                partial
                    .persist(&path)
                    .map_err(|error| format!("Cannot publish {name}: {error}"))?;
                self.sizes.insert(name.clone(), size);
                ("downloaded", size)
            };
            let _ = events.send(Event::Log {
                message: format!("Window BAM {action}: {name} ({bytes} bytes)"),
                detailed: true,
            });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reuses_only_completed_windows_shared_by_successive_claims() {
        let root = tempfile::tempdir().unwrap();
        let mut cache = WindowCache::new(root.path());
        let (events, _) = std::sync::mpsc::channel();
        let first = String::from("coordinate/w_0_0.bam");
        let shared = String::from("coordinate/w_0_1.bam");
        let last = String::from("coordinate/w_0_2.bam");
        let mut requests = Vec::new();
        let mut download = |name: &str, path: &Path| {
            requests.push(name.to_string());
            fs::write(path, name).unwrap();
            Ok(name.len() as u64)
        };
        cache
            .prepare(&[first.clone(), shared.clone()], &events, &mut download)
            .unwrap();
        cache
            .prepare(&[shared.clone(), last.clone()], &events, &mut download)
            .unwrap();
        assert!(!root.path().join(&first).exists());
        assert_eq!(
            fs::read_to_string(root.path().join(&shared)).unwrap(),
            shared
        );
        assert_eq!(requests, [first.clone(), shared.clone(), last.clone()]);
        fs::remove_file(root.path().join(&last)).unwrap();
        fs::write(root.path().join(&shared), b"cut").unwrap();
        let mut refreshed = Vec::new();
        cache
            .prepare(&[shared.clone(), last.clone()], &events, |name, path| {
                refreshed.push(name.to_string());
                fs::write(path, name).unwrap();
                Ok(name.len() as u64)
            })
            .unwrap();
        assert_eq!(refreshed, [shared, last]);
    }

    #[test]
    fn rejects_partial_transfers_and_does_not_trust_files_from_another_run() {
        let root = tempfile::tempdir().unwrap();
        let (events, _) = std::sync::mpsc::channel();
        let files = [String::from("w_0_0.bam")];
        let path = root.path().join(&files[0]);
        let mut cache = WindowCache::new(root.path());
        let failed = cache.prepare(&files, &events, |_, temporary| {
            fs::write(temporary, b"part").unwrap();
            Err("Interrupted".into())
        });
        assert!(failed.is_err());
        assert_eq!(fs::read_dir(root.path()).unwrap().count(), 0);
        cache
            .prepare(&files, &events, |_, temporary| {
                fs::write(temporary, b"previous batch").unwrap();
                Ok(14)
            })
            .unwrap();
        let mut next = WindowCache::new(root.path());
        next.prepare(&files, &events, |_, temporary| {
            fs::write(temporary, b"new").unwrap();
            Ok(3)
        })
        .unwrap();
        assert_eq!(fs::read(path).unwrap(), b"new");
    }
}
