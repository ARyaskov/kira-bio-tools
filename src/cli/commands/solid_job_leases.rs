use std::collections::VecDeque;
use std::time::{Duration, Instant};

use anyhow::Result;
use tiny_http::{Method, Request, Response, ResponseBox, StatusCode};

use super::{content_type, header, text};

const PILEUP_AFFINITY_GRACE: Duration = Duration::from_secs(5);

struct Lease {
    task: usize,
    client: String,
    token: String,
    until: Instant,
    started: Instant,
}

struct CachedJob {
    task: usize,
    client: String,
    until: Instant,
}

struct PileupAffinity {
    windows: Vec<Vec<(usize, u64)>>,
    cached: Vec<Option<CachedJob>>,
    defer_until: Vec<Option<Instant>>,
}

impl PileupAffinity {
    fn select(
        &mut self,
        pending: &VecDeque<usize>,
        workers: &[Option<Lease>],
        worker: usize,
        client: &str,
        now: Instant,
        ttl: Duration,
        eligible: impl Fn(usize, usize) -> bool,
    ) -> Option<usize> {
        let cached = &mut self.cached[worker];
        let previous_task = match cached.as_mut() {
            Some(previous) if previous.client == client => {
                previous.until = now + ttl;
                Some(previous.task)
            }
            _ => {
                *cached = None;
                None
            }
        };
        if pending.is_empty() {
            return None;
        }
        let peer_tasks: Vec<_> = workers
            .iter()
            .zip(&self.cached)
            .enumerate()
            .filter(|&(index, _)| index != worker)
            .filter_map(|(slot, (lease, cached))| {
                let task = if let (Some(_), Some(lease)) = (previous_task, lease) {
                    Some(lease.task)
                } else {
                    cached
                        .as_ref()
                        .filter(|cached| now < cached.until)
                        .map(|cached| cached.task)
                };
                task.map(|task| (slot, task))
            })
            .collect();
        let max_saved = previous_task.map_or(0, |previous| {
            self.windows[previous]
                .iter()
                .fold(0u64, |total, (_, bytes)| total.saturating_add(*bytes))
        });
        let mut best = None;
        for (index, &task) in pending.iter().enumerate() {
            if !eligible(worker, task) {
                continue;
            }
            let saved =
                previous_task.map_or(0, |previous| saved_bytes(&self.windows, previous, task));
            if best.is_some_and(|(_, best_saved)| saved <= best_saved) {
                continue;
            }
            let until = &mut self.defer_until[task];
            if until.is_none_or(|until| now < until)
                && peer_tasks.iter().any(|&(slot, peer)| {
                    eligible(slot, task) && saved_bytes(&self.windows, peer, task) > saved
                })
            {
                until.get_or_insert(now + PILEUP_AFFINITY_GRACE.min(ttl));
                continue;
            }
            best = Some((index, saved));
            if saved == max_saved {
                break;
            }
        }
        best.map(|(index, _)| index)
    }
}

fn saved_bytes(windows: &[Vec<(usize, u64)>], previous: usize, task: usize) -> u64 {
    windows[task]
        .iter()
        .filter(|file| windows[previous].contains(file))
        .fold(0u64, |total, (_, bytes)| total.saturating_add(*bytes))
}

pub(super) struct LeaseQueue {
    ttl: Duration,
    pending: VecDeque<usize>,
    workers: Vec<Option<Lease>>,
    receipts: Vec<Vec<(usize, String)>>,
    affinity: Option<PileupAffinity>,
    browser_task: Option<BrowserTask>,
}

struct BrowserTask {
    slot: usize,
    task: usize,
    completed_client: Option<String>,
}

impl LeaseQueue {
    pub(super) fn new(workers: usize, ttl: Duration, complete: &[bool]) -> Self {
        let mut queue = Self {
            ttl,
            pending: VecDeque::new(),
            workers: (0..workers).map(|_| None).collect(),
            receipts: Vec::new(),
            affinity: None,
            browser_task: None,
        };
        queue.discover(complete);
        queue
    }

    pub(super) fn for_pileup(
        workers: usize,
        ttl: Duration,
        complete: &[bool],
        windows: Vec<Vec<(usize, u64)>>,
    ) -> Self {
        let mut queue = Self::new(workers, ttl, complete);
        queue.affinity = Some(PileupAffinity {
            windows,
            cached: (0..workers).map(|_| None).collect(),
            defer_until: vec![None; complete.len()],
        });
        queue
    }

    pub(super) fn discover(&mut self, complete: &[bool]) {
        self.pending
            .extend((self.receipts.len()..complete.len()).filter(|&id| !complete[id]));
        self.receipts.resize_with(complete.len(), Vec::new);
    }

    pub(super) fn reserve_browser_task(&mut self, task: usize) -> usize {
        let browser = self.workers.len();
        self.workers.push(None);
        if let Some(affinity) = &mut self.affinity {
            affinity.cached.push(None);
        }
        self.browser_task = Some(BrowserTask {
            slot: browser,
            task,
            completed_client: None,
        });
        browser
    }

    pub(super) fn browser_claim(
        &mut self,
        worker: usize,
        client: &str,
        now: Instant,
    ) -> Result<Option<String>> {
        Ok(self
            .claim(worker, client, now)?
            .map(|lease| lease.token.clone()))
    }

    pub(super) fn browser_allows(&self, token: Option<&str>, client: &str, now: Instant) -> bool {
        let (Some(browser), Some(token)) = (&self.browser_task, token) else {
            return false;
        };
        (browser.completed_client.as_deref() == Some(client)
            && self.receipted(browser.slot, browser.task, token))
            || self.workers[browser.slot].as_ref().is_some_and(|lease| {
                lease.client == client && lease.token == token && now < lease.until
            })
    }

    fn claim(&mut self, worker: usize, client: &str, now: Instant) -> Result<Option<&Lease>> {
        for slot in &mut self.workers {
            if slot.as_ref().is_some_and(|lease| now >= lease.until) {
                self.pending.push_front(slot.take().unwrap().task);
            }
        }
        let eligible = |slot, task: usize| {
            self.browser_task
                .as_ref()
                .is_none_or(|browser| (slot == browser.slot) == (task == browser.task))
                && !self.receipts[task].iter().any(|(owner, _)| *owner == slot)
        };
        let index = if self.workers[worker].is_some() {
            None
        } else if let Some(affinity) = &mut self.affinity {
            affinity.select(
                &self.pending,
                &self.workers,
                worker,
                client,
                now,
                self.ttl,
                eligible,
            )
        } else {
            self.pending.iter().position(|&task| eligible(worker, task))
        };
        let slot = &mut self.workers[worker];
        if let Some(index) = index {
            let mut bytes = [0u8; 16];
            getrandom::fill(&mut bytes)
                .map_err(|error| anyhow::anyhow!("generate SOLID lease: {error}"))?;
            if let Some(affinity) = &mut self.affinity {
                affinity.cached[worker] = None;
            }
            *slot = Some(Lease {
                task: self.pending.remove(index).unwrap(),
                client: client.to_owned(),
                token: format!("{:032x}", u128::from_be_bytes(bytes)),
                until: now + self.ttl,
                started: now,
            });
        }
        if let Some(lease) = slot.as_mut().filter(|lease| lease.client == client) {
            lease.until = now + self.ttl;
            Ok(Some(lease))
        } else {
            Ok(None)
        }
    }

    pub(super) fn active_task(
        &self,
        worker: usize,
        token: Option<&str>,
        now: Instant,
    ) -> Option<usize> {
        let token = token?;
        self.workers[worker]
            .as_ref()
            .filter(|lease| lease.token == token && now < lease.until)
            .map(|lease| lease.task)
    }

    pub(super) fn active_elapsed(
        &self,
        worker: usize,
        task: usize,
        token: &str,
        now: Instant,
    ) -> Option<Duration> {
        self.workers
            .get(worker)?
            .as_ref()
            .filter(|lease| lease.token == token && lease.task == task && now < lease.until)
            .map(|lease| now.saturating_duration_since(lease.started))
    }

    pub(super) fn allows(
        &self,
        worker: usize,
        task: usize,
        token: Option<&str>,
        now: Instant,
    ) -> bool {
        let Some(token) = token else { return false };
        self.receipted(worker, task, token)
            || self.active_task(worker, Some(token), now) == Some(task)
    }

    pub(super) fn receipted(&self, worker: usize, task: usize, token: &str) -> bool {
        self.receipts.get(task).is_some_and(|receipts| {
            receipts
                .iter()
                .any(|(owner, key)| *owner == worker && key == token)
        })
    }

    pub(super) fn restore_receipt(&mut self, task: usize, worker: usize, token: String) {
        self.receipts[task].push((worker, token));
    }

    pub(super) fn finish(&mut self, worker: usize, task: usize) {
        self.finish_replica(worker, task, false);
    }

    pub(super) fn finish_replica(&mut self, worker: usize, task: usize, pending: bool) {
        let slot = &mut self.workers[worker];
        if !slot.as_ref().is_some_and(|lease| lease.task == task) {
            return;
        }
        let lease = slot.take().unwrap();
        if let Some(browser) = &mut self.browser_task
            && worker == browser.slot
        {
            browser.completed_client = Some(lease.client.clone());
        }
        if let Some(affinity) = &mut self.affinity {
            affinity.cached[worker] = Some(CachedJob {
                task,
                client: lease.client,
                until: lease.until,
            });
            affinity.defer_until[task] = None;
        }
        self.restore_receipt(task, worker, lease.token);
        if pending {
            self.pending.push_front(task);
        }
    }

    pub(super) fn endpoint(
        &mut self,
        request: &Request,
        worker: usize,
        route: &str,
        finished: bool,
        disagreement: Option<usize>,
        files: impl FnOnce(usize) -> Vec<String>,
    ) -> Result<ResponseBox> {
        if *request.method() != Method::Post {
            return Ok(text(405, "lease management requires POST"));
        }
        let now = Instant::now();
        if route == "claim" {
            let Some(client) = header(request, "X-Kira-Solid-Client").filter(|value| {
                !value.is_empty()
                    && value.len() <= 128
                    && value.bytes().all(|c| c.is_ascii_graphic())
            }) else {
                return Ok(text(400, "missing or invalid client session"));
            };
            let ttl = self.ttl.as_secs();
            let result = match self.claim(worker, client, now)? {
                Some(lease) => {
                    serde_json::json!({"task":lease.task, "lease":lease.token,"ttl_seconds":ttl,"files":files(lease.task)})
                }
                None => {
                    if let Some(task) = disagreement {
                        return Ok(text(
                            409,
                            format!(
                                "Three SOLID verification results disagree for range {task}; publication blocked"
                            ),
                        ));
                    }
                    serde_json::json!({"task":null,"finished":finished})
                }
            };
            return Ok(Response::from_data(serde_json::to_vec(&result)?)
                .with_header(content_type("application/json"))
                .boxed());
        }
        let Some((action, task)) = route
            .split_once('/')
            .and_then(|(a, id)| Some((a, id.parse::<usize>().ok()?)))
        else {
            return Ok(text(404, "unknown lease operation"));
        };
        if !matches!(action, "renew" | "release") {
            return Ok(text(404, "unknown lease operation"));
        }
        let token = header(request, "X-Kira-Solid-Lease");
        if !self.allows(worker, task, token, now) {
            return Ok(text(412, "SOLID lease expired or replaced"));
        }
        if self.active_task(worker, token, now) == Some(task) {
            if action == "renew" {
                self.workers[worker].as_mut().unwrap().until = now + self.ttl;
            } else {
                self.workers[worker] = None;
                self.pending.push_front(task);
            }
        }
        Ok(Response::empty(StatusCode(204)).boxed())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lease_latency_starts_with_each_new_attempt() -> Result<()> {
        let ttl = Duration::from_secs(5);
        let start = Instant::now();
        let mut queue = LeaseQueue::new(1, ttl, &[false]);
        let token = queue.claim(0, "first", start)?.unwrap().token.clone();
        let retry = start + ttl;
        let second_token = queue.claim(0, "second", retry)?.unwrap().token.clone();
        let now = retry + Duration::from_millis(125);
        assert!(queue.active_elapsed(0, 0, &token, now).is_none());
        assert_eq!(
            queue.active_elapsed(0, 0, &second_token, now),
            Some(Duration::from_millis(125))
        );
        queue.finish(0, 0);
        assert!(queue.active_elapsed(0, 0, &second_token, now).is_none());
        Ok(())
    }

    #[test]
    fn reserved_browser_task_survives_lease_expiry_stays_outside_desktop_queue() -> Result<()> {
        let ttl = Duration::from_secs(5);
        let start = Instant::now();
        let mut queue = LeaseQueue::new(2, ttl, &[false; 3]);
        let browser = queue.reserve_browser_task(1);
        let first = queue
            .browser_claim(browser, "first-browser", start)?
            .unwrap();
        assert_eq!(queue.active_task(browser, Some(&first), start), Some(1));
        assert!(queue.browser_allows(Some(&first), "first-browser", start));
        assert!(!queue.browser_allows(Some(&first), "second-browser", start));
        assert_eq!(queue.claim(0, "desktop-a", start)?.unwrap().task, 0);
        assert_eq!(queue.claim(1, "desktop-b", start)?.unwrap().task, 2);
        queue.finish(0, 0);
        queue.finish(1, 2);
        let expiry = start + ttl;
        assert!(queue.claim(0, "desktop-a", expiry)?.is_none());
        assert!(!queue.allows(browser, 1, Some(&first), expiry));
        let next = queue
            .browser_claim(browser, "second-browser", expiry)?
            .unwrap();
        assert_ne!(next, first);
        assert_eq!(queue.active_task(browser, Some(&next), expiry), Some(1));
        queue.finish(browser, 1);
        assert!(
            queue
                .browser_claim(browser, "second-browser", expiry)?
                .is_none()
        );
        assert!(queue.receipted(browser, 1, &next));
        assert!(queue.browser_allows(Some(&next), "second-browser", expiry));
        assert!(!queue.browser_allows(Some(&next), "first-browser", expiry));
        Ok(())
    }

    #[test]
    fn expired_work_moves_to_an_idle_worker_and_fences_the_old_owner() -> Result<()> {
        let ttl = Duration::from_secs(4);
        let start = Instant::now();
        let mut queue = LeaseQueue::new(2, ttl, &[true, false, false]);
        let first = queue.claim(0, "slow", start)?.unwrap();
        let token = first.token.clone();
        assert_eq!(first.task, 1);
        assert_eq!(queue.claim(0, "slow", start)?.unwrap().token, token);
        assert!(queue.claim(0, "other-session", start)?.is_none());
        let second = queue.claim(1, "fast", start)?.unwrap();
        let receipt = second.token.clone();
        assert_eq!(second.task, 2);
        queue.finish(1, 2);
        assert!(queue.claim(1, "fast", start)?.is_none());
        let now = start + ttl;
        assert!(!queue.allows(0, 1, Some(&token), now));
        let retry = queue.claim(1, "fast", now)?.unwrap();
        assert_eq!(retry.task, 1);
        assert_ne!(retry.token, token);
        assert!(!queue.allows(1, 1, Some(&token), now));
        assert!(queue.allows(1, 2, Some(&receipt), now));
        queue.finish(1, 2);
        assert_eq!(queue.claim(1, "fast", now)?.unwrap().task, 1);
        queue.finish(1, 1);
        queue.discover(&[true, true, true, false]);
        assert_eq!(queue.claim(0, "restarted", now)?.unwrap().task, 3);
        Ok(())
    }

    #[test]
    fn leaves_the_last_range_for_the_worker_with_all_neighboring_windows() -> Result<()> {
        let ttl = Duration::from_secs(60);
        let start = Instant::now();
        let left = (0, 100);
        let middle = (1, 200);
        let right = (2, 300);
        let mut queue = LeaseQueue::for_pileup(
            2,
            ttl,
            &[false; 3],
            vec![
                vec![left, middle],
                vec![left, middle, right],
                vec![middle, right],
            ],
        );
        assert_eq!(queue.claim(0, "left", start)?.unwrap().task, 0);
        assert_eq!(queue.claim(1, "middle", start)?.unwrap().task, 1);
        queue.finish(0, 0);
        assert!(queue.claim(0, "left", start)?.is_none());
        queue.finish(1, 1);
        assert!(queue.claim(0, "left", start)?.is_none());
        assert_eq!(queue.claim(1, "middle", start)?.unwrap().task, 2);
        Ok(())
    }

    #[test]
    fn a_reserved_range_does_not_block_other_work_or_wait_past_the_grace() -> Result<()> {
        let ttl = Duration::from_secs(60);
        let start = Instant::now();
        let small = (0, 1);
        let large = (1, 50);
        let isolated = (2, 10);
        let mut queue = LeaseQueue::for_pileup(
            2,
            ttl,
            &[false; 4],
            vec![vec![small], vec![large], vec![small, large], vec![isolated]],
        );
        assert_eq!(queue.claim(0, "early", start)?.unwrap().task, 0);
        assert_eq!(queue.claim(1, "working", start)?.unwrap().task, 1);
        queue.finish(0, 0);
        assert_eq!(queue.claim(0, "early", start)?.unwrap().task, 3);
        queue.finish(0, 3);
        assert!(queue.claim(0, "early", start)?.is_none());
        let after_grace = start + PILEUP_AFFINITY_GRACE;
        assert_eq!(queue.claim(0, "early", after_grace)?.unwrap().task, 2);
        Ok(())
    }

    #[test]
    fn scores_only_the_current_session_and_keeps_queue_order_for_equal_scores() -> Result<()> {
        let ttl = Duration::from_secs(60);
        let start = Instant::now();
        let cached = (0, 100);
        let fresh = (1, 100);
        let mut queue = LeaseQueue::for_pileup(
            1,
            ttl,
            &[false; 4],
            vec![vec![cached], vec![fresh], vec![cached], vec![cached]],
        );
        assert_eq!(queue.claim(0, "first", start)?.unwrap().task, 0);
        queue.finish(0, 0);
        assert_eq!(queue.claim(0, "first", start)?.unwrap().task, 2);
        queue.finish(0, 2);
        assert_eq!(queue.claim(0, "restarted", start)?.unwrap().task, 1);
        Ok(())
    }

    #[test]
    fn a_cold_worker_leaves_a_range_for_a_peer_with_cached_windows() -> Result<()> {
        let ttl = Duration::from_secs(60);
        let start = Instant::now();
        let cached = (0, 100);
        let unrelated = (1, 100);
        let mut queue = LeaseQueue::for_pileup(
            2,
            ttl,
            &[false; 3],
            vec![vec![cached], vec![cached], vec![unrelated]],
        );
        assert_eq!(queue.claim(0, "ready", start)?.unwrap().task, 0);
        queue.finish(0, 0);
        assert_eq!(queue.claim(1, "cold", start)?.unwrap().task, 2);
        queue.finish(1, 2);
        assert!(queue.claim(1, "restarted", start)?.is_none());
        assert_eq!(queue.claim(0, "ready", start)?.unwrap().task, 1);
        Ok(())
    }
}
