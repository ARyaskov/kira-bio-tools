use std::collections::VecDeque;
use std::time::{Duration, Instant};

use anyhow::Result;
use tiny_http::{Method, Request, Response, ResponseBox, StatusCode};

use super::{content_type, header, text};

struct Lease {
    task: usize,
    client: String,
    token: String,
    until: Instant,
}

pub(super) struct LeaseQueue {
    ttl: Duration,
    pending: VecDeque<usize>,
    workers: Vec<Option<Lease>>,
    receipts: Vec<Option<(usize, String)>>,
}

impl LeaseQueue {
    pub(super) fn new(workers: usize, ttl: Duration, complete: &[bool]) -> Self {
        let mut queue = Self {
            ttl,
            pending: VecDeque::new(),
            workers: (0..workers).map(|_| None).collect(),
            receipts: Vec::new(),
        };
        queue.discover(complete);
        queue
    }

    pub(super) fn discover(&mut self, complete: &[bool]) {
        self.pending
            .extend((self.receipts.len()..complete.len()).filter(|&id| !complete[id]));
        self.receipts.resize_with(complete.len(), || None);
    }

    fn claim(&mut self, worker: usize, client: &str, now: Instant) -> Result<Option<&Lease>> {
        for slot in &mut self.workers {
            if slot.as_ref().is_some_and(|lease| now >= lease.until) {
                self.pending.push_front(slot.take().unwrap().task);
            }
        }
        let slot = &mut self.workers[worker];
        if slot.is_none() && !self.pending.is_empty() {
            let mut bytes = [0u8; 16];
            getrandom::fill(&mut bytes)
                .map_err(|error| anyhow::anyhow!("generate SOLID lease: {error}"))?;
            *slot = Some(Lease {
                task: self.pending.pop_front().unwrap(),
                client: client.to_owned(),
                token: format!("{:032x}", u128::from_be_bytes(bytes)),
                until: now + self.ttl,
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

    pub(super) fn allows(
        &self,
        worker: usize,
        task: usize,
        token: Option<&str>,
        now: Instant,
    ) -> bool {
        let Some(token) = token else { return false };
        self.receipts
            .get(task)
            .and_then(Option::as_ref)
            .is_some_and(|(owner, key)| *owner == worker && key == token)
            || self.active_task(worker, Some(token), now) == Some(task)
    }

    pub(super) fn finish(&mut self, worker: usize, task: usize) {
        if self.receipts[task].is_none() {
            let lease = self.workers[worker]
                .take()
                .expect("completed task has an active lease");
            self.receipts[task] = Some((worker, lease.token));
        }
    }

    pub(super) fn endpoint(
        &mut self,
        request: &Request,
        worker: usize,
        route: &str,
        finished: bool,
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
                None => serde_json::json!({"task":null,"finished":finished}),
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
        if !self.allows(worker, task, header(request, "X-Kira-Solid-Lease"), now) {
            return Ok(text(412, "SOLID lease expired or replaced"));
        }
        if self.receipts[task].is_none() {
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
}
