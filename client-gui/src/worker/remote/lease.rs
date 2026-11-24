use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
    mpsc,
};
use std::time::{Duration, Instant};

use serde::Deserialize;
use ureq::{Agent, Body, http::Response, typestate::WithBody};

use super::{Remote, check_stop, log, success, transfer};
use crate::worker::Event;

const POLL_INTERVAL: Duration = Duration::from_millis(100);
const REQUEST_TIMEOUT: Duration = Duration::from_secs(2);

#[derive(Clone, Copy)]
pub(super) enum Stage {
    Alignment,
    Pileup,
}

impl Stage {
    fn route(self) -> &'static str {
        match self {
            Self::Alignment => "alignment",
            Self::Pileup => "pileup",
        }
    }
}

#[derive(Deserialize)]
struct ClaimResponse {
    task: Option<usize>,
    lease: Option<String>,
    ttl_seconds: Option<u64>,
    #[serde(default)]
    finished: bool,
    #[serde(default)]
    files: Vec<String>,
}

pub(super) enum Claim {
    Wait,
    Finished,
    Active(LeasedTask),
}

pub(super) struct LeasedTask {
    pub id: usize,
    pub files: Vec<String>,
    token: String,
    ttl: Duration,
    confirmed: Instant,
}

#[derive(Clone)]
pub(super) struct Lease {
    token: String,
    lost: Arc<AtomicBool>,
    pub stop: Arc<AtomicBool>,
}

impl Lease {
    fn lose(&self) {
        self.lost.store(true, Ordering::Release);
        self.stop.store(true, Ordering::Release);
    }

    pub(super) fn token(&self) -> &str {
        &self.token
    }
}

pub(super) fn lease_result<T>(
    lease: Option<&Lease>,
    result: Result<T, ureq::Error>,
) -> Result<T, ureq::Error> {
    if let (Some(lease), Err(ureq::Error::StatusCode(412))) = (lease, &result) {
        lease.lose();
    }
    result
}

pub(super) struct Scheduler<'a> {
    pub remote: &'a Remote,
    pub agent: &'a Agent,
    pub worker: &'a str,
    pub instance: &'a str,
    pub batch: &'a str,
    pub stage: Stage,
}

impl Scheduler<'_> {
    pub(super) fn claim(&self, stop: &AtomicBool) -> Result<Claim, String> {
        let url = format!("{}/{}/claim", self.worker, self.stage.route());
        let (body, confirmed) = transfer(stop, "claim a job", || {
            let confirmed = Instant::now();
            let mut response = success(
                self.post(&url)
                    .config()
                    .timeout_global(Some(REQUEST_TIMEOUT))
                    .build()
                    .send_empty()?,
            )?;
            let bytes = response
                .body_mut()
                .with_config()
                .limit(4 * 1024 * 1024)
                .read_to_vec()?;
            Ok((bytes, confirmed))
        })?;
        let response: ClaimResponse = serde_json::from_slice(&body)
            .map_err(|error| format!("Invalid server claim: {error}"))?;
        match (response.task, response.lease, response.ttl_seconds) {
            (None, None, None) if response.files.is_empty() => Ok(if response.finished {
                Claim::Finished
            } else {
                Claim::Wait
            }),
            (Some(id), Some(token), Some(ttl))
                if !response.finished
                    && !token.is_empty()
                    && token
                        .bytes()
                        .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-')
                    && (3..=86400).contains(&ttl) =>
            {
                Ok(Claim::Active(LeasedTask {
                    id,
                    files: response.files,
                    token,
                    ttl: Duration::from_secs(ttl),
                    confirmed,
                }))
            }
            _ => Err("Server returned an invalid job lease.".into()),
        }
    }

    pub(super) fn work(
        &self,
        task: &LeasedTask,
        events: &mpsc::Sender<Event>,
        stop: &AtomicBool,
        work: impl FnOnce(&Lease) -> Result<(), String>,
    ) -> Result<(), String> {
        let lease = Lease {
            token: task.token.clone(),
            lost: Arc::new(AtomicBool::new(false)),
            stop: Arc::new(AtomicBool::new(stop.load(Ordering::Relaxed))),
        };
        let result = std::thread::scope(|scope| {
            let (done, finished) = mpsc::channel();
            scope.spawn(|| self.heartbeat(task, &lease, stop, finished));
            let result = work(&lease);
            let _ = done.send(());
            result
        });
        match result {
            Ok(()) => Ok(()),
            Err(error) => {
                let _ = self.update("release", task.id, &lease);
                check_stop(stop).map_err(|error| error.to_string())?;
                if lease.lost.load(Ordering::Acquire) {
                    log(
                        events,
                        format!("Lease lost for {} job {}", self.stage.route(), task.id),
                    );
                    Ok(())
                } else {
                    Err(error)
                }
            }
        }
    }

    fn heartbeat(
        &self,
        task: &LeasedTask,
        lease: &Lease,
        user_stop: &AtomicBool,
        finished: mpsc::Receiver<()>,
    ) {
        let mut deadline = task.confirmed + task.ttl;
        let interval = task.ttl / 3;
        let mut renew = task.confirmed + interval;
        loop {
            if user_stop.load(Ordering::Relaxed) {
                lease.stop.store(true, Ordering::Release);
                return;
            }
            if lease.stop.load(Ordering::Acquire) {
                return;
            }
            let now = Instant::now();
            if now >= deadline {
                lease.lose();
                return;
            }
            if now >= renew {
                match self.update("renew", task.id, lease) {
                    Ok(_) => {
                        deadline = now + task.ttl;
                        renew = now + interval;
                    }
                    Err(ureq::Error::StatusCode(412)) => return,
                    Err(_) => renew = now + Duration::from_secs(1).min(interval),
                }
            }
            if !matches!(
                finished.recv_timeout(POLL_INTERVAL),
                Err(mpsc::RecvTimeoutError::Timeout)
            ) {
                return;
            }
        }
    }

    fn post(&self, url: &str) -> ureq::RequestBuilder<WithBody> {
        self.agent
            .post(url)
            .header("Authorization", &self.remote.authorization)
            .header("X-Kira-Solid-Batch", self.batch)
            .header("X-Kira-Solid-Client", self.instance)
    }

    fn update(
        &self,
        action: &str,
        task: usize,
        lease: &Lease,
    ) -> Result<Response<Body>, ureq::Error> {
        let url = format!("{}/{}/{action}/{task}", self.worker, self.stage.route());
        lease_result(
            Some(lease),
            self.post(&url)
                .config()
                .timeout_global(Some(REQUEST_TIMEOUT))
                .build()
                .header("X-Kira-Solid-Lease", lease.token())
                .send_empty()
                .and_then(success),
        )
    }
}
