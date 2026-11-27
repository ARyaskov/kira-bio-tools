use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use tiny_http::{Method, Request, Response, ResponseBox, StatusCode};

use super::super::prepare_browser_window;
use super::{Batch, Presence, content_type, header, result_path, text, web};

pub(super) struct BrowserWindow {
    site: PathBuf,
    task: usize,
    slot: usize,
    pileup: Vec<u8>,
    call: Value,
}

impl Batch {
    pub(super) fn enable_browser_window(
        &mut self,
        site: PathBuf,
        task: usize,
        reference: &Path,
    ) -> Result<()> {
        web::validate_site(&site)?;
        ensure!(task < self.tasks.len(), "unknown browser SOLID job {task}");
        let progress = self.progress.get_mut().unwrap();
        ensure!(
            progress
                .verification
                .as_ref()
                .is_none_or(|policy| !policy.sampled(task)),
            "SOLID job {task} is sampled for independent verification and cannot be assigned to the browser"
        );
        let queue = progress
            .leases
            .as_mut()
            .context("browser SOLID windows require leased coordinate jobs")?;
        let (pileup, call) = prepare_browser_window(&self.root, reference, task)?;
        ensure!(
            pileup.len() <= 1 << 20,
            "browser SOLID window pileup exceeds 1 MiB"
        );
        let slot = queue.reserve_browser_task(task);
        self.browser = Some(BrowserWindow {
            site,
            task,
            slot,
            pileup,
            call,
        });
        eprintln!(
            "SOLID window {task} reserved for the browser ({})",
            self.identifier
        );
        Ok(())
    }
}

impl BrowserWindow {
    pub(super) fn route(
        &self,
        batch: &Batch,
        request: &mut Request,
        presence: &Mutex<Presence>,
    ) -> Result<Option<ResponseBox>> {
        if let Some(reply) = web::serve_asset(&self.site, request)? {
            return Ok(Some(reply));
        }
        let Some(route) = request.url().strip_prefix("/v1/web/") else {
            return Ok(None);
        };
        if route == "presence" {
            return web::presence(request, presence, web::Scope::Web).map(Some);
        }
        let Some(identity) = web::Identity::parse(request) else {
            return Ok(Some(text(
                400,
                "Expected a valid browser client ID and name",
            )));
        };
        if let Err(reply) =
            presence
                .lock()
                .unwrap()
                .update(&identity, web::Scope::Web, false, Instant::now())
        {
            return Ok(Some(reply));
        }
        if route == "task" && request.method() == &Method::Get {
            return self.claim(batch, &identity.id).map(Some);
        }
        let assignment = route
            .strip_prefix("chunk/")
            .and_then(|key| key.split_once('/'));
        if !assignment.is_some_and(|(id, job)| {
            id == batch.identifier && job.parse::<usize>().ok() == Some(self.task)
        }) {
            return Ok(Some(text(404, "Unknown browser SOLID operation")));
        }
        match request.method() {
            Method::Get => self.download(batch, request, &identity.id).map(Some),
            Method::Put => self
                .submit(batch, request, &identity.id, &identity.name)
                .map(Some),
            _ => Ok(Some(text(405, "Expected GET or PUT"))),
        }
    }

    fn claim(&self, batch: &Batch, client: &str) -> Result<ResponseBox> {
        let mut progress = batch.progress.lock().unwrap();
        if progress.complete[self.task] {
            return web::json_reply(&json!({
                "kind":"solid", "done":true, "completed":1, "total":1
            }));
        }
        let queue = progress.leases.as_mut().unwrap();
        let Some(lease) = queue.browser_claim(self.slot, client, Instant::now())? else {
            return web::json_reply(&json!({
                "kind":"solid", "waiting":true, "completed":0, "total":1
            }));
        };
        web::json_reply(&json!({
            "kind":"solid", "job":batch.identifier, "chunk":self.task, "lease":lease,
            "bytes":self.pileup.len(), "call":self.call, "completed":0, "total":1
        }))
    }

    fn download(&self, batch: &Batch, request: &Request, client: &str) -> Result<ResponseBox> {
        let token = header(request, "X-Kira-Solid-Lease");
        let progress = batch.progress.lock().unwrap();
        if progress.complete[self.task]
            || !progress
                .leases
                .as_ref()
                .unwrap()
                .browser_allows(token, client, Instant::now())
        {
            return Ok(text(412, "SOLID lease expired or replaced"));
        }
        drop(progress);
        Ok(Response::from_data(self.pileup.clone())
            .with_header(content_type("application/octet-stream"))
            .with_header(web::no_store())
            .boxed())
    }

    fn submit(
        &self,
        batch: &Batch,
        request: &mut Request,
        client: &str,
        name: &str,
    ) -> Result<ResponseBox> {
        let token = header(request, "X-Kira-Solid-Lease");
        if !batch
            .progress
            .lock()
            .unwrap()
            .leases
            .as_ref()
            .unwrap()
            .browser_allows(token, client, Instant::now())
        {
            return Ok(text(412, "SOLID lease expired or replaced"));
        }
        let response = batch.upload(
            request,
            self.slot,
            self.task,
            &result_path(&batch.root, self.task),
            Some(name),
        )?;
        if response.status_code() != StatusCode(204) {
            return Ok(response);
        }
        web::json_reply(&json!({"kind":"solid", "completed":1, "total":1}))
    }
}
