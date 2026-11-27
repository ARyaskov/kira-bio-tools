use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::{Duration, Instant};

use anyhow::{Context, Result, ensure};
use serde::Serialize;
use serde_json::json;
use sha2::{Digest, Sha256};
use tiny_http::{Header, Method, Request, Response, ResponseBox};

use super::super::hex_digest;
use super::{content_type, header, new_batch_id, text};

const ONLINE_TTL: Duration = Duration::from_secs(35);
const TASK_TTL: Duration = Duration::from_secs(30);
const CHUNK_BYTES: usize = 1 << 20;
const MAX_CHUNKS: u64 = 4096;
const ASSETS: [(&str, &str, &str); 5] = [
    ("/", "index.html", "text/html; charset=utf-8"),
    ("/app.js", "app.js", "text/javascript; charset=utf-8"),
    ("/styles.css", "styles.css", "text/css; charset=utf-8"),
    ("/worker.js", "worker.js", "text/javascript; charset=utf-8"),
    (
        "/kira_bt_web_client.wasm",
        "kira_bt_web_client.wasm",
        "application/wasm",
    ),
];

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Scope {
    Native,
    Web,
}

#[derive(Default)]
pub(super) struct Presence {
    people: BTreeMap<(Scope, String), Person>,
}

struct Person {
    name: String,
    seen: Instant,
}

pub(super) struct Identity {
    pub(super) id: String,
    pub(super) name: String,
}

impl Identity {
    pub(super) fn parse(request: &Request) -> Option<Self> {
        let id = header(request, "X-Kira-Client-Id")?;
        let name = header(request, "X-Kira-Client-Name")?;
        let valid_uuid = id.len() == 36
            && id.bytes().enumerate().all(|(index, byte)| match index {
                8 | 13 | 18 | 23 => byte == b'-',
                14 => byte == b'4',
                19 => matches!(byte.to_ascii_lowercase(), b'8' | b'9' | b'a' | b'b'),
                _ => byte.is_ascii_hexdigit(),
            });
        let valid_name = (1..=80).contains(&name.len())
            && name
                .bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-' || byte == b'_');
        (valid_uuid && valid_name).then(|| Self {
            id: id.to_ascii_lowercase(),
            name: name.to_owned(),
        })
    }
}

impl Presence {
    fn prune(&mut self, now: Instant) {
        self.people
            .retain(|_, user| now.duration_since(user.seen) < ONLINE_TTL);
    }

    fn roster(&mut self, now: Instant) -> Result<ResponseBox> {
        self.prune(now);
        let mut names: Vec<_> = self
            .people
            .iter()
            .map(|((scope, _), person)| (person.name.as_str(), scope.label()))
            .collect();
        names.sort_unstable();
        let clients: Vec<_> = names
            .into_iter()
            .map(|(name, kind)| json!({ "name": name, "kind": kind }))
            .collect();
        json_reply(&json!({ "online": clients.len(), "clients": clients }))
    }

    pub(super) fn update(
        &mut self,
        identity: &Identity,
        scope: Scope,
        leave: bool,
        now: Instant,
    ) -> std::result::Result<usize, ResponseBox> {
        self.prune(now);
        let key = (scope, identity.id.clone());
        if leave {
            if self
                .people
                .get(&key)
                .is_some_and(|user| user.name == identity.name)
            {
                self.people.remove(&key);
            }
            return Ok(self.people.len());
        }
        if self.people.iter().any(|(other, user)| {
            other.0 == scope && *other != key && user.name.eq_ignore_ascii_case(&identity.name)
        }) {
            return Err(text(
                409,
                "Client name already in use. Choose another name.",
            ));
        }
        if let Some(user) = self.people.get_mut(&key) {
            user.seen = now;
            if user.name != identity.name {
                user.name.clone_from(&identity.name);
                eprintln!("SOLID {} client renamed to {}", scope.label(), user.name);
            }
        } else {
            let maximum = match scope {
                Scope::Native => 256,
                Scope::Web => 768,
            };
            if self
                .people
                .keys()
                .filter(|(active, _)| *active == scope)
                .count()
                >= maximum
            {
                return Err(text(
                    503,
                    "The coordinator has reached its online client limit",
                ));
            }
            self.people.insert(
                key,
                Person {
                    name: identity.name.clone(),
                    seen: now,
                },
            );
            eprintln!(
                "SOLID {} client connected: {}",
                scope.label(),
                identity.name
            );
        }
        Ok(self.people.len())
    }
}

impl Scope {
    fn label(self) -> &'static str {
        match self {
            Self::Native => "desktop",
            Self::Web => "browser",
        }
    }
}

pub(super) fn presence(
    request: &Request,
    online: &Mutex<Presence>,
    scope: Scope,
) -> Result<ResponseBox> {
    let leave = match request.method() {
        Method::Get if scope == Scope::Native => {
            return online.lock().unwrap().roster(Instant::now());
        }
        Method::Post => false,
        Method::Delete => true,
        _ => return Ok(text(405, "Unsupported presence method")),
    };
    let Some(identity) = Identity::parse(request) else {
        return Ok(text(
            400,
            "Expected a UUIDv4 client ID and a name with 1–80 letters, digits, hyphens or underscores",
        ));
    };
    let count = online
        .lock()
        .unwrap()
        .update(&identity, scope, leave, Instant::now());
    match count {
        Ok(online) => json_reply(&json!({ "online": online })),
        Err(reply) => Ok(reply),
    }
}

pub(super) struct WebBatch {
    site: PathBuf,
    file: Mutex<File>,
    id: String,
    size: u64,
    checksums: Vec<String>,
    state: Mutex<Work>,
}

struct Work {
    chunks: Vec<Chunk>,
    completed: usize,
}

#[derive(Clone)]
enum Chunk {
    Pending,
    Leased { client: String, expires: Instant },
    Complete { client: String },
}

impl Chunk {
    fn belongs_to(&self, id: &str, now: Instant) -> bool {
        matches!(self, Self::Leased { client, expires } if client == id && *expires > now)
    }

    fn available(&self, now: Instant) -> bool {
        matches!(self, Self::Pending)
            || matches!(self, Self::Leased { expires, .. } if *expires <= now)
    }
}

impl WebBatch {
    pub(super) fn open(site: PathBuf, source: &Path) -> Result<Self> {
        validate_site(&site)?;
        let mut file = File::open(source).context("open public browser task file")?;
        let meta = file.metadata()?;
        let size = meta.len();
        ensure!(
            meta.is_file() && (1..=MAX_CHUNKS * CHUNK_BYTES as u64).contains(&size),
            "browser tasks require a regular public file with a size between 1 byte and 4 GiB"
        );
        let count = size.div_ceil(CHUNK_BYTES as u64) as usize;
        let mut checksums = Vec::with_capacity(count);
        let mut buffer = vec![0; CHUNK_BYTES];
        for index in 0..count {
            let bytes = &mut buffer[..chunk_size(size, index)];
            file.read_exact(bytes)
                .context("read public browser task file")?;
            checksums.push(hex_digest(&Sha256::digest(bytes))?);
        }
        Ok(Self {
            site,
            file: Mutex::new(file),
            id: new_batch_id()?,
            size,
            checksums,
            state: Mutex::new(Work {
                chunks: vec![Chunk::Pending; count],
                completed: 0,
            }),
        })
    }

    pub(super) fn route(
        &self,
        request: &mut Request,
        online: &Mutex<Presence>,
    ) -> Result<Option<ResponseBox>> {
        if let Some(reply) = serve_asset(&self.site, request)? {
            return Ok(Some(reply));
        }
        let url = request.url();
        let Some(path) = url.strip_prefix("/v1/web/") else {
            return Ok(None);
        };
        if path == "presence" {
            return presence(request, online, Scope::Web).map(Some);
        }
        if path == "report" && request.method() == &Method::Get {
            let completed = self.state.lock().unwrap().completed;
            if completed != self.checksums.len() {
                return Ok(Some(text(
                    409,
                    "The browser checksum report is still being computed",
                )));
            }
            return json_reply(&json!({
                "job": self.id, "size": self.size, "chunk_size": CHUNK_BYTES, "sha256": self.checksums,
            })).map(Some);
        }
        let Some(identity) = Identity::parse(request) else {
            return Ok(Some(text(
                400,
                "Expected a valid browser client ID and name",
            )));
        };
        let now = Instant::now();
        if let Err(reply) = online
            .lock()
            .unwrap()
            .update(&identity, Scope::Web, false, now)
        {
            return Ok(Some(reply));
        }
        if path == "task" && request.method() == &Method::Get {
            return self.claim(&identity.id, now).map(Some);
        }
        if let Some((job, chunk)) = path
            .strip_prefix("chunk/")
            .and_then(|value| value.split_once('/'))
        {
            let Some(index) = chunk
                .parse::<usize>()
                .ok()
                .filter(|&index| index < self.checksums.len())
            else {
                return Ok(Some(text(404, "Unknown browser chunk")));
            };
            if job != self.id {
                return Ok(Some(text(
                    409,
                    "The browser batch has changed. Request a new task.",
                )));
            }
            let reply = match request.method() {
                Method::Get => self.download(index, &identity.id, now)?,
                Method::Put => self.settle(index, &identity.id, request)?,
                _ => text(405, "Expected GET or PUT"),
            };
            return Ok(Some(reply));
        }
        Ok(Some(text(404, "Unknown browser worker endpoint")))
    }

    fn claim(&self, client: &str, now: Instant) -> Result<ResponseBox> {
        let mut state = self.state.lock().unwrap();
        let completed = state.completed;
        let total = state.chunks.len();
        if completed == total {
            return json_reply(&json!({ "done": true, "completed": completed, "total": total }));
        }
        let index = state
            .chunks
            .iter()
            .position(|chunk| chunk.belongs_to(client, now))
            .or_else(|| state.chunks.iter().position(|chunk| chunk.available(now)));
        let Some(index) = index else {
            return json_reply(&json!({ "waiting": true, "completed": completed, "total": total }));
        };
        state.chunks[index] = Chunk::Leased {
            client: client.to_owned(),
            expires: now + TASK_TTL,
        };
        json_reply(&json!({
            "job": self.id, "chunk": index, "total": total, "completed": completed,
            "bytes": chunk_size(self.size, index),
        }))
    }

    fn download(&self, index: usize, client: &str, now: Instant) -> Result<ResponseBox> {
        if !self.state.lock().unwrap().chunks[index].belongs_to(client, now) {
            return Ok(text(409, "Task expired. Request a new task."));
        }
        let mut payload = vec![0; chunk_size(self.size, index)];
        {
            let mut file = self.file.lock().unwrap();
            file.seek(SeekFrom::Start(index as u64 * CHUNK_BYTES as u64))?;
            file.read_exact(&mut payload)?;
        }
        if hex_digest(&Sha256::digest(&payload))? != self.checksums[index] {
            return Ok(text(
                409,
                "The public input changed. Ask the coordinator operator to restart the batch.",
            ));
        }
        Ok(Response::from_data(payload)
            .with_header(content_type("application/octet-stream"))
            .with_header(no_store())
            .boxed())
    }

    fn settle(&self, index: usize, client: &str, request: &mut Request) -> Result<ResponseBox> {
        if request.body_length() != Some(64) {
            return Ok(text(400, "Expected a 64-byte SHA-256 digest"));
        }
        let mut digest = [0; 64];
        request.as_reader().read_exact(&mut digest)?;
        if digest != self.checksums[index].as_bytes() {
            return Ok(text(422, "SHA-256 does not match the public input"));
        }
        let mut state = self.state.lock().unwrap();
        let chunk = &mut state.chunks[index];
        if chunk.belongs_to(client, Instant::now()) {
            *chunk = Chunk::Complete {
                client: client.to_owned(),
            };
            state.completed += 1;
        } else if !matches!(chunk, Chunk::Complete { client: owner } if owner == client) {
            return Ok(text(409, "Task expired. Request a new task."));
        }
        json_reply(&json!({ "completed": state.completed, "total": state.chunks.len() }))
    }
}

fn chunk_size(size: u64, index: usize) -> usize {
    (size - index as u64 * CHUNK_BYTES as u64).min(CHUNK_BYTES as u64) as usize
}

pub(super) fn validate_site(site: &Path) -> Result<()> {
    for (_, filename, _) in ASSETS {
        ensure!(
            site.join(filename).is_file(),
            "missing browser asset {filename}"
        );
    }
    Ok(())
}

pub(super) fn serve_asset(site: &Path, request: &Request) -> Result<Option<ResponseBox>> {
    let Some((_, file, mime)) = ASSETS.iter().find(|(path, _, _)| *path == request.url()) else {
        return Ok(None);
    };
    if request.method() != &Method::Get {
        return Ok(Some(text(405, "Expected GET")));
    }
    Ok(Some(
        Response::from_file(File::open(site.join(file))?)
            .with_header(content_type(mime))
            .with_header(no_store())
            .boxed(),
    ))
}

pub(super) fn no_store() -> Header {
    Header::from_bytes("Cache-Control", "no-store").expect("static HTTP header")
}

pub(super) fn json_reply(value: &impl Serialize) -> Result<ResponseBox> {
    Ok(Response::from_data(serde_json::to_vec(value)?)
        .with_header(content_type("application/json"))
        .with_header(no_store())
        .boxed())
}

#[cfg(test)]
mod tests {
    use super::*;
    use tiny_http::TestRequest;

    fn alice() -> Identity {
        Identity {
            id: "11111111-1111-4111-8111-111111111111".into(),
            name: "Alice".into(),
        }
    }

    #[test]
    fn presence_expiration_and_rename_keep_browser_and_native_records_separate() -> Result<()> {
        let mut online = Presence::default();
        let now = Instant::now();
        let mut first = alice();
        let second = Identity {
            id: "22222222-2222-4222-8222-222222222222".into(),
            name: "alice".into(),
        };
        assert!(matches!(
            online.update(&first, Scope::Native, false, now),
            Ok(1)
        ));
        assert!(matches!(
            online.update(&first, Scope::Web, false, now),
            Ok(2)
        ));
        assert!(
            matches!(online.update(&second, Scope::Native, false, now), Err(reply) if reply.status_code().0 == 409)
        );
        first.name = "Beta".into();
        assert!(matches!(
            online.update(&first, Scope::Native, false, now + Duration::from_secs(1)),
            Ok(2)
        ));
        let value: serde_json::Value =
            serde_json::from_reader(online.roster(now + ONLINE_TTL)?.into_reader())?;
        assert_eq!(
            value,
            json!({ "online": 1, "clients": [{ "name": "Beta", "kind": "desktop" }] })
        );
        Ok(())
    }

    #[test]
    fn expired_chunk_is_reassigned_and_settled_exactly_once() -> Result<()> {
        let site = tempfile::tempdir()?;
        for (_, filename, _) in ASSETS {
            std::fs::write(site.path().join(filename), b"fixture")?;
        }
        let input = site.path().join("public.txt");
        std::fs::write(&input, b"abc")?;
        let batch = WebBatch::open(site.path().into(), &input)?;
        let now = Instant::now();
        batch.claim("old", now - TASK_TTL - Duration::from_secs(1))?;
        assert_eq!(batch.download(0, "old", now)?.status_code().0, 409);
        batch.claim("current", now)?;
        assert_eq!(batch.download(0, "current", now)?.status_code().0, 200);
        let submission = || -> Request {
            TestRequest::new()
                .with_method(Method::Put)
                .with_body("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
                .with_header(Header::from_bytes("Content-Length", "64").unwrap())
                .into()
        };
        assert_eq!(
            batch.settle(0, "old", &mut submission())?.status_code().0,
            409
        );
        assert_eq!(
            batch
                .settle(0, "current", &mut submission())?
                .status_code()
                .0,
            200
        );
        assert_eq!(
            batch
                .settle(0, "current", &mut submission())?
                .status_code()
                .0,
            200
        );
        assert_eq!(batch.state.lock().unwrap().completed, 1);
        Ok(())
    }
}
