const $ = (id) => document.getElementById(id);
const namePattern = /^[A-Za-z0-9_-]{1,80}$/;
const uuidPattern = /^[a-f0-9]{8}-[a-f0-9]{4}-4[a-f0-9]{3}-[89ab][a-f0-9]{3}-[a-f0-9]{12}$/;
const storagePrefix = "kira-bt.web.";
const chunkLimit = 1024 * 1024;
const preferences = load("preferences", {});
const previousId = load("id", "");
const supported = isSecureContext && Boolean(navigator.locks && crypto.randomUUID && AbortSignal.any);
const id = supported ? (uuidPattern.test(previousId) ? previousId : crypto.randomUUID()) : "";
if (id) save("id", id);

const adjectives = ["questioning", "curious", "steady", "patient", "nimble", "merry"];
const animals = ["quokka", "otter", "gecko", "puffin", "heron", "badger"];
const automatic = id && `${adjectives[parseInt(id.slice(0, 2), 16) % adjectives.length]}-${animals[parseInt(id.slice(2, 4), 16) % animals.length]}-${id}`;
const savedHistory = load("history", []);
const history = Array.isArray(savedHistory) ? savedHistory : [];
const messages = [];
let clientName = namePattern.test(preferences.name ?? "") ? preferences.name : "";
let controller;
let presenceRequest;
let saving = false;

function load(key, fallback) {
  try { return JSON.parse(localStorage.getItem(storagePrefix + key)) ?? fallback; }
  catch { return fallback; }
}

function save(key, value) {
  try { localStorage.setItem(storagePrefix + key, JSON.stringify(value)); }
  catch { return; }
}

function log(message) {
  messages.push(`[${new Date().toLocaleTimeString()}] ${message}`);
  if (messages.length > 150) messages.shift();
  $("log").textContent = messages.join("\n");
  $("log").scrollTop = $("log").scrollHeight;
}

function setTheme(value) {
  document.documentElement.dataset.theme = value === "dark" ? "dark" : "light";
  $("theme").value = document.documentElement.dataset.theme;
}

function renderHistory() {
  const items = history.map((run) => {
    const item = document.createElement("li");
    const activity = run.kind === "solid" ? "SOLID windows called" : "chunks verified";
    item.textContent = `${run.label} · ${run.chunks} ${activity} · ${new Date(run.time).toLocaleString()}`;
    return item;
  });
  if (!items.length) {
    const empty = document.createElement("li");
    empty.textContent = "No verified chunks yet";
    items.push(empty);
  }
  $("history").replaceChildren(...items);
}

function showProgress({ completed, total }, solid) {
  if (!Number.isInteger(completed) || !Number.isInteger(total) || completed < 0 || total < completed) {
    throw new Error("Coordinator returned invalid progress");
  }
  $("progress").max = Math.max(total, 1);
  $("progress").value = completed;
  $("progress-text").textContent = `${completed.toLocaleString()} / ${total.toLocaleString()} ${solid ? "windows called" : "chunks verified"}`;
}

async function request(path, options = {}) {
  const { signal, method = "GET", body, name = clientName, lease } = options;
  const deadline = AbortSignal.timeout(20_000);
  const response = await fetch(path, {
    method,
    body,
    signal: signal ? AbortSignal.any([signal, deadline]) : deadline,
    cache: "no-store",
    credentials: "omit",
    redirect: "error",
    headers: {
      "X-Kira-Client-Id": id,
      "X-Kira-Client-Name": name || automatic,
      ...(lease ? { "X-Kira-Solid-Lease": lease } : {}),
    },
  });
  if (!response.ok) {
    const error = new Error((await response.text()).trim() || `Coordinator returned HTTP ${response.status}`);
    error.status = response.status;
    throw error;
  }
  return response;
}

function showConnection(online) {
  $("connection").dataset.live = online !== null;
  $("online").textContent = online === null ? "Coordinator unavailable" : `${online} connected`;
}

async function announce(name, signal) {
  const response = await request("/v1/web/presence", { method: "POST", name, signal });
  const { online } = await response.json();
  if (!Number.isInteger(online) || online < 0) throw new Error("Coordinator returned an invalid client count");
  showConnection(online);
}

function updatePresence() {
  if (saving || presenceRequest) return;
  presenceRequest = announce(clientName)
    .catch((error) => {
      showConnection(null);
      $("online").textContent = error.status === 409 ? "Client name already in use" : "Coordinator unavailable";
      log(error.message);
    })
    .finally(() => { presenceRequest = undefined; });
}

function wait(milliseconds, signal) {
  signal.throwIfAborted();
  return new Promise((resolve, reject) => {
    const timeout = setTimeout(() => {
      signal.removeEventListener("abort", cancel);
      resolve();
    }, milliseconds);
    function cancel() {
      clearTimeout(timeout);
      reject(signal.reason);
    }
    signal.addEventListener("abort", cancel, { once: true });
  });
}

function processChunk(worker, bytes, call, signal) {
  signal.throwIfAborted();
  return new Promise((resolve, reject) => {
    function finish(action, value) {
      signal.removeEventListener("abort", cancel);
      worker.onmessage = null;
      worker.onerror = null;
      action(value);
    }
    function cancel() { finish(reject, signal.reason); }
    signal.addEventListener("abort", cancel, { once: true });
    worker.onmessage = ({ data }) => data.error ? finish(reject, new Error(data.error)) : finish(resolve, data.result);
    worker.onerror = (event) => finish(reject, new Error(event.message || "WASM worker failed"));
    worker.postMessage({ bytes, call }, [bytes]);
  });
}

function setRunning(active) {
  $("control").textContent = active ? "Stop" : "Start processing";
  $("name").disabled = active;
}

async function downloadChunk(path, size, signal, lease) {
  const response = await request(path, { signal, lease });
  const reader = response.body.getReader();
  const bytes = new Uint8Array(size);
  let offset = 0;
  while (true) {
    const { done, value } = await reader.read();
    if (done) break;
    if (offset + value.byteLength > size) {
      await reader.cancel();
      throw new Error("Chunk length exceeds the assignment");
    }
    bytes.set(value, offset);
    offset += value.byteLength;
  }
  if (offset !== size) throw new Error("Chunk length does not match the assignment");
  return bytes.buffer;
}

function validCall(call) {
  return call && ["consensus", "variants_only", "emit_gq", "emit_gp"].every((key) =>
    typeof call[key] === "boolean"
  ) && Number.isFinite(call.theta) && [0, 1, 2].includes(call.ploidy);
}

async function work(signal, contribution) {
  const worker = new Worker("/worker.js");
  let done = false;
  try {
    while (!signal.aborted) {
      try {
        const task = await (await request("/v1/web/task", { signal })).json();
        const solid = task.kind === "solid";
        contribution.kind = solid ? "solid" : "checksum";
        $("work-title").textContent = solid ? "SOLID variant calling" : "Data verification";
        showProgress(task, solid);
        if (task.done) {
          $("phase").textContent = solid ? "SOLID window completed" : "All chunks verified";
          $("report").hidden = solid;
          done = true;
          break;
        }
        if (task.waiting) {
          $("phase").textContent = solid ? "Waiting for a SOLID window" : "Waiting for an available chunk";
          await wait(2_000, signal);
          continue;
        }
        if (!/^[a-f0-9]{32,64}$/.test(task.job) || !Number.isSafeInteger(task.chunk) || task.chunk < 0 ||
            !Number.isSafeInteger(task.bytes) || task.bytes < 0 || task.bytes > chunkLimit ||
            (solid && (!/^[a-f0-9]{32,64}$/.test(task.lease) || !validCall(task.call)))) {
          throw new Error("Coordinator returned an invalid chunk assignment");
        }
        const path = `/v1/web/chunk/${task.job}/${task.chunk}`;
        const lease = solid ? task.lease : undefined;
        const label = solid ? `SOLID window ${task.chunk + 1}` : `chunk ${task.chunk + 1}`;
        $("phase").textContent = `Downloading ${label}`;
        const bytes = await downloadChunk(path, task.bytes, signal, lease);
        $("phase").textContent = solid ? `Calling variants for ${label}` : `Verifying ${label}`;
        const resultBody = await processChunk(worker, bytes, solid ? task.call : undefined, signal);
        const result = await (await request(path, { signal, lease, method: "PUT", body: resultBody })).json();
        contribution.chunks++;
        showProgress(result, solid);
        log(`${label} accepted by the coordinator`);
        await wait(100, signal);
      } catch (error) {
        if (signal.aborted) break;
        if (![409, 412, 502, 503, 504].includes(error.status) &&
            !(error instanceof TypeError) && error.name !== "TimeoutError") throw error;
        log(error.message);
        $("phase").textContent = "Waiting to reconnect to the coordinator";
        await wait(3_000, signal);
      }
    }
  } finally {
    worker.terminate();
  }
  return done;
}

async function start() {
  if (controller) {
    controller.abort();
    return;
  }
  controller = new AbortController();
  const { signal } = controller;
  const contribution = { chunks: 0 };
  $("report").hidden = true;
  $("phase").textContent = "Requesting work";
  setRunning(true);
  let label = "Stopped";
  try {
    const done = await navigator.locks.request("kira-bt-web-worker", { ifAvailable: true }, async (lock) => {
      if (!lock) throw new Error("This browser profile is already processing in another tab");
      await announce(clientName, signal);
      return work(signal, contribution);
    });
    if (done) label = "Completed";
    else $("phase").textContent = "Stopped";
  } catch (error) {
    label = signal.aborted ? "Stopped" : "Failed";
    $("phase").textContent = signal.aborted ? "Stopped" : error.message;
    if (!signal.aborted) log(error.message);
  } finally {
    if (contribution.chunks > 0) {
      history.unshift({ label, kind: contribution.kind, chunks: contribution.chunks, time: new Date().toISOString() });
      history.splice(30);
      save("history", history);
      renderHistory();
    }
    controller = undefined;
    setRunning(false);
  }
}

document.querySelectorAll("nav button").forEach((button) => {
  button.addEventListener("click", () => {
    for (const item of document.querySelectorAll("nav button")) {
      const selected = item === button;
      if (selected) item.setAttribute("aria-current", "page");
      else item.removeAttribute("aria-current");
      $(item.dataset.view).hidden = !selected;
    }
  });
});

$("settings-form").addEventListener("submit", async (event) => {
  event.preventDefault();
  if (saving) return;
  const name = $("name").value.trim();
  if (name && !namePattern.test(name)) {
    $("settings-status").textContent = "Use letters, digits, dashes or underscores.";
    return;
  }
  saving = true;
  $("control").disabled = true;
  try {
    await presenceRequest;
    if (name !== clientName) await announce(name);
    clientName = name;
    setTheme($("theme").value);
    save("preferences", { name, theme: $("theme").value });
    $("identity").textContent = clientName || automatic;
    $("settings-status").textContent = "Settings saved";
  } catch (error) {
    $("settings-status").textContent = error.message;
    log(error.message);
  } finally {
    saving = false;
    $("control").disabled = false;
  }
});

$("control").addEventListener("click", start);
window.addEventListener("pagehide", () => controller?.abort());
$("name").value = clientName;
setTheme(preferences.theme ?? (matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light"));
renderHistory();
if (supported) {
  $("name").placeholder = automatic;
  $("identity").textContent = clientName || automatic;
  updatePresence();
  setInterval(updatePresence, 10_000);
} else {
  $("control").disabled = true;
  $("settings-form").querySelector("button").disabled = true;
  $("phase").textContent = "Open the coordinator over HTTPS in a current browser.";
  $("online").textContent = "Disconnected";
}
