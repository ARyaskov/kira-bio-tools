import { readFile } from "node:fs/promises";
import { join } from "node:path";
import { setTimeout } from "node:timers/promises";

const [profile, origin] = process.argv.slice(2);
async function waitFor(read, description) {
  for (let attempt = 0; attempt < 120; attempt++) {
    try {
      const value = await read();
      if (value) return value;
    } catch (error) {
      if (!["ENOENT", undefined].includes(error.code)) throw error;
    }
    await setTimeout(250);
  }
  throw new Error(`Timed out waiting for ${description}`);
}

const port = await waitFor(async () => {
  const file = await readFile(join(profile, "DevToolsActivePort"), "utf8");
  return file.split(/\r?\n/)[0];
}, "Chromium DevTools");
const page = await waitFor(async () => {
  const targets = await (await fetch(`http://127.0.0.1:${port}/json/list`)).json();
  return targets.find((target) => target.url === `${origin}/`);
}, "worker page");
const socket = new WebSocket(page.webSocketDebuggerUrl);
await new Promise((resolve, reject) => { socket.onopen = resolve; socket.onerror = reject; });
try {
  let sequence = 0;
  const pending = new Map();
  socket.onmessage = ({ data }) => {
    const message = JSON.parse(data);
    pending.get(message.id)?.(message);
    pending.delete(message.id);
  };
  async function evaluate(expression) {
    const id = ++sequence;
    const response = await new Promise((resolve) => {
      pending.set(id, resolve);
      socket.send(JSON.stringify({ id, method: "Runtime.evaluate", params: { expression, returnByValue: true } }));
    });
    if (response.error || response.result.exceptionDetails) throw new Error(JSON.stringify(response));
    return response.result.result.value;
  }
  await waitFor(() => evaluate('document.querySelector("#online")?.textContent === "3 connected"'), "all three clients");
  await evaluate('document.querySelector("#control").click()');
  await waitFor(() => evaluate('document.querySelector("#history").textContent.includes("1 SOLID windows called")'),
    "WASM window result accepted");
  console.log(await evaluate('JSON.stringify({phase: document.querySelector("#phase").textContent, history: document.querySelector("#history").textContent, log: document.querySelector("#log").textContent})'));
} finally {
  socket.close();
}
