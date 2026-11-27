let wasm;

onmessage = async ({ data }) => {
  try {
    wasm ??= fetch("/kira_bt_web_client.wasm")
      .then((response) => {
        if (!response.ok) throw new Error(`WASM download failed (HTTP ${response.status})`);
        return WebAssembly.instantiateStreaming(response);
      })
      .then(({ instance }) => instance.exports);
    const { memory, input_ptr, input_limit, sha256 } = await wasm;
    if (data.byteLength > input_limit()) throw new Error("Chunk exceeds the WASM input limit");
    new Uint8Array(memory.buffer, input_ptr(), data.byteLength).set(new Uint8Array(data));
    const digest = new Uint8Array(memory.buffer, sha256(data.byteLength), 32);
    postMessage({ digest: Array.from(digest, (byte) => byte.toString(16).padStart(2, "0")).join("") });
  } catch (error) {
    postMessage({ error: error.message });
  }
};
