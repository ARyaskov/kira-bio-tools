let wasm;

onmessage = async ({ data: { bytes, call } }) => {
  try {
    wasm ??= fetch("/kira_bt_web_client.wasm")
      .then((response) => {
        if (!response.ok) throw new Error(`WASM download failed (HTTP ${response.status})`);
        return WebAssembly.instantiateStreaming(response);
      })
      .then(({ instance }) => instance.exports);
    const { memory, input_ptr, input_limit, sha256, call_window, call_output_len } = await wasm;
    if (bytes.byteLength > input_limit()) throw new Error("Chunk exceeds the WASM input limit");
    new Uint8Array(memory.buffer, input_ptr(), bytes.byteLength).set(new Uint8Array(bytes));
    if (call) {
      const flags = Number(call.consensus) | (Number(call.variants_only) << 1) |
        (Number(call.emit_gq) << 2) | (Number(call.emit_gp) << 3) | (Number(call.hide_pl === true) << 4);
      const pointer = call_window(bytes.byteLength, flags, call.theta, call.ploidy);
      if (!pointer) throw new Error("SOLID could not call variants for this window");
      const result = new Uint8Array(memory.buffer, pointer, call_output_len()).slice();
      postMessage({ result: result.buffer }, [result.buffer]);
    } else {
      const digest = new Uint8Array(memory.buffer, sha256(bytes.byteLength), 32);
      const result = Array.from(digest, (byte) => byte.toString(16).padStart(2, "0")).join("");
      postMessage({ result });
    }
  } catch (error) {
    postMessage({ error: error.message });
  }
};
