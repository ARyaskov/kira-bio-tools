# kira-bt browser client

The browser connects to the same coordinator and shares its online client count. Click **Start processing** to receive chunks of a public file up to 1 MiB each. A Rust WebAssembly worker computes SHA-256. The coordinator validates each digest and publishes a report after all chunks are verified. The desktop client handles alignment, BAM assembly, and variant calling.

## Build in PowerShell 7

```powershell
rustup target add wasm32-unknown-unknown
$build = '.\web-client\target'
$site = '.\web-client\dist'
cargo build --manifest-path web-client/Cargo.toml --locked --release --target wasm32-unknown-unknown --target-dir $build
if ($LASTEXITCODE -ne 0) { throw 'WebAssembly build failed' }
$null = New-Item -ItemType Directory -Force -Path $site
Get-ChildItem web-client/public -File | Copy-Item -Destination $site
Copy-Item "$build\wasm32-unknown-unknown\release\kira_bt_web_client.wasm" -Destination $site
```

Add `--web-root $site --web-input .\public-data.bin` to `kira-bt solid-jobs serve`. Use a public file between 1 byte and 4 GiB. Open the root of the same HTTPS URL the desktop GUI uses. Loopback HTTP works for local testing.

The browser stores your client name and history in its profile. Leave the name blank to use a generated name ending in a UUIDv4. Click **Stop** to interrupt processing. Download the checksum report when the run finishes.

The count includes desktop and browser profiles that contacted the coordinator in the past 35 seconds. Operators can retrieve client names and types using an authenticated `GET /v1/presence`. Active clients of the same type must use distinct names.

Save the report before shutting down the coordinator. A restart begins a new browser verification run.
