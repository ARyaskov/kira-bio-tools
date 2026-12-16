# kira-bt browser client

The browser connects to the same coordinator and shares its online client count. Click **Start processing** to run work in Rust WebAssembly inside a Web Worker. The browser supports variant calling for one small SOLID window and SHA-256 verification of a public file.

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

## SOLID window

Export windows with `kira-bt solid --export-jobs` using `--call --window-mb 1 --mpileup-max-depth 12`. Use data that can be shared with browser participants. Start two desktop clients with indices 0 and 1 and reserve one window for the browser.

```powershell
kira-bt solid-jobs serve --jobs $jobs --output $vcf --workers 2 --web-root $site --web-window 0 --web-reference $reference
```

`--web-window` selects a zero-based entry in the exported manifest's `jobs` array. The coordinator prepares the pileup and sends genotype likelihoods and calling parameters. The browser runs the same Rust caller as ordinary SOLID and returns a fragment for the combined VCF. The limits are 1 Mb per window, 100,000 alignment records in context, 1 MiB of input pileup, and 4 MiB of output VCF. The window requires a positive `--mpileup-max-depth`. Rebuild the WebAssembly client for regional ploidy. The coordinator resolves the sample label and sends only intervals overlapping the public window. Use a trusted participant for the reserved window, since the coordinator accepts the result without an independent call.

Open the root of the coordinator's HTTPS URL and click **Start processing**. Loopback HTTP works for local testing. Compare the combined VCF against ordinary SOLID with the same inputs and options.

## SHA-256 verification

To verify checksums, add `--web-root $site --web-input .\public-data.bin` to `kira-bt solid-jobs serve`. The public file must be between 1 byte and 4 GiB. The coordinator checks each SHA-256 and makes the report available once all chunks are complete.

The browser stores your client name and history in its profile. Leave the name blank to use a generated name ending in a UUIDv4. Click **Stop** to interrupt processing. Download the checksum report when the run finishes.

The count includes desktop and browser profiles that contacted the coordinator in the past 35 seconds. Operators can retrieve client names and types using an authenticated `GET /v1/presence`. Active clients of the same type must use distinct names.

Save the report before shutting down the coordinator. A restart begins a new browser verification run.
