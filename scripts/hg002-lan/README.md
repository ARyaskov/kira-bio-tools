# HG002 chr20 on three PCs

Use three Windows x64 PCs on the same LAN. PC 1 runs the coordinator, HTTPS proxy, and client 0. PCs 2 and 3 run clients 1 and 2. Use PowerShell 7.2 or newer on all three PCs and Python 3 on PC 1. The directories below are examples.

| Location | Contents |
|---|---|
| `D:\solid-lan\worker` on all three PCs | `start-worker.ps1`, `bin/kira-bt-distributed-client.exe`, `bin/kira-bt.exe`, `data/chr20.fa`, `data/chr20.fa.fai`, `data/chr20.w19.kiraidx` |
| `D:\solid-lan\coordinator` on PC 1 | `benchmark.py`, `Caddyfile`, `HTTPS.md`, `bin/kira-bt.exe`, `bin/caddy.exe` |
| `D:\solid-lan\data` on PC 1 | The same FASTA, FAI, and index, plus `HG002_R1.fq.gz` and `HG002_R2.fq.gz` from the chr20 dataset |

Keep the FASTQ files, coordinator's working directory, and TLS private keys on PC 1. A previous three-client run on one machine used about 7 GiB for working files at peak. Allow additional space for inputs, the reference VCF, and logs.

## 1. Set up HTTPS

Choose a stable LAN IPv4 address for PC 1. Follow the [HTTPS setup](HTTPS.md) to start Caddy, distribute its public root certificate, and test HTTPS from all three machines. Replace `192.168.1.50` in the examples with your address. The coordinator listens on `127.0.0.1:9020`. Before the coordinator starts, Caddy returns 200 for `/healthz` and 502 for an assignment request.

Generate a shared token on PC 1 and send it to participants over a trusted channel.

```powershell
[Convert]::ToHexString([Security.Cryptography.RandomNumberGenerator]::GetBytes(32))
```

## 2. Produce the reference VCF on PC 1

Set the paths in a separate PowerShell window. Use a fresh run directory for each experiment and run the ordinary and distributed workloads sequentially.

```powershell
$kit = 'D:\solid-lan\coordinator'
$run = 'D:\solid-lan\runs\hg002-01'
$data = 'D:\solid-lan\data'
python -B "$kit\benchmark.py" ordinary --run-dir $run --data-dir $data
```

Ordinary SOLID reads both FASTQ files in full with 16 threads, an 8 Mb window, and `--mpileup-max-depth 12`. Both runs use the same build, read group, and calling options, including AD, DP, and SP annotations. The reference output is `ordinary/whole.vcf`.

## 3. Start the clients and time the distributed run

For everyday use, connect through the GUI. Pass `--advertise-lan https://192.168.1.50:8443` to `benchmark.py distributed` or `solid-jobs serve`. Select **Find on Wi-Fi** in **Processing** or **Settings**, choose the coordinator, and click **Use Server**. Enter the shared token and set the input paths and a unique **Worker index**. Use **Wait for Work** to accept jobs from the selected URL. For the next batch, the coordinator can restart with a new jobs directory while keeping the same HTTPS URL and token.

For synchronized benchmark startup, stop any previous coordinator on port 9020 and keep Caddy running. Run the following on all three PCs with worker indices `0`, `1`, and `2`. Enter the token at the hidden prompt and wait until all three show `Waiting for the coordinator`.

```powershell
pwsh -NoProfile -File D:\solid-lan\worker\start-worker.ps1 -ServerUrl https://192.168.1.50:8443 -WorkerIndex 0
```

On PC 1, use the PowerShell window with `$kit`, `$run`, and `$data` already set.

```powershell
$env:KIRA_SOLID_SERVER_TOKEN = [Net.NetworkCredential]::new('', (Read-Host 'Server token' -AsSecureString)).Password
python -B "$kit\benchmark.py" distributed --run-dir $run --data-dir $data
```

The coordinator measures elapsed time from the start of FASTQ preparation to publication of `distributed/combined.vcf`. As soon as the first manifest is published, the benchmark starts the coordinator and the waiting launchers open their GUIs. Timing includes calibration, sharding, worker startup and input checks, transfers, alignment, window assembly, variant calling, and independent verification of 25% of windows. Each client starts with a fresh profile and cache, 10% CPU and RAM limits, and 64 alignment batches per job.

After publication, wait for **Completed** on all three clients. Save `client.log` and `history.json` from the directory printed by each launcher. The accepted alignment or pileup job entries show each participant's contribution. Stop the coordinator with Ctrl+C and remove the session token with `Remove-Item Env:KIRA_SOLID_SERVER_TOKEN`.

## 4. Compare the outputs

```powershell
python -B "$kit\benchmark.py" compare --run-dir $run
```

The exit code is zero when the files match byte for byte, including headers, record order, and line endings. Keep `comparison.json`, both VCF files, and the logs. A previous run on these inputs yielded 118,285 records and SHA-256 `7be24efb9cb51fbed4f9dc9a617b78f69e4124f674d87fc9faa3d7d61def1c7f`. Use the fresh ordinary run from the same build as the reference and report timing from the current run.
