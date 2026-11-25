#requires -Version 7.0
param(
    [Parameter(Mandatory)][uri]$ServerUrl,
    [Parameter(Mandatory)][ValidateRange(0, 2)][int]$WorkerIndex,
    [string]$ProfileRoot = (Join-Path $PSScriptRoot 'runs')
)

$ErrorActionPreference = 'Stop'
if (-not $ServerUrl.IsAbsoluteUri -or $ServerUrl.Scheme -ne 'https' -or
    $ServerUrl.UserInfo -or $ServerUrl.Query -or $ServerUrl.Fragment) {
    throw 'Supply the HTTPS coordinator URL without credentials, query or fragment.'
}
$files = @{}
foreach ($file in 'bin/kira-bt.exe','bin/kira-bt-distributed-client.exe','data/chr20.fa','data/chr20.fa.fai','data/chr20.w19.kiraidx') {
    $files[$file] = (Get-Item -LiteralPath (Join-Path $PSScriptRoot $file)).FullName
}
$token = $env:KIRA_SOLID_SERVER_TOKEN
if (-not $token) {
    $token = [System.Net.NetworkCredential]::new('', (Read-Host 'Server token' -AsSecureString)).Password
}
if ($token -cnotmatch '^[!-~]+$') { throw 'The server token must contain printable ASCII without spaces.' }

$endpoint = $ServerUrl.AbsoluteUri.TrimEnd('/')
$handler = [Net.Http.HttpClientHandler]::new()
$handler.UseProxy = $false
$handler.AllowAutoRedirect = $false
$http = [Net.Http.HttpClient]::new($handler)
$http.Timeout = [TimeSpan]::FromSeconds(10)
$http.DefaultRequestHeaders.Authorization = [Net.Http.Headers.AuthenticationHeaderValue]::new('Bearer', $token)
$http.DefaultRequestHeaders.Add('X-Kira-Solid-Scheduling', 'lease-v1')
try {
    Write-Host "Waiting for the coordinator at $endpoint (slot $WorkerIndex)."
    $waiting = [Diagnostics.Stopwatch]::StartNew()
    while ($true) {
        $reply = $http.GetAsync("$endpoint/v1/workers/$WorkerIndex/assignment").GetAwaiter().GetResult()
        try {
            if ($reply.IsSuccessStatusCode) {
                $assignment = $reply.Content.ReadAsStringAsync().GetAwaiter().GetResult() | ConvertFrom-Json
                if ($assignment.workers -ne 3 -or -not $assignment.preflight) {
                    throw 'Expected a new preflight-enabled job for three workers. Check the server and job directory.'
                }
                break
            }
            if ([int]$reply.StatusCode -notin 502,503,504) {
                throw "Coordinator returned HTTP $([int]$reply.StatusCode). Check the URL, token and worker index."
            }
        } finally { $reply.Dispose() }
        if ($waiting.Elapsed.TotalMinutes -ge 30) { throw 'No coordinator job appeared within 30 minutes.' }
        Start-Sleep -Milliseconds 500
    }
} finally { $http.Dispose() }

$profileDir = [IO.Directory]::CreateDirectory((Join-Path $ProfileRoot ("{0}-w{1}-{2}" -f [Environment]::MachineName, $WorkerIndex, [guid]::NewGuid().ToString('N')))).FullName
$settings = @{
    server_url = $endpoint
    worker_index = [string]$WorkerIndex
    server_work_directory = $profileDir
    executable_path = $files['bin/kira-bt.exe']
    reference_path = $files['data/chr20.fa']
    index_path = $files['data/chr20.w19.kiraidx']
    verbose = $true
    cpu_percent = 10
    ram_percent = 10
}
$settings | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $profileDir 'settings.json') -Encoding utf8NoBOM
$start = [Diagnostics.ProcessStartInfo]::new($files['bin/kira-bt-distributed-client.exe'])
$start.UseShellExecute = $false
$start.ArgumentList.Add('--start')
$start.Environment['KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR'] = $profileDir
$start.Environment['KIRA_SOLID_SERVER_TOKEN'] = $token
$start.Environment['KIRA_SOLID_ALIGN_THREADS'] = '5'
$start.Environment['KIRA_HYBRID_DISABLE'] = '1'
foreach ($name in 'TEMP','TMP','TMPDIR') { $start.Environment[$name] = $profileDir }
$null = $start.Environment.Remove('KIRA_SOLID_DUMP_BAM')
$gui = [Diagnostics.Process]::Start($start)
Write-Host "Started GUI PID $($gui.Id), worker $WorkerIndex. Log and history: $profileDir"
$gui.Dispose()
