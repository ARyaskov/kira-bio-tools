# HTTPS for SOLID on a LAN

Caddy serves HTTPS on TCP port 8443 on the coordinator PC and proxies requests to `kira-bt solid-jobs serve` on `127.0.0.1:9020`. All clients use the same Caddy address. The certificate covers the configured IPv4 address. If the address changes, update it in Caddy and the GUI. [Caddy TLS documentation](https://caddyserver.com/docs/caddyfile/directives/tls#internal)

## On the coordinator

Replace the example LAN address with the coordinator's address. Run these commands in PowerShell 7 from the kit directory. [Caddy releases](https://github.com/caddyserver/caddy/releases)

```powershell
$env:SOLID_LAN_IP = '192.168.1.50'
$env:XDG_DATA_HOME = Join-Path $PWD 'tls-data'
$env:XDG_CONFIG_HOME = Join-Path $PWD 'tls-config'
& .\bin\caddy.exe validate --config .\Caddyfile --adapter caddyfile
& .\bin\caddy.exe run --config .\Caddyfile --adapter caddyfile
```

Keep Caddy running. If Windows blocks inbound traffic, open PowerShell 7 as an administrator and allow Caddy to receive TCP connections on port 8443 from the local subnet in the Private profile. Port 9020 stays on loopback. [New-NetFirewallRule](https://learn.microsoft.com/powershell/module/netsecurity/new-netfirewallrule)

```powershell
$firewall = @{
    DisplayName   = 'SOLID HTTPS LAN'
    Direction     = 'Inbound'
    Action        = 'Allow'
    Protocol      = 'TCP'
    LocalAddress  = '192.168.1.50'
    LocalPort     = 8443
    RemoteAddress = 'LocalSubnet'
    Profile       = 'Private'
    Program       = (Resolve-Path .\bin\caddy.exe).Path
}
New-NetFirewallRule @firewall
```

For discovery in the GUI, allow inbound UDP port 39020 in the Private profile. Discovery requires peers on the same IPv4 segment. Use a network that allows peer-to-peer connections if the guest network isolates clients.

```powershell
New-NetFirewallRule -DisplayName 'SOLID discovery LAN' -Direction Inbound -Action Allow `
    -Protocol UDP -LocalPort 39020 -RemoteAddress LocalSubnet -Profile Private `
    -Program (Resolve-Path .\bin\kira-bt.exe).Path
```

Copy only `tls-data\caddy\pki\authorities\local\root.crt` to each PC. Send its SHA-256 fingerprint separately over a trusted channel. Keep private keys and the rest of `tls-data` on the coordinator. [Caddy data directory](https://caddyserver.com/docs/conventions#data-directory)

```powershell
Get-FileHash .\tls-data\caddy\pki\authorities\local\root.crt -Algorithm SHA256
```

## On each Windows client

Compare the received certificate's SHA-256 with the coordinator's fingerprint. Import it into the root store of the Windows account that runs the GUI. The GUI uses the operating system's certificate verifier. [Certutil](https://learn.microsoft.com/windows-server/administration/windows-commands/certutil#-addstore) · [Rustls Platform Verifier](https://github.com/rustls/rustls-platform-verifier)

```powershell
Get-FileHash .\root.crt -Algorithm SHA256
certutil.exe -user -addstore Root .\root.crt
curl.exe --noproxy '*' --ssl-revoke-best-effort --fail --show-error https://192.168.1.50:8443/healthz
```

The `SOLID HTTPS ready` response confirms the connection and certificate validation. After the coordinator starts, an assignment request without a token should return 401. A 502 response means Caddy did not receive a reply from the coordinator.

```powershell
curl.exe --noproxy '*' --ssl-revoke-best-effort -w '\nHTTP %{http_code}\n' https://192.168.1.50:8443/v1/workers/0/assignment
```

Set **SOLID server URL** to `https://192.168.1.50:8443`. Enter the coordinator token in the GUI or set `KIRA_SOLID_SERVER_TOKEN` before launching it. Use client indices `0`, `1`, and `2`.
