use std::collections::BTreeSet;
use std::io;
use std::net::{SocketAddr, SocketAddrV4, UdpSocket};
use std::time::{Duration, Instant};

pub fn scan() -> io::Result<Vec<String>> {
    let socket = UdpSocket::bind("0.0.0.0:0")?;
    socket.set_broadcast(true)?;
    let query = b"kira-solid-discover/1";
    socket.send_to(query, "127.0.0.1:39020")?;
    socket.send_to(query, "255.255.255.255:39020")?;
    let deadline = Instant::now() + Duration::from_secs(2);
    let mut found = BTreeSet::new();
    let mut packet = [0; 256];
    while let Some(remaining) = deadline.checked_duration_since(Instant::now()) {
        socket.set_read_timeout(Some(remaining.max(Duration::from_millis(1))))?;
        match socket.recv_from(&mut packet) {
            Ok((size, peer)) => {
                if let Some(endpoint) = parse(&packet[..size], peer) {
                    found.insert(endpoint);
                }
                if found.len() >= 32 {
                    break;
                }
            }
            Err(error)
                if matches!(
                    error.kind(),
                    io::ErrorKind::TimedOut | io::ErrorKind::WouldBlock
                ) =>
            {
                break;
            }
            Err(error) => return Err(error),
        }
    }
    Ok(found.into_iter().collect())
}

fn parse(packet: &[u8], peer: SocketAddr) -> Option<String> {
    let authority = std::str::from_utf8(packet)
        .ok()?
        .strip_prefix("kira-solid-server/1 https://")?;
    let endpoint: SocketAddrV4 = authority.parse().ok()?;
    (peer.port() == 39020
        && endpoint.port() != 0
        && endpoint.ip().is_private()
        && (peer.ip().is_loopback() || peer.ip() == *endpoint.ip()))
    .then(|| format!("https://{endpoint}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_accepts_https_origins_from_the_advertised_host_or_local_process() {
        let peer = "192.168.0.5:39020".parse().unwrap();
        let packet = b"kira-solid-server/1 https://192.168.0.5:8443";
        assert_eq!(
            parse(packet, peer).as_deref(),
            Some("https://192.168.0.5:8443")
        );
        assert!(parse(packet, "127.0.0.1:39020".parse().unwrap()).is_some());
        assert!(parse(packet, "192.168.0.6:39020".parse().unwrap()).is_none());
        assert!(parse(b"kira-solid-server/1 http://192.168.0.5:8443", peer).is_none());
        assert!(parse(b"kira-solid-server/1 https://192.168.0.5:8443/?x", peer).is_none());
    }
}
