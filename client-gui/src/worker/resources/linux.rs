use std::io;
use std::os::unix::process::CommandExt;
use std::path::Path;
use std::process::{Child, Command};

use super::Limits;

pub(super) const DESCRIPTION: &str = "Linux systemd user scope";

const VERIFY_SCOPE: &str = r#"
verify_limits() {
    group=
    while IFS=: read -r hierarchy controllers path; do
        if [ "$hierarchy" = 0 ] && [ -z "$controllers" ]; then
            group="/sys/fs/cgroup$path"
            break
        fi
    done < /proc/self/cgroup
    [ -n "$group" ] &&
        read -r quota period < "$group/cpu.max" &&
        read -r memory < "$group/memory.max" &&
        [ "$quota" -gt 0 ] 2>/dev/null &&
        [ "$period" -gt 0 ] 2>/dev/null &&
        [ "$((quota * 100))" -le "$((period * $1))" ] &&
        [ "$memory" -le "$2" ] 2>/dev/null
}
if ! verify_limits "$1" "$2"; then
    echo "Cannot start kira-bt: the systemd user scope needs active cgroup v2 CPU and memory limits." >&2
    exit 1
fi
shift 2
exec "$@"
"#;

pub(super) fn capacity() -> io::Result<(u64, usize)> {
    let pages = unsafe { libc::sysconf(libc::_SC_PHYS_PAGES) };
    let page_size = unsafe { libc::sysconf(libc::_SC_PAGESIZE) };
    let cpus = unsafe { libc::sysconf(libc::_SC_NPROCESSORS_ONLN) };
    if pages <= 0 || page_size <= 0 || cpus <= 0 {
        return Err(io::Error::other(
            "Could not determine Linux physical memory or CPU count",
        ));
    }
    Ok((pages as u64 * page_size as u64, cpus as usize))
}

pub(super) fn command(limits: Limits, executable: &Path) -> Command {
    let cpu = usize::from(limits.cpu) * limits.cpus;
    let mut command = Command::new("/usr/bin/systemd-run");
    command
        .args(["--user", "--scope", "--quiet"])
        .arg(format!("--property=CPUQuota={cpu}%"))
        .arg(format!("--property=MemoryMax={}", limits.memory))
        .args([
            "--",
            "/bin/sh",
            "-c",
            VERIFY_SCOPE,
            "kira-bt-resource-limits",
        ])
        .arg(cpu.to_string())
        .arg(limits.memory.to_string())
        .arg(executable)
        .process_group(0);
    command
}

pub(super) struct Guard;

impl Guard {
    pub(super) fn check(&mut self, _: &mut Child) -> io::Result<()> {
        Ok(())
    }

    pub(super) fn kill(&mut self, child: &mut Child) -> io::Result<()> {
        super::kill_process_group(child)
    }
}

pub(super) fn spawn(_: Limits, mut command: Command) -> io::Result<(Child, Guard)> {
    Ok((command.spawn()?, Guard))
}
