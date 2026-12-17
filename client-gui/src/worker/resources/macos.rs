use std::io;
use std::os::unix::process::CommandExt;
use std::path::Path;
use std::process::{Child, Command};
use std::ptr::null_mut;
use std::time::Instant;

use mach2::mach_time::mach_timebase_info;

use super::{Limits, mach_ticks_to_ns};

pub(super) const DESCRIPTION: &str = "macOS sampled CPU and process memory";

pub(super) fn capacity() -> io::Result<(u64, usize)> {
    let mut memory = 0u64;
    let mut length = size_of::<u64>();
    let cpus = unsafe { libc::sysconf(libc::_SC_NPROCESSORS_ONLN) };
    let result = unsafe {
        libc::sysctlbyname(
            c"hw.memsize".as_ptr(),
            (&raw mut memory).cast(),
            &mut length,
            null_mut(),
            0,
        )
    };
    if result != 0 {
        return Err(io::Error::last_os_error());
    }
    if memory == 0 || length != size_of::<u64>() || cpus <= 0 {
        return Err(io::Error::other(
            "Could not determine macOS physical memory or CPU count",
        ));
    }
    Ok((memory, cpus as usize))
}

pub(super) fn command(_: Limits, executable: &Path) -> Command {
    let mut command = Command::new(executable);
    command.process_group(0);
    command
}

pub(super) struct Guard {
    limits: Limits,
    timebase: mach_timebase_info,
    last_sample_at: Instant,
    last_cpu: u64,
    debt: u128,
    paused: bool,
}

impl Guard {
    pub(super) fn check(&mut self, child: &mut Child) -> io::Result<()> {
        let pid = child.id() as libc::pid_t;
        let mut sample = std::mem::MaybeUninit::<libc::rusage_info_v2>::uninit();
        if unsafe { libc::proc_pid_rusage(pid, libc::RUSAGE_INFO_V2, sample.as_mut_ptr().cast()) }
            != 0
        {
            let error = io::Error::last_os_error();
            return if error.raw_os_error() == Some(libc::ESRCH) {
                Ok(())
            } else {
                Err(error)
            };
        }
        let sample = unsafe { sample.assume_init() };
        if sample.ri_phys_footprint > self.limits.memory {
            self.kill(child)?;
            return Err(io::Error::other(
                "kira-bt exceeded the configured RAM limit",
            ));
        }

        let now = Instant::now();
        let elapsed = now.duration_since(self.last_sample_at).as_nanos();
        let cpu = sample.ri_user_time.saturating_add(sample.ri_system_time);
        let used = mach_ticks_to_ns(
            cpu.saturating_sub(self.last_cpu),
            self.timebase.numer,
            self.timebase.denom,
        );
        let budget = elapsed * self.limits.cpus as u128 * u128::from(self.limits.cpu) / 100;
        self.debt = (self.debt + used).saturating_sub(budget);
        self.last_sample_at = now;
        self.last_cpu = cpu;

        let pause = self.debt > 0;
        if pause != self.paused {
            let signal = if pause { libc::SIGSTOP } else { libc::SIGCONT };
            if unsafe { libc::kill(-pid, signal) } != 0 {
                let error = io::Error::last_os_error();
                if error.raw_os_error() != Some(libc::ESRCH) {
                    return Err(error);
                }
            }
            self.paused = pause;
        }
        Ok(())
    }

    pub(super) fn kill(&mut self, child: &mut Child) -> io::Result<()> {
        super::kill_process_group(child)
    }
}

pub(super) fn spawn(limits: Limits, mut command: Command) -> io::Result<(Child, Guard)> {
    let mut timebase = mach_timebase_info { numer: 0, denom: 0 };
    if unsafe { mach_timebase_info(&mut timebase) } != 0
        || timebase.numer == 0
        || timebase.denom == 0
    {
        return Err(io::Error::other(
            "Could not determine the macOS Mach timebase",
        ));
    }
    let mut guard = Guard {
        limits,
        timebase,
        last_sample_at: Instant::now(),
        last_cpu: 0,
        debt: 0,
        paused: false,
    };
    let mut child = command.spawn()?;
    if let Err(error) = guard.check(&mut child) {
        let _ = guard.kill(&mut child);
        let _ = child.wait();
        return Err(error);
    }
    Ok((child, guard))
}
