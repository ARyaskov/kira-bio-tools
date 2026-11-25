use std::io;
use std::ops::{Deref, DerefMut};
use std::path::Path;
use std::process::{Child, Command, ExitStatus};

#[cfg(target_os = "linux")]
#[path = "resources/linux.rs"]
mod platform;
#[cfg(target_os = "macos")]
#[path = "resources/macos.rs"]
mod platform;
#[cfg(windows)]
#[path = "resources/windows.rs"]
mod platform;

const GIB: u64 = 1 << 30;

#[derive(Clone, Copy)]
pub(super) struct Limits {
    cpu: u8,
    memory: u64,
    cpus: usize,
}

impl Limits {
    pub(super) fn new(cpu: u8, ram: u8) -> io::Result<Self> {
        if !(5..=90).contains(&cpu) || !(5..=90).contains(&ram) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "CPU and RAM limits must be between 5% and 90%",
            ));
        }
        let (memory, cpus) = platform::capacity()?;
        Ok(Self {
            cpu,
            memory: memory_bytes(memory, ram),
            cpus,
        })
    }

    pub(super) fn description(self) -> String {
        format!(
            "Computation limits: CPU {}%, memory {:.2} GiB ({})",
            self.cpu,
            self.memory as f64 / GIB as f64,
            platform::DESCRIPTION
        )
    }

    pub(super) fn threads(self) -> usize {
        (self.cpus * usize::from(self.cpu)).div_ceil(100).max(1)
    }

    pub(super) fn command(self, executable: &Path) -> Command {
        platform::command(self, executable)
    }

    pub(super) fn spawn(self, command: Command) -> io::Result<ManagedChild> {
        let (child, guard) = platform::spawn(self, command)?;
        Ok(ManagedChild {
            child,
            guard: Some(guard),
            finished: false,
        })
    }
}

fn memory_bytes(total: u64, percent: u8) -> u64 {
    (total / 100 * u64::from(percent) + total % 100 * u64::from(percent) / 100).max(GIB)
}

#[cfg(any(target_os = "macos", test))]
fn mach_ticks_to_ns(ticks: u64, numerator: u32, denominator: u32) -> u128 {
    u128::from(ticks) * u128::from(numerator) / u128::from(denominator)
}

#[cfg(unix)]
fn kill_process_group(child: &mut Child) -> io::Result<()> {
    if unsafe { libc::kill(-(child.id() as libc::pid_t), libc::SIGKILL) } == 0 {
        Ok(())
    } else {
        Err(io::Error::last_os_error())
    }
}

pub(super) struct ManagedChild {
    child: Child,
    guard: Option<platform::Guard>,
    finished: bool,
}

impl ManagedChild {
    #[cfg(test)]
    pub(super) fn test_child(command: Command) -> Self {
        #[cfg(windows)]
        return Limits::new(10, 10).unwrap().spawn(command).unwrap();

        #[cfg(not(windows))]
        {
            let mut command = command;
            Self {
                child: command.spawn().unwrap(),
                guard: None,
                finished: false,
            }
        }
    }

    pub(super) fn check_limits(&mut self) -> io::Result<()> {
        if let Some(guard) = &mut self.guard {
            guard.check(&mut self.child)?;
        }
        Ok(())
    }

    pub(super) fn try_wait(&mut self) -> io::Result<Option<ExitStatus>> {
        let status = self.child.try_wait()?;
        if status.is_some() {
            self.finished = true;
            drop(self.guard.take());
        } else {
            self.check_limits()?;
        }
        Ok(status)
    }

    pub(super) fn wait(&mut self) -> io::Result<ExitStatus> {
        #[cfg(target_os = "macos")]
        while self.guard.is_some() {
            if let Some(status) = self.try_wait()? {
                return Ok(status);
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
        }

        let status = self.child.wait()?;
        self.finished = true;
        drop(self.guard.take());
        Ok(status)
    }

    pub(super) fn kill(&mut self) -> io::Result<()> {
        if let Some(guard) = &mut self.guard {
            guard.kill(&mut self.child)
        } else {
            self.child.kill()
        }
    }
}

impl Deref for ManagedChild {
    type Target = Child;

    fn deref(&self) -> &Self::Target {
        &self.child
    }
}

impl DerefMut for ManagedChild {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.child
    }
}

impl Drop for ManagedChild {
    fn drop(&mut self) {
        if !self.finished && !matches!(self.child.try_wait(), Ok(Some(_))) {
            let _ = self.kill();
            let _ = self.child.wait();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mach_cpu_time_uses_the_reported_tick_ratio() {
        assert_eq!(mach_ticks_to_ns(24_000_000, 125, 3), 1_000_000_000);
        assert_eq!(mach_ticks_to_ns(24_000_000, 1, 1), 24_000_000);
    }

    #[test]
    fn memory_uses_physical_capacity_with_a_one_gib_floor() {
        assert_eq!(memory_bytes(4 * GIB, 5), GIB);
        assert_eq!(memory_bytes(20 * GIB, 10), 2 * GIB);
        assert_eq!(memory_bytes(32 * GIB, 90), 28 * GIB + 4 * GIB / 5);
    }

    #[test]
    fn resource_limits_validate_settings_before_start() {
        assert!(Limits::new(4, 10).is_err());
        assert!(Limits::new(10, 91).is_err());
        assert_eq!(
            Limits {
                cpu: 5,
                memory: GIB,
                cpus: 4
            }
            .threads(),
            1
        );
        assert_eq!(
            Limits {
                cpu: 10,
                memory: GIB,
                cpus: 16
            }
            .threads(),
            2
        );
    }
}
