use std::io;
use std::os::windows::io::{AsRawHandle, FromRawHandle, OwnedHandle};
use std::os::windows::process::CommandExt;
use std::path::Path;
use std::process::{Child, Command};
use std::ptr::null;

use windows_sys::Win32::System::Diagnostics::ToolHelp::{
    CreateToolhelp32Snapshot, TH32CS_SNAPTHREAD, THREADENTRY32, Thread32First, Thread32Next,
};
use windows_sys::Win32::System::JobObjects::{
    AssignProcessToJobObject, CreateJobObjectW, JOB_OBJECT_CPU_RATE_CONTROL_ENABLE,
    JOB_OBJECT_CPU_RATE_CONTROL_HARD_CAP, JOB_OBJECT_LIMIT_JOB_MEMORY,
    JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE, JOBOBJECT_CPU_RATE_CONTROL_INFORMATION,
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION, JobObjectCpuRateControlInformation,
    JobObjectExtendedLimitInformation, SetInformationJobObject, TerminateJobObject,
};
use windows_sys::Win32::System::SystemInformation::{GlobalMemoryStatusEx, MEMORYSTATUSEX};
use windows_sys::Win32::System::Threading::{
    ALL_PROCESSOR_GROUPS, CREATE_NO_WINDOW, CREATE_SUSPENDED, GetActiveProcessorCount, OpenThread,
    ResumeThread, THREAD_SUSPEND_RESUME,
};

use super::Limits;

pub(super) const DESCRIPTION: &str = "Windows job CPU and committed memory";

pub(super) fn capacity() -> io::Result<(u64, usize)> {
    let mut memory = MEMORYSTATUSEX {
        dwLength: size_of::<MEMORYSTATUSEX>() as u32,
        ..Default::default()
    };
    if unsafe { GlobalMemoryStatusEx(&mut memory) } == 0 {
        return Err(io::Error::last_os_error());
    }
    let cpus = unsafe { GetActiveProcessorCount(ALL_PROCESSOR_GROUPS) };
    if cpus == 0 {
        return Err(io::Error::last_os_error());
    }
    Ok((memory.ullTotalPhys, cpus as usize))
}

pub(super) fn command(_: Limits, executable: &Path) -> Command {
    Command::new(executable)
}

pub(super) struct Guard(OwnedHandle);

impl Guard {
    fn new(limits: Limits) -> io::Result<Self> {
        let handle = unsafe { CreateJobObjectW(null(), null()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        let job = Self(unsafe { OwnedHandle::from_raw_handle(handle) });
        let mut memory = JOBOBJECT_EXTENDED_LIMIT_INFORMATION::default();
        memory.BasicLimitInformation.LimitFlags =
            JOB_OBJECT_LIMIT_JOB_MEMORY | JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
        memory.JobMemoryLimit = usize::try_from(limits.memory)
            .map_err(|_| io::Error::other("RAM limit exceeds the process address range"))?;
        if unsafe {
            SetInformationJobObject(
                handle,
                JobObjectExtendedLimitInformation,
                (&raw const memory).cast(),
                size_of::<JOBOBJECT_EXTENDED_LIMIT_INFORMATION>() as u32,
            )
        } == 0
        {
            return Err(io::Error::last_os_error());
        }
        let mut cpu = JOBOBJECT_CPU_RATE_CONTROL_INFORMATION::default();
        cpu.ControlFlags =
            JOB_OBJECT_CPU_RATE_CONTROL_ENABLE | JOB_OBJECT_CPU_RATE_CONTROL_HARD_CAP;
        cpu.Anonymous.CpuRate = u32::from(limits.cpu) * 100;
        if unsafe {
            SetInformationJobObject(
                handle,
                JobObjectCpuRateControlInformation,
                (&raw const cpu).cast(),
                size_of::<JOBOBJECT_CPU_RATE_CONTROL_INFORMATION>() as u32,
            )
        } == 0
        {
            return Err(io::Error::last_os_error());
        }
        Ok(job)
    }

    pub(super) fn check(&mut self, _: &mut Child) -> io::Result<()> {
        Ok(())
    }

    pub(super) fn kill(&mut self, _: &mut Child) -> io::Result<()> {
        if unsafe { TerminateJobObject(self.0.as_raw_handle(), 1) } == 0 {
            return Err(io::Error::last_os_error());
        }
        Ok(())
    }
}

pub(super) fn spawn(limits: Limits, mut command: Command) -> io::Result<(Child, Guard)> {
    let guard = Guard::new(limits)?;
    command.creation_flags(CREATE_SUSPENDED | CREATE_NO_WINDOW);
    let mut child = command.spawn()?;
    let ready = (|| {
        if unsafe { AssignProcessToJobObject(guard.0.as_raw_handle(), child.as_raw_handle()) } == 0
        {
            return Err(io::Error::last_os_error());
        }
        resume_initial_thread(child.id())
    })();
    if let Err(error) = ready {
        let _ = child.kill();
        let _ = child.wait();
        return Err(error);
    }
    Ok((child, guard))
}

fn resume_initial_thread(pid: u32) -> io::Result<()> {
    let snapshot = unsafe { CreateToolhelp32Snapshot(TH32CS_SNAPTHREAD, 0) };
    if snapshot == windows_sys::Win32::Foundation::INVALID_HANDLE_VALUE {
        return Err(io::Error::last_os_error());
    }
    let snapshot = unsafe { OwnedHandle::from_raw_handle(snapshot) };
    let mut entry = THREADENTRY32 {
        dwSize: size_of::<THREADENTRY32>() as u32,
        ..Default::default()
    };
    let mut found = unsafe { Thread32First(snapshot.as_raw_handle(), &mut entry) };
    while found != 0 {
        if entry.th32OwnerProcessID == pid {
            let thread = unsafe { OpenThread(THREAD_SUSPEND_RESUME, 0, entry.th32ThreadID) };
            if thread.is_null() {
                return Err(io::Error::last_os_error());
            }
            let thread = unsafe { OwnedHandle::from_raw_handle(thread) };
            let count = unsafe { ResumeThread(thread.as_raw_handle()) };
            return match count {
                1 => Ok(()),
                u32::MAX => Err(io::Error::last_os_error()),
                _ => Err(io::Error::other("unexpected suspended worker thread state")),
            };
        }
        entry.dwSize = size_of::<THREADENTRY32>() as u32;
        found = unsafe { Thread32Next(snapshot.as_raw_handle(), &mut entry) };
    }
    Err(io::Error::new(
        io::ErrorKind::NotFound,
        "suspended worker thread is unavailable",
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::worker::resources::GIB;
    use std::ptr::null_mut;
    use windows_sys::Win32::System::JobObjects::QueryInformationJobObject;
    use windows_sys::Win32::System::Memory::{
        MEM_COMMIT, MEM_RESERVE, PAGE_READWRITE, VirtualAlloc,
    };

    #[test]
    fn child_starts_inside_the_cpu_and_memory_job() {
        const HELPER: &str = "KIRA_RESOURCE_LIMIT_TEST_CHILD";
        if std::env::var_os(HELPER).is_some() {
            let mut cpu = JOBOBJECT_CPU_RATE_CONTROL_INFORMATION::default();
            let queried = unsafe {
                QueryInformationJobObject(
                    null_mut(),
                    JobObjectCpuRateControlInformation,
                    (&raw mut cpu).cast(),
                    size_of_val(&cpu) as u32,
                    null_mut(),
                )
            };
            assert_ne!(queried, 0, "{}", io::Error::last_os_error());
            assert_eq!(
                cpu.ControlFlags,
                JOB_OBJECT_CPU_RATE_CONTROL_ENABLE | JOB_OBJECT_CPU_RATE_CONTROL_HARD_CAP
            );
            assert_eq!(unsafe { cpu.Anonymous.CpuRate }, 1000);
            let allocation = unsafe {
                VirtualAlloc(
                    null(),
                    2 * GIB as usize,
                    MEM_RESERVE | MEM_COMMIT,
                    PAGE_READWRITE,
                )
            };
            assert!(
                allocation.is_null(),
                "the OS accepted a commitment larger than the job RAM limit"
            );
            return;
        }
        let limits = Limits {
            cpu: 10,
            memory: GIB,
            cpus: 1,
        };
        let mut command = limits.command(&std::env::current_exe().unwrap());
        command
            .args([
                "--exact",
                "worker::resources::platform::tests::child_starts_inside_the_cpu_and_memory_job",
                "--nocapture",
            ])
            .env(HELPER, "1");
        let mut child = limits.spawn(command).unwrap();
        assert!(child.wait().unwrap().success());
    }
}
