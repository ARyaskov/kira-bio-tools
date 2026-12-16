use std::io::Write;
use std::process::ChildStdin;
use std::sync::{
    atomic::{AtomicBool, Ordering},
    mpsc::{self, Receiver, Sender},
};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use super::{Cli, Config, Event, Line, ManagedChild, Marker, capture, number, spawn_cli};

const POLL_INTERVAL: Duration = Duration::from_millis(50);

pub(super) struct JobSession {
    child: ManagedChild,
    input: Option<ChildStdin>,
    lines: Option<Receiver<Line>>,
    readers: [Option<JoinHandle<()>>; 2],
    last_error: Option<String>,
}

impl JobSession {
    pub(super) fn start(
        config: &Config,
        events: &Sender<Event>,
        stop: &AtomicBool,
    ) -> Result<Self, String> {
        Self::open(config, events, stop, Cli::AlignSession, "Alignment")
    }

    pub(super) fn pileup(
        config: &Config,
        events: &Sender<Event>,
        stop: &AtomicBool,
    ) -> Result<Self, String> {
        Self::open(config, events, stop, Cli::RunSession, "Pileup")
    }

    fn open(
        config: &Config,
        events: &Sender<Event>,
        stop: &AtomicBool,
        mode: Cli,
        stage: &str,
    ) -> Result<Self, String> {
        let child = spawn_cli(config, mode, events)?;
        let mut session = Self::attach(child);
        session.expect("ready", None, events, stop, |_| ())?;
        let _ = events.send(Event::Log {
            message: format!("{stage} session ready (PID {})", session.child.id()),
            detailed: false,
        });
        Ok(session)
    }

    fn attach(mut child: ManagedChild) -> Self {
        let (sender, lines) = mpsc::sync_channel(128);
        let stdout = capture(child.stdout.take().unwrap(), false, sender.clone());
        let stderr = capture(child.stderr.take().unwrap(), true, sender);
        let input = child.stdin.take();
        Self {
            child,
            input,
            lines: Some(lines),
            readers: [Some(stdout), Some(stderr)],
            last_error: None,
        }
    }

    pub(super) fn execute(
        &mut self,
        task: usize,
        events: &Sender<Event>,
        stop: &AtomicBool,
        on_progress: impl FnMut(Marker),
    ) -> Result<(), String> {
        self.last_error = None;
        let input = self.input.as_mut().expect("running worker session");
        writeln!(input, "{task}")
            .and_then(|()| input.flush())
            .map_err(|error| format!("Could not send worker job {task}: {error}"))?;
        self.expect(
            &format!("done {task}"),
            Some(task),
            events,
            stop,
            on_progress,
        )
    }

    fn expect(
        &mut self,
        expected: &str,
        task: Option<usize>,
        events: &Sender<Event>,
        stop: &AtomicBool,
        mut on_progress: impl FnMut(Marker),
    ) -> Result<(), String> {
        let failed = task.map(|task| format!("error {task}"));
        while !stop.load(Ordering::Relaxed) {
            self.child
                .check_limits()
                .map_err(|error| error.to_string())?;
            match self.lines.as_ref().unwrap().recv_timeout(POLL_INTERVAL) {
                Ok(line) if !line.stderr && line.text == expected => return Ok(()),
                Ok(line) if !line.stderr && Some(line.text.as_str()) == failed.as_deref() => {
                    while let Ok(line) = self.lines.as_ref().unwrap().try_recv() {
                        self.relay(line, task, events, &mut on_progress);
                    }
                    return Err(self.error(format!("Worker job {} failed", task.unwrap())));
                }
                Ok(line) => self.relay(line, task, events, &mut on_progress),
                Err(mpsc::RecvTimeoutError::Timeout) => {}
                Err(mpsc::RecvTimeoutError::Disconnected) => {
                    let status = self
                        .child
                        .wait()
                        .map_err(|error| format!("Could not wait for worker session: {error}"))?;
                    return Err(self.error(format!(
                        "Worker session ended with {status} while waiting for {expected}"
                    )));
                }
            }
        }
        Err("Worker session interrupted".into())
    }

    fn relay(
        &mut self,
        line: Line,
        task: Option<usize>,
        events: &Sender<Event>,
        on_progress: &mut impl FnMut(Marker),
    ) {
        if line.stderr
            && let Some((id, current, total)) = parse_alignment_progress(&line.text)
            && Some(id) == task
        {
            on_progress(Marker::Windows(current, total));
        }
        if line.stderr
            && let Some(marker) = super::parse_marker(&line.text, 0)
        {
            on_progress(marker);
        }
        let detailed = line.text.starts_with("[KIRA_SOLID_ALIGNMENT_PROGRESS] ")
            || line.text.starts_with("[KIRA_SOLID_PROGRESS] ")
            || line.text.starts_with("[KIRA_BT] ");
        if line.stderr && !detailed && !line.text.is_empty() {
            self.last_error = Some(line.text.clone());
        }
        let _ = events.send(Event::Log {
            message: line.text,
            detailed,
        });
    }

    fn error(&self, message: String) -> String {
        match &self.last_error {
            Some(error) => format!("{message}: {error}"),
            None => message,
        }
    }

    pub(super) fn close(mut self, events: &Sender<Event>) -> Result<(), String> {
        drop(self.input.take());
        let deadline = Instant::now() + Duration::from_secs(5);
        while Instant::now() < deadline {
            if let Some(status) = self.child.try_wait().map_err(|error| error.to_string())? {
                return if status.success() {
                    Ok(())
                } else {
                    Err(self.error(format!("Worker session ended with {status}")))
                };
            }
            match self.lines.as_ref().unwrap().recv_timeout(POLL_INTERVAL) {
                Ok(line) => self.relay(line, None, events, &mut |_| ()),
                Err(mpsc::RecvTimeoutError::Timeout) => {}
                Err(mpsc::RecvTimeoutError::Disconnected) => std::thread::sleep(POLL_INTERVAL),
            }
        }
        Err("Worker session did not exit after its input closed".into())
    }
}

fn parse_alignment_progress(line: &str) -> Option<(usize, usize, usize)> {
    let mut fields = line
        .strip_prefix("[KIRA_SOLID_ALIGNMENT_PROGRESS] ")?
        .split(' ');
    let task = number(fields.next()?)?;
    let current = number(fields.next()?)?;
    let total = number(fields.next()?)?;
    fields.next().is_none().then_some((task, current, total))
}

impl Drop for JobSession {
    fn drop(&mut self) {
        drop(self.input.take());
        drop(self.lines.take());
        if !matches!(self.child.try_wait(), Ok(Some(_))) {
            let _ = self.child.kill();
            let _ = self.child.wait();
        }
        for reader in self.readers.iter_mut().filter_map(Option::take) {
            let _ = reader.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, BufRead};
    use std::process::{Command, Stdio};

    use super::*;

    #[test]
    fn one_alignment_child_accepts_multiple_jobs_and_exits_on_eof() {
        const CHILD: &str = "KIRA_GUI_TEST_ALIGNMENT_SESSION_CHILD";
        if std::env::var_os(CHILD).is_some() {
            println!("\nready");
            io::stdout().flush().unwrap();
            let mut requests = Vec::new();
            for line in io::stdin().lock().lines() {
                let task = line.unwrap().parse::<usize>().unwrap();
                requests.push(task);
                eprintln!("[KIRA_SOLID_ALIGNMENT_PROGRESS] {task} 1 1");
                println!("done {task}");
                io::stdout().flush().unwrap();
            }
            assert_eq!(requests, [7, 31]);
            return;
        }

        let namespace = module_path!().split_once("::").unwrap().1;
        let mut command = Command::new(std::env::current_exe().unwrap());
        command
            .arg(format!(
                "{namespace}::one_alignment_child_accepts_multiple_jobs_and_exits_on_eof"
            ))
            .args(["--exact", "--nocapture"])
            .env(CHILD, "1")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        let (events, _receiver) = mpsc::channel();
        let stop = AtomicBool::new(false);
        let mut session = JobSession::attach(ManagedChild::test_child(command));
        session
            .expect("ready", None, &events, &stop, |_| ())
            .unwrap();
        session.execute(7, &events, &stop, |_| ()).unwrap();
        session.execute(31, &events, &stop, |_| ()).unwrap();
        session.close(&events).unwrap();
    }

    #[test]
    fn alignment_progress_is_task_specific() {
        assert_eq!(
            parse_alignment_progress("[KIRA_SOLID_ALIGNMENT_PROGRESS] 31 8 10"),
            Some((31, 8, 10))
        );
        assert_eq!(parse_alignment_progress("[KIRA_SOLID_PROGRESS] 8 10"), None);
        assert_eq!(
            parse_alignment_progress("[KIRA_SOLID_ALIGNMENT_PROGRESS] 31 8 10 extra"),
            None
        );
    }
}
