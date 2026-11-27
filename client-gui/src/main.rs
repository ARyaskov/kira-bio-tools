#![cfg_attr(windows, windows_subsystem = "windows")]

use std::cell::RefCell;
use std::collections::VecDeque;
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
    mpsc,
};
use std::thread::JoinHandle;
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use directories::ProjectDirs;
use slint::{CloseRequestResponse, ComponentHandle, ModelRc, Timer, TimerMode, VecModel};

mod discovery;
mod storage;
mod worker;

use storage::{RunRecord, Settings};
use worker::{Config, Event, Outcome, Remote};

slint::include_modules!();

const LIVE_LOG_LINES: usize = 300;
const HISTORY_LIMIT: usize = 100;
const APP_NAME: &str = "kira-bt distributed client";

struct ActiveRun {
    stop: Arc<AtomicBool>,
    events: mpsc::Receiver<Event>,
    handle: JoinHandle<()>,
    started: SystemTime,
    genome: String,
    sample: String,
    processing_batch: bool,
}

struct App {
    directory: PathBuf,
    settings: Settings,
    history: Vec<RunRecord>,
    log: Option<File>,
    lines: VecDeque<String>,
    log_dirty: bool,
    active: Option<ActiveRun>,
    quitting: bool,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let directory = std::env::var_os("KIRA_BT_DISTRIBUTED_CLIENT_DATA_DIR")
        .or_else(|| std::env::var_os("KIRA_SOLID_CLIENT_DATA_DIR"))
        .map(PathBuf::from)
        .or_else(|| {
            ProjectDirs::from("org", "Kira", "SOLID Client")
                .map(|dirs| dirs.data_local_dir().to_owned())
        })
        .ok_or("cannot resolve the application data directory")?;
    let window = ClientWindow::new()?;
    let tray = ClientTray::new()?;
    let app = Rc::new(RefCell::new(App::open(directory, &window)));

    {
        let weak = window.as_weak();
        window.on_discover(move || {
            let Some(window) = weak.upgrade() else { return };
            window.set_searching(true);
            window.set_lan_endpoints(ModelRc::default());
            window.set_discovery_status("Looking for coordinators on this Wi-Fi network…".into());
            let weak = weak.clone();
            std::thread::spawn(move || {
                let result = discovery::scan();
                let _ = weak.upgrade_in_event_loop(move |window| {
                    window.set_searching(false);
                    match result {
                        Ok(endpoints) if !endpoints.is_empty() => {
                            let model = endpoints
                                .into_iter()
                                .map(slint::SharedString::from)
                                .collect::<Vec<_>>();
                            window.set_lan_endpoints(ModelRc::new(VecModel::from(model)));
                            window
                                .set_discovery_status("Choose a coordinator you recognize.".into());
                        }
                        Ok(_) => window.set_discovery_status(
                            "No coordinator found. You can still enter its HTTPS URL.".into(),
                        ),
                        Err(error) => window
                            .set_discovery_status(format!("LAN search failed: {error}").into()),
                    }
                });
            });
        });
    }
    {
        let weak = window.as_weak();
        let app = Rc::clone(&app);
        window.on_start(move || {
            if let Some(window) = weak.upgrade() {
                let mut app = app.borrow_mut();
                let result = app.start(&window);
                app.report(&window, result);
            }
        });
    }
    {
        let weak = window.as_weak();
        let app = Rc::clone(&app);
        window.on_stop(move || {
            if let Some(window) = weak.upgrade() {
                app.borrow_mut().stop(&window);
            }
        });
    }
    {
        let weak = window.as_weak();
        let app = Rc::clone(&app);
        window.on_save_settings(move || {
            if let Some(window) = weak.upgrade() {
                let mut app = app.borrow_mut();
                let result = app.save_settings(&window);
                if result.is_ok() {
                    app.write_log("Settings saved");
                    window.set_notice("Settings saved.".into());
                }
                app.report(&window, result);
            }
        });
    }
    {
        let weak = window.as_weak();
        let app = Rc::clone(&app);
        window.on_export_log(move || {
            if let Some(window) = weak.upgrade() {
                let mut app = app.borrow_mut();
                let result = app.export_log(&window);
                app.report(&window, result);
            }
        });
    }
    {
        let weak = window.as_weak();
        tray.on_reveal(move || {
            if let Some(window) = weak.upgrade() {
                let _ = window.show();
            }
        });
    }
    {
        let weak = window.as_weak();
        let app = Rc::clone(&app);
        tray.on_stop_and_exit(move || {
            let mut app = app.borrow_mut();
            app.quitting = true;
            if let Some(window) = weak.upgrade() {
                app.stop(&window);
            }
            if app.active.is_none() {
                let _ = slint::quit_event_loop();
            }
        });
    }
    let (notification_sender, notifications) = mpsc::channel();
    let notification_directory = app.borrow().directory.clone();
    window.window().on_close_requested(move || {
        let sender = notification_sender.clone();
        let directory = notification_directory.clone();
        std::thread::spawn(move || {
            let result = send_tray_notification(&directory).map_err(|error| error.to_string());
            let _ = sender.send(result);
        });
        CloseRequestResponse::HideWindow
    });

    let timer = Timer::default();
    let weak = window.as_weak();
    let owner = Rc::clone(&app);
    timer.start(TimerMode::Repeated, Duration::from_millis(120), move || {
        if let Some(window) = weak.upgrade() {
            let mut app = owner.borrow_mut();
            for notification in notifications.try_iter() {
                match notification {
                    Ok(()) => app.write_log("System tray notification submitted"),
                    Err(error) => {
                        app.write_log(&format!("Cannot send system tray notification: {error}"))
                    }
                }
            }
            app.poll(&window);
            if app.quitting && app.active.is_none() {
                let _ = slint::quit_event_loop();
            }
        }
    });
    window.show()?;
    tray.show()?;
    if std::env::args_os().skip(1).any(|arg| arg == "--start") {
        window.invoke_start();
    }
    let result = slint::run_event_loop();
    drop(timer);
    if let Some(run) = app.borrow_mut().active.take() {
        run.stop.store(true, Ordering::Relaxed);
        let _ = run.handle.join();
    }
    result?;
    Ok(())
}

fn send_tray_notification(directory: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let mut notification = notify_rust::Notification::new();
    notification
        .appname(APP_NAME)
        .summary(APP_NAME)
        .body("The application is still running in the system tray.");
    #[cfg(windows)]
    {
        const APP_ID: &str = "Kira.BioTools.DistributedClient";
        const ICON_BYTES: &[u8] = include_bytes!("../assets/solid.png");

        let directory = std::path::absolute(directory)?;
        let icon = directory.join("notification-icon.png");
        if !fs::read(&icon).is_ok_and(|existing| existing == ICON_BYTES) {
            fs::create_dir_all(&directory)?;
            let mut file = tempfile::NamedTempFile::new_in(&directory)?;
            file.write_all(ICON_BYTES)?;
            file.persist(&icon)?;
        }
        let registration = windows_registry::CURRENT_USER
            .create(format!(r"Software\Classes\AppUserModelId\{APP_ID}"))?;
        registration.set_string("DisplayName", APP_NAME)?;
        registration.set_hstring("IconUri", &icon.as_path().into())?;
        notification.app_id(APP_ID);
    }
    #[cfg(not(windows))]
    let _ = directory;
    notification.show()?;
    Ok(())
}

impl App {
    fn open(directory: PathBuf, window: &ClientWindow) -> Self {
        let mut issues = Vec::new();
        let mut settings: Settings = load_with_notice(&directory, "settings.json", &mut issues);
        if settings.client_id.is_empty() {
            match storage::generate_client_id() {
                Ok(id) => settings.client_id = id,
                Err(error) => issues.push(format!("Cannot create a unique client ID: {error}")),
            }
        }
        window.set_client_name(settings.client_name.clone().into());
        window.set_generated_name(storage::default_client_name(&settings.client_id).into());
        let history = load_with_notice(&directory, "history.json", &mut issues);
        let log_path = directory.join("client.log");
        let log = open_log(&log_path)
            .map_err(|error| issues.push(format!("Cannot write log: {error}")))
            .ok();
        window.set_dark(settings.dark);
        window.set_verbose(settings.verbose);
        window.set_job_directory(settings.job_directory.clone().into());
        window.set_server_url(settings.server_url.clone().into());
        window.set_wait_for_work(settings.wait_for_work);
        window.set_server_work_directory(settings.server_work_directory.clone().into());
        if let Ok(token) = std::env::var("KIRA_SOLID_SERVER_TOKEN") {
            window.set_server_token(token.into());
        }
        window.set_reference_path(settings.reference_path.clone().into());
        window.set_index_path(settings.index_path.clone().into());
        window.set_executable_path(settings.executable_path.clone().into());
        window.set_worker_index(settings.worker_index.clone().into());
        window.set_worker_count(settings.worker_count.clone().into());
        window.set_cpu_percent(i32::from(settings.cpu_percent));
        window.set_ram_percent(i32::from(settings.ram_percent));
        window.set_log_location(log_path.to_string_lossy().into_owned().into());
        let mut app = Self {
            directory,
            settings,
            history,
            log,
            lines: VecDeque::new(),
            log_dirty: false,
            active: None,
            quitting: false,
        };
        app.refresh_history(window);
        app.write_log(&format!("{APP_NAME} started"));
        for issue in issues {
            window.set_notice(issue.clone().into());
            app.write_log(&issue);
        }
        app
    }

    fn save_settings(&mut self, window: &ClientWindow) -> Result<(), String> {
        let server_url = window.get_server_url().trim().to_owned();
        if !server_url.is_empty() {
            Remote::parse_endpoint(&server_url)?;
        }
        let client_name = window.get_client_name().trim().to_owned();
        if !storage::valid_client_name(&client_name) {
            return Err(
                "Use up to 80 ASCII letters, digits, hyphens or underscores in the client name."
                    .into(),
            );
        }
        let settings = Settings {
            client_id: self.settings.client_id.clone(),
            client_name,
            dark: window.get_dark(),
            verbose: window.get_verbose(),
            job_directory: window.get_job_directory().to_string(),
            server_url,
            wait_for_work: window.get_wait_for_work(),
            server_work_directory: window.get_server_work_directory().trim().to_owned(),
            reference_path: window.get_reference_path().to_string(),
            index_path: window.get_index_path().trim().to_owned(),
            executable_path: window.get_executable_path().to_string(),
            worker_index: window.get_worker_index().to_string(),
            worker_count: window.get_worker_count().to_string(),
            cpu_percent: storage::resource_percent(window.get_cpu_percent()),
            ram_percent: storage::resource_percent(window.get_ram_percent()),
        };
        storage::save(&self.directory.join("settings.json"), &settings)
            .map_err(|error| format!("Cannot save settings: {error}"))?;
        self.settings = settings;
        Ok(())
    }

    fn start(&mut self, window: &ClientWindow) -> Result<(), String> {
        if self.active.is_some() || self.quitting {
            return Ok(());
        }
        self.save_settings(window)?;
        let index = self
            .settings
            .worker_index
            .trim()
            .parse::<usize>()
            .map_err(|_| "Worker index must be a whole number.")?;
        let (workers, remote) = if self.settings.server_url.is_empty() {
            let workers = self
                .settings
                .worker_count
                .trim()
                .parse::<usize>()
                .map_err(|_| "Worker count must be a positive whole number.")?;
            if index >= workers {
                return Err("Worker index must be less than worker count.".into());
            }
            if self.settings.job_directory.trim().is_empty() {
                return Err("Set Local job directory in Settings to start processing.".into());
            }
            (workers, None)
        } else {
            if self.settings.client_id.is_empty() {
                return Err("Cannot connect without a unique client ID. Restart the application and try again.".into());
            }
            let name = if self.settings.client_name.is_empty() {
                storage::default_client_name(&self.settings.client_id)
            } else {
                self.settings.client_name.clone()
            };
            (
                0,
                Some(
                    Remote::new(
                        &self.settings.server_url,
                        window.get_server_token().as_str(),
                    )?
                    .waiting(self.settings.wait_for_work)
                    .identified(self.settings.client_id.clone(), name),
                ),
            )
        };
        for (label, value) in [
            ("Reference FASTA", &self.settings.reference_path),
            ("Kira CLI executable", &self.settings.executable_path),
        ] {
            if value.trim().is_empty() {
                return Err(format!("Set {label} in Settings to start processing."));
            }
        }
        let config = Config {
            executable: self.settings.executable_path.trim().into(),
            jobs: if remote.is_some() {
                if self.settings.server_work_directory.is_empty() {
                    self.directory.clone()
                } else {
                    self.settings.server_work_directory.as_str().into()
                }
            } else {
                self.settings.job_directory.trim().into()
            },
            reference: self.settings.reference_path.trim().into(),
            index: (!self.settings.index_path.is_empty())
                .then(|| self.settings.index_path.as_str().into()),
            worker_index: index,
            workers,
            remote,
            cpu_percent: self.settings.cpu_percent,
            ram_percent: self.settings.ram_percent,
        };
        let genome = config
            .reference
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        let (events, receiver) = mpsc::channel();
        let stop = Arc::new(AtomicBool::new(false));
        let handle = worker::spawn(config, events, Arc::clone(&stop));
        self.active = Some(ActiveRun {
            stop,
            events: receiver,
            handle,
            started: SystemTime::now(),
            genome: genome.clone(),
            sample: String::new(),
            processing_batch: workers != 0 || !self.settings.wait_for_work,
        });
        window.set_notice("".into());
        window.set_genome(genome.into());
        window.set_running(true);
        window.set_has_progress(false);
        window.set_progress(0.0);
        window.set_progress_label("Preparing".into());
        if workers == 0 {
            window.set_phase("Requesting assignment from server".into());
            self.write_log(&format!("Started server worker {index}"));
        } else {
            window.set_phase("Loading exported jobs".into());
            self.write_log(&format!("Started worker {index} of {workers}"));
        }
        Ok(())
    }

    fn stop(&mut self, window: &ClientWindow) {
        if let Some(run) = &self.active
            && !run.stop.swap(true, Ordering::Relaxed)
        {
            window.set_phase("Stopping…".into());
            self.write_log("Stop requested");
        }
    }

    fn poll(&mut self, window: &ClientWindow) {
        let (mut events, mut disconnected) = (Vec::new(), false);
        if let Some(run) = &self.active {
            for _ in 0..128 {
                match run.events.try_recv() {
                    Ok(event) => events.push(event),
                    Err(mpsc::TryRecvError::Disconnected) => {
                        disconnected = true;
                        break;
                    }
                    Err(mpsc::TryRecvError::Empty) => break,
                }
            }
        }
        for event in events {
            match event {
                Event::Presence { status } => window.set_presence_status(status.into()),
                Event::BatchStarted => {
                    if let Some(run) = &mut self.active {
                        run.started = SystemTime::now();
                        run.sample.clear();
                        run.processing_batch = true;
                    }
                }
                Event::BatchCompleted => {
                    if let Some(run) = &mut self.active {
                        run.processing_batch = false;
                        let (genome, sample, started) =
                            (run.genome.clone(), run.sample.clone(), run.started);
                        self.record_run(window, "Completed", genome, sample, started);
                    }
                    window.set_has_progress(false);
                    window.set_progress(0.0);
                    window.set_progress_label("Ready for the next job".into());
                }
                Event::Started {
                    genome,
                    sample,
                    total,
                    unit,
                } => {
                    if let Some(run) = &mut self.active {
                        run.genome.clone_from(&genome);
                        run.sample.clone_from(&sample);
                    }
                    window.set_genome(
                        if sample.is_empty() {
                            genome
                        } else {
                            format!("{sample} · {genome}")
                        }
                        .into(),
                    );
                    window.set_progress_label(format!("0 / {total} {unit}").into());
                    window.set_has_progress(total > 0);
                }
                Event::Progress {
                    phase,
                    completed,
                    total,
                    fraction,
                    unit,
                } => {
                    if self
                        .active
                        .as_ref()
                        .is_some_and(|run| !run.stop.load(Ordering::Relaxed))
                    {
                        window.set_phase(phase.into());
                    }
                    if fraction.is_finite() {
                        window.set_progress(fraction.clamp(0.0, 1.0));
                    }
                    window.set_progress_label(format!("{completed} / {total} {unit}").into());
                }
                Event::Phase(phase) => {
                    if self
                        .active
                        .as_ref()
                        .is_some_and(|run| !run.stop.load(Ordering::Relaxed))
                    {
                        window.set_phase(phase.into());
                    }
                }
                Event::Log { message, detailed } => {
                    if !detailed || window.get_verbose() {
                        self.write_log(&message);
                    }
                }
                Event::Finished { status } => self.finish(window, status),
            }
        }
        if disconnected && self.active.is_some() {
            self.finish(
                window,
                Outcome::Failed("Worker disconnected before reporting its result.".into()),
            );
        }
        let (dark, verbose) = (window.get_dark(), window.get_verbose());
        if self.settings.dark != dark || self.settings.verbose != verbose {
            if self.settings.verbose != verbose {
                self.write_log(if verbose {
                    "Detailed diagnostics enabled"
                } else {
                    "Detailed diagnostics disabled"
                });
            }
            self.settings.dark = dark;
            self.settings.verbose = verbose;
            if let Err(error) = storage::save(&self.directory.join("settings.json"), &self.settings)
            {
                self.report(window, Err(format!("Cannot save preferences: {error}")));
            }
        }
        if self.log_dirty {
            window.set_diagnostic_text(
                self.lines
                    .iter()
                    .cloned()
                    .collect::<Vec<_>>()
                    .join("\n")
                    .into(),
            );
            self.log_dirty = false;
        }
    }

    fn finish(&mut self, window: &ClientWindow, outcome: Outcome) {
        let Some(run) = self.active.take() else {
            return;
        };
        let _ = run.handle.join();
        let status = match outcome {
            Outcome::Completed => {
                window.set_progress(1.0);
                "Completed"
            }
            Outcome::Stopped => "Stopped",
            Outcome::Failed(error) => {
                self.report(window, Err(error));
                "Failed"
            }
        };
        window.set_running(false);
        window.set_presence_status("Server not connected".into());
        window.set_phase(status.into());
        if run.processing_batch {
            self.record_run(window, status, run.genome, run.sample, run.started);
        }
    }

    fn record_run(
        &mut self,
        window: &ClientWindow,
        status: &str,
        genome: String,
        sample: String,
        started: SystemTime,
    ) {
        self.write_log(&format!("Run {status}: {genome}"));
        self.history.insert(
            0,
            RunRecord {
                genome,
                sample,
                started: humantime::format_rfc3339_seconds(started).to_string(),
                seconds: started.elapsed().unwrap_or_default().as_secs(),
                status: status.to_owned(),
            },
        );
        self.history.truncate(HISTORY_LIMIT);
        self.refresh_history(window);
        if let Err(error) = storage::save(&self.directory.join("history.json"), &self.history) {
            self.report(window, Err(format!("Cannot save history: {error}")));
        }
    }

    fn refresh_history(&self, window: &ClientWindow) {
        let entries: Vec<HistoryEntry> = self
            .history
            .iter()
            .map(|record| HistoryEntry {
                genome: if record.sample.is_empty() {
                    record.genome.clone()
                } else {
                    format!("{} · {}", record.sample, record.genome)
                }
                .into(),
                detail: format!(
                    "{} · {}",
                    record.started.replace('T', " "),
                    humantime::format_duration(Duration::from_secs(record.seconds))
                )
                .into(),
                status: record.status.clone().into(),
            })
            .collect();
        window.set_history(ModelRc::new(VecModel::from(entries)));
    }

    fn write_log(&mut self, text: &str) {
        let label = humantime::format_rfc3339_seconds(SystemTime::now()).to_string();
        for line in text.lines() {
            let entry = format!("{label}  {line}");
            if let Some(log) = &mut self.log
                && writeln!(log, "{entry}").is_err()
            {
                self.log = None;
                self.lines
                    .push_back("Diagnostic log could not be written to disk.".to_owned());
            }
            self.lines.push_back(entry);
            while self.lines.len() > LIVE_LOG_LINES {
                self.lines.pop_front();
            }
        }
        self.log_dirty = true;
    }

    fn export_log(&mut self, window: &ClientWindow) -> Result<(), String> {
        let id = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_millis();
        let path = self.directory.join(format!("diagnostics-{id}.log"));
        let source = self.directory.join("client.log");
        if self.log.is_some() {
            fs::copy(source, &path).map_err(|error| format!("Cannot export log: {error}"))?;
        } else {
            fs::write(
                &path,
                self.lines.iter().cloned().collect::<Vec<_>>().join("\n"),
            )
            .map_err(|error| format!("Cannot export log: {error}"))?;
        }
        window.set_notice(format!("Saved {}", path.display()).into());
        window.set_log_location(path.to_string_lossy().into_owned().into());
        Ok(())
    }

    fn report(&mut self, window: &ClientWindow, result: Result<(), String>) {
        if let Err(error) = result {
            window.set_notice(error.clone().into());
            self.write_log(&error);
        }
    }
}

fn load_with_notice<T: Default + serde::de::DeserializeOwned>(
    directory: &Path,
    filename: &str,
    issues: &mut Vec<String>,
) -> T {
    storage::load(&directory.join(filename)).unwrap_or_else(|error| {
        issues.push(format!("Could not read {filename}: {error}"));
        T::default()
    })
}

fn open_log(path: &Path) -> std::io::Result<File> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)?;
    }
    if fs::metadata(path).is_ok_and(|metadata| metadata.len() > 4 * 1024 * 1024) {
        fs::copy(path, path.with_extension("previous.log"))?;
        return File::create(path);
    }
    OpenOptions::new().create(true).append(true).open(path)
}

#[cfg(test)]
mod tests {
    use super::*;
    use slint::platform::{PointerEventButton, WindowEvent};
    use slint::{LogicalPosition, LogicalSize};

    #[test]
    fn sidebar_tabs_open_on_the_first_click() {
        i_slint_backend_testing::init_no_event_loop();
        let client = ClientWindow::new().unwrap();
        let window = client.window();
        window.set_size(LogicalSize::new(1060.0, 710.0));
        client.show().unwrap();

        assert_eq!(client.get_page(), 0);
        for (position, page) in [
            (LogicalPosition::new(75.0, 178.0), 1),
            (LogicalPosition::new(174.0, 230.0), 2),
            (LogicalPosition::new(21.0, 126.0), 0),
        ] {
            let button = PointerEventButton::Left;
            window.dispatch_event(WindowEvent::PointerMoved { position });
            window.dispatch_event(WindowEvent::PointerPressed { position, button });
            window.dispatch_event(WindowEvent::PointerReleased { position, button });
            assert_eq!(client.get_page(), page);
        }
    }

    #[test]
    #[cfg(debug_assertions)]
    fn resource_limit_controls_bound_values_and_save_them() {
        use i_slint_backend_testing::ElementHandle;

        i_slint_backend_testing::init_no_event_loop();
        let directory = tempfile::tempdir().unwrap();
        let client = ClientWindow::new().unwrap();
        client.window().set_size(LogicalSize::new(840.0, 590.0));
        let mut app = App::open(directory.path().to_owned(), &client);
        client.show().unwrap();

        ElementHandle::find_by_accessible_label(&client, "Settings")
            .next()
            .unwrap()
            .invoke_accessible_default_action();
        assert_eq!(client.get_page(), 1);
        let limits = ["CPU limit (%)", "RAM limit (%)"].map(|label| {
            ElementHandle::find_by_accessible_label(&client, label)
                .find(|element| element.accessible_value().is_some())
                .unwrap_or_else(|| panic!("No resource control for {label}"))
        });
        for limit in &limits {
            assert_eq!(limit.accessible_value().unwrap().as_str(), "10");
            assert_eq!(limit.accessible_value_minimum(), Some(5.0));
            assert_eq!(limit.accessible_value_maximum(), Some(90.0));
        }
        limits[0].set_accessible_value("1");
        limits[1].set_accessible_value("99");
        client.set_running(true);
        limits[0].set_accessible_value("20");
        assert_eq!(
            (client.get_cpu_percent(), client.get_ram_percent()),
            (5, 90)
        );
        client.set_running(false);

        app.save_settings(&client).unwrap();
        let restored = ClientWindow::new().unwrap();
        App::open(directory.path().to_owned(), &restored);
        assert_eq!(
            (restored.get_cpu_percent(), restored.get_ram_percent()),
            (5, 90)
        );
    }
}
