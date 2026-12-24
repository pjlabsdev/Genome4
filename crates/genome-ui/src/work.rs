//! Alles, was warten kann, läuft neben der Oberfläche: Ordner beobachten, Werkzeuge abfragen,
//! Dateien auswählen, auf das Ende eines Laufs warten.

use eframe::egui::Context;
use genome_engine::data::{self, Follower, Job, Status};
use genome_engine::library::{Library, Sample, Settings};
use genome_engine::tools::{self, Tool};
use std::path::{Path, PathBuf};
use std::process::Child;
use std::sync::mpsc::{Receiver, RecvTimeoutError, Sender, channel};
use std::time::Duration;

/// Wofür eine Datei oder ein Ordner ausgewählt wurde.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pick {
    Input,
    Reference,
    SampleFolder,
    SamplesDir,
    DataDir,
    Program,
}

pub enum Msg {
    /// Proben und Ordner aus den Einstellungen, die gerade fehlen.
    Samples(Vec<Sample>, Vec<PathBuf>),
    Tools(Result<Vec<Tool>, String>),
    Picked(Pick, Vec<PathBuf>),
    Data(Result<Status, String>),
    /// Stand des Ladens; `false`: es ist zu Ende.
    DataJob(Job, bool),
    /// Der gestartete Prozess ist zu Ende; `None`: durch ein Signal.
    Ended(PathBuf, Option<i32>),
}

pub struct Work {
    ctx: Context,
    tx: Sender<Msg>,
    pub rx: Receiver<Msg>,
    watch: Sender<Settings>,
}

impl Work {
    pub fn new(ctx: &Context, home: PathBuf, settings: Settings) -> Work {
        let (tx, rx) = channel();
        let (watch, changed) = channel();
        let w = Work {
            ctx: ctx.clone(),
            tx,
            rx,
            watch,
        };
        let (tx, ctx) = (w.tx.clone(), w.ctx.clone());
        std::thread::spawn(move || watch_samples(home, settings, changed, tx, ctx));
        w
    }

    /// Ordner gleich neu lesen, z. B. nach Anlegen oder Start.
    pub fn refresh(&self, settings: &Settings) {
        let _ = self.watch.send(settings.clone());
    }

    fn spawn(&self, job: impl FnOnce() -> Option<Msg> + Send + 'static) {
        let (tx, ctx) = (self.tx.clone(), self.ctx.clone());
        std::thread::spawn(move || {
            if let Some(m) = job() {
                let _ = tx.send(m);
                ctx.request_repaint();
            }
        });
    }

    pub fn query_tools(&self, program: PathBuf, data_dir: Option<PathBuf>) {
        self.spawn(move || {
            let r = tools::query(&program, data_dir.as_deref()).map_err(|e| e.to_string());
            Some(Msg::Tools(r))
        });
    }

    pub fn query_data(&self, program: PathBuf, data_dir: Option<PathBuf>) {
        self.spawn(move || Some(Msg::Data(data::query(&program, data_dir.as_deref()))));
    }

    /// Verfolgt ein laufendes `genome data`, bis es endet. Mit `child` lässt es sich über den
    /// zurückgegebenen Sender anhalten; sonst hat es eine frühere Sitzung gestartet.
    pub fn follow_data(&self, dir: PathBuf, child: Option<Child>) -> Sender<()> {
        let (stop, asked) = channel();
        let (tx, ctx) = (self.tx.clone(), self.ctx.clone());
        std::thread::spawn(move || follow_data(&dir, child, &asked, &tx, &ctx));
        stop
    }

    pub fn wait(&self, dir: PathBuf, mut child: Child) {
        self.spawn(move || {
            let code = child.wait().ok().and_then(|s| s.code());
            Some(Msg::Ended(dir, code))
        });
    }

    /// Zeigt den Dateidialog des Systems. Er muss im Hauptfaden entstehen, gewartet wird daneben.
    pub fn pick(&self, what: Pick, title: &str, filter: Option<(&str, &[&str])>) {
        let mut d = rfd::AsyncFileDialog::new().set_title(title);
        if let Some((name, ext)) = filter {
            d = d.add_filter(name, ext);
        }
        let paths = |f: Vec<rfd::FileHandle>| f.iter().map(|h| h.path().to_path_buf()).collect();
        match what {
            Pick::Input => {
                let f = d.pick_files();
                self.spawn(move || Some(Msg::Picked(what, paths(pollster::block_on(f)?))));
            }
            Pick::Reference | Pick::Program => {
                let f = d.pick_file();
                self.spawn(move || Some(Msg::Picked(what, paths(vec![pollster::block_on(f)?]))));
            }
            Pick::SampleFolder | Pick::SamplesDir | Pick::DataDir => {
                let f = d.pick_folder();
                self.spawn(move || Some(Msg::Picked(what, paths(vec![pollster::block_on(f)?]))));
            }
        }
    }
}

fn follow_data(
    dir: &Path,
    mut child: Option<Child>,
    asked: &Receiver<()>,
    tx: &Sender<Msg>,
    ctx: &Context,
) {
    let mut log = Follower::new(dir);
    let mut last = None;
    let mut stopped = false;
    loop {
        // Erst das Ende feststellen, dann lesen: so fehlt keine letzte Zeile.
        let active = match &mut child {
            Some(c) => matches!(c.try_wait(), Ok(None)),
            None => data::is_busy(dir),
        };
        let _ = log.poll();
        // Scheitert schon der Start, steht im Protokoll nichts; der Rückgabewert sagt es.
        if let Some(c) = &mut child
            && let Ok(Some(s)) = c.try_wait()
            && !stopped
            && !s.success()
            && log.job.failures.is_empty()
        {
            log.job.failures.push(data::Failure {
                message: format!("genome data: {s}"),
                ..Default::default()
            });
        }
        if last.as_ref() != Some(&log.job) || !active {
            last = Some(log.job.clone());
            if tx.send(Msg::DataJob(log.job.clone(), active)).is_err() {
                return;
            }
            ctx.request_repaint();
        }
        if !active {
            return;
        }
        match asked.recv_timeout(Duration::from_millis(500)) {
            Ok(()) => {
                if let Some(c) = &mut child {
                    stopped = c.kill().is_ok();
                }
            }
            Err(RecvTimeoutError::Timeout) => {}
            // Die App schließt; das Laden geht weiter.
            Err(RecvTimeoutError::Disconnected) => return,
        }
    }
}

fn watch_samples(
    home: PathBuf,
    settings: Settings,
    changed: Receiver<Settings>,
    tx: Sender<Msg>,
    ctx: Context,
) {
    let mut library = Library {
        home,
        settings,
        problem: None,
    };
    let mut last: Option<(Vec<Sample>, Vec<PathBuf>)> = None;
    loop {
        let now = (library.samples(), library.missing());
        let pause = if now.0.iter().any(|s| s.alive) { 1 } else { 3 };
        if last.as_ref() != Some(&now) {
            last = Some(now.clone());
            if tx.send(Msg::Samples(now.0, now.1)).is_err() {
                return;
            }
            ctx.request_repaint();
        }
        match changed.recv_timeout(Duration::from_secs(pause)) {
            Ok(s) => library.settings = s,
            Err(RecvTimeoutError::Timeout) => {}
            Err(RecvTimeoutError::Disconnected) => return,
        }
    }
}

/// Öffnet eine Datei, einen Ordner oder eine Adresse mit dem Programm des Systems.
pub fn open_with_system(target: impl AsRef<std::ffi::OsStr>) -> Result<(), String> {
    open::that_detached(target).map_err(|e| e.to_string())
}
