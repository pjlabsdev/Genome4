//! Zustand der App und Aufbau des Fensters: Titelleiste, Menüband, Arbeitsfläche, Eigenschaften,
//! Statusleiste.

use crate::actions::{self, Cmd};
use crate::command::{self, Command};
use crate::format::Tr;
use crate::new_sample::Draft;
use crate::ribbon;
use crate::sample::{self, Opened, Tab};
use crate::theme::{self, bold, color, palette};
use crate::widgets::{self as w, Tone};
use crate::work::{Desktop, Msg, Pick, Work};
use crate::{file, panel, window};
use eframe::egui::{self, Context, CornerRadius, Frame, Key, Margin, Stroke, Ui};
use genome_engine::input;
use genome_engine::launch::{self, Launch};
use genome_engine::library::{Library, Sample};
use genome_engine::report::Certainty;
use genome_engine::run::{self, State};
use genome_engine::text::Lang;
use genome_engine::tools::Tool;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::rc::Rc;

/// Seiten im Bereich „Datei“.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub(crate) enum FilePage {
    Start,
    New,
    Open,
    Info,
    Data,
    Settings,
}

/// Antwort von `genome tools --json`.
pub(crate) enum Tools {
    Asking,
    Known(Vec<Tool>),
    /// Programm fehlt oder antwortet nicht wie erwartet.
    Unknown(String),
}

pub struct App {
    pub(crate) library: Library,
    system_lang: Lang,
    pub(crate) samples: Vec<Rc<Sample>>,
    /// Die erste Liste ist da.
    pub(crate) loaded: bool,
    /// Offene Seite im Bereich „Datei“; `None`: die Probe ist zu sehen.
    pub(crate) file: Option<FilePage>,
    /// Ansicht, bei der das Register „Ansicht“ aufgeschlagen wurde; wechselt sie, folgt ihr das
    /// Menüband wieder.
    pub(crate) view_register: Option<Tab>,
    /// Ausgeblendete Sicherheitsstufen der Befunde.
    pub(crate) hidden: Vec<Certainty>,
    /// Die Seitenleiste hat im Fenster Platz.
    pub(crate) panel_fits: bool,
    /// Übersicht der Tasten.
    pub(crate) keys: bool,
    /// Probe, deren Reiter schon ins Bild gerollt wurde.
    pub(crate) shown_page: Option<PathBuf>,
    pub(crate) draft: Draft,
    pub(crate) opened: Option<Opened>,
    pub(crate) program: Option<PathBuf>,
    pub(crate) tools: Tools,
    pub(crate) data: crate::data::Data,
    /// Proben, deren Lauf diese App gestartet hat und dessen Ende noch aussteht.
    pub(crate) children: Vec<PathBuf>,
    /// Letzte Zeilen des Programms je Probe, wenn es ohne `run.json` endete.
    pub(crate) outputs: BTreeMap<PathBuf, String>,
    /// Ordner aus den Einstellungen, die gerade fehlen.
    pub(crate) missing: Vec<PathBuf>,
    pub(crate) work: Work,
    pub(crate) command: Option<Command>,
    notice: Option<(Tone, String)>,
    /// Vergrößerung im vorigen Bild.
    zoom: f32,
}

impl App {
    pub fn new(
        ctx: &Context,
        library: Library,
        system_lang: Lang,
        desktop: Box<dyn Desktop>,
    ) -> App {
        theme::install(ctx, true);
        theme::choose(ctx, library.settings.theme);
        let mut app = App {
            work: Work::new(ctx, library.home.clone(), library.settings.clone(), desktop),
            library,
            system_lang,
            samples: Vec::new(),
            loaded: false,
            file: Some(FilePage::Start),
            view_register: None,
            hidden: Vec::new(),
            panel_fits: true,
            keys: false,
            shown_page: None,
            draft: Draft::default(),
            opened: None,
            program: None,
            tools: Tools::Asking,
            data: Default::default(),
            children: Vec::new(),
            outputs: BTreeMap::new(),
            missing: Vec::new(),
            command: None,
            notice: None,
            zoom: ctx.zoom_factor(),
        };
        app.scale(ctx);
        app.find_tools();
        if let Some(e) = &app.library.problem {
            let t = app.tr().f("settings-broken", &[("error", e)]);
            app.error(t);
        }
        app
    }

    pub(crate) fn tr(&self) -> Tr {
        Tr(self.library.settings.lang.unwrap_or(self.system_lang))
    }

    pub(crate) fn error(&mut self, text: String) {
        self.notice = Some((Tone::Error, text));
    }

    pub(crate) fn find_tools(&mut self) {
        let s = &self.library.settings;
        self.program = launch::find_program(s.program.as_deref());
        match &self.program {
            Some(p) => {
                self.tools = Tools::Asking;
                self.work.query_tools(p.clone(), s.data_dir.clone());
                self.work.query_data(p.clone(), s.data_dir.clone());
            }
            None => self.tools = Tools::Unknown(String::new()),
        }
    }

    fn scale(&self, ctx: &Context) {
        let size = self.library.settings.size.unwrap_or(100).clamp(50, 300);
        ctx.set_zoom_factor(f32::from(size) / 100.0);
    }

    /// Cmd mit Plus, Minus und 0 ändert egui selbst; hier wird daraus die Einstellung.
    fn keep_scale(&mut self, ctx: &Context) {
        let zoom = ctx.zoom_factor();
        if zoom == self.zoom {
            return;
        }
        self.zoom = zoom;
        let size = Some((zoom * 100.0).round() as u16).filter(|s| *s != 100);
        if size != self.library.settings.size {
            self.library.settings.size = size;
            self.settings_changed(ctx);
        }
    }

    /// Einstellungen sichern und überall anwenden.
    pub(crate) fn settings_changed(&mut self, ctx: &Context) {
        theme::choose(ctx, self.library.settings.theme);
        self.scale(ctx);
        if let Err(e) = self.library.save() {
            self.error(e.to_string());
        }
        self.work.refresh(&self.library.settings);
    }

    pub fn open_folder(&mut self, dir: PathBuf) {
        let dir = std::path::absolute(&dir).unwrap_or(dir);
        match self.library.add_folder(&dir) {
            Ok(true) => {
                self.work.refresh(&self.library.settings);
                self.select(&dir);
            }
            Ok(false) => {
                let t = self
                    .tr()
                    .f("folder-no-sample", &[("path", &dir.display().to_string())]);
                self.error(t);
            }
            Err(e) => self.error(e.to_string()),
        }
    }

    /// Öffnet eine Probe. Ist sie noch nicht in der Liste, wird sie gelesen.
    pub fn select(&mut self, dir: &Path) {
        if !self.samples.iter().any(|s| s.dir == dir) {
            let Some(s) = Sample::open(dir) else { return };
            self.samples.push(Rc::new(s));
        }
        if self.opened.as_ref().is_none_or(|o| o.dir != dir) {
            self.opened = Some(Opened::new(dir));
        }
        self.file = None;
        self.sync_reports();
    }

    /// Sucht in der Karte der offenen Probe, wie das Suchfeld.
    pub fn search_map(&mut self, text: &str) {
        if let Some(o) = &mut self.opened {
            o.tab = Some(sample::Tab::Map);
            o.map.search(text);
        }
    }

    pub(crate) fn current(&self) -> Option<Rc<Sample>> {
        let dir = &self.opened.as_ref()?.dir;
        self.samples.iter().find(|s| s.dir == *dir).cloned()
    }

    fn sync_reports(&mut self) {
        if let (Some(s), Some(o)) = (self.current(), self.opened.as_mut()) {
            o.sync(&s, &self.samples);
        }
    }

    /// Rechnet gerade eine andere Probe? Zwei Läufe zugleich brauchen mehr Arbeitsspeicher, als ein
    /// Rechner mit 16 GB hat; `genome run` plant ihn für einen.
    pub(crate) fn other_runs(&self, dir: &Path) -> bool {
        let alive = self.samples.iter().filter(|s| s.alive).map(|s| &s.dir);
        alive.chain(&self.children).any(|d| d != dir)
    }

    pub(crate) fn start(&mut self, s: &Sample) {
        let tr = self.tr();
        // Zwischen Klick und Sperre des Programms darf kein zweiter Start dazwischenkommen.
        if self.children.contains(&s.dir) {
            return;
        }
        if self.other_runs(&s.dir) {
            self.error(tr.t("gate-other-runs"));
            return;
        }
        let Some(program) = self.program.clone() else {
            self.error(tr.t("program-missing"));
            return;
        };
        let Some(file) = &s.file else {
            self.error(tr.t("start-no-input"));
            return;
        };
        if let Some(f) = file.input.files().into_iter().find(|f| !f.is_file()) {
            let t = tr.f("file-gone", &[("path", &f.display().to_string())]);
            self.error(t);
            return;
        }
        let set = &self.library.settings;
        let l = Launch {
            program,
            sample: s.name.clone(),
            dir: s.dir.clone(),
            input: file.input.clone(),
            reference: file.reference.clone().or_else(|| set.reference.clone()),
            data_dir: set.data_dir.clone(),
            threads: set.threads,
            tools: file.tools.clone(),
        };
        match l.start() {
            Ok(child) => {
                self.notice = None;
                self.children.push(s.dir.clone());
                self.outputs.remove(&s.dir);
                self.work.wait(s.dir.clone(), child);
                self.work.refresh(set);
                if let Some(o) = &mut self.opened {
                    o.started(&s.dir);
                }
            }
            Err(e) => self.error(tr.f("start-failed", &[("error", &e.to_string())])),
        }
    }

    pub(crate) fn cancel(&mut self, s: &Sample) {
        if let Err(e) = launch::cancel(&s.dir) {
            self.error(e.to_string());
        }
    }

    pub(crate) fn open_external(&mut self, target: impl AsRef<std::ffi::OsStr>) {
        if let Err(e) = self.work.open(target.as_ref()) {
            self.error(e);
        }
    }

    /// Dateien wurden gewählt oder ins Fenster gezogen.
    pub fn take_files(&mut self, paths: Vec<PathBuf>) {
        if let [one] = paths.as_slice()
            && one.is_dir()
        {
            self.open_folder(one.clone());
            return;
        }
        if paths.is_empty() {
            return;
        }
        self.file = Some(FilePage::New);
        self.draft.set_files(paths, &self.library.samples_dir());
    }

    fn receive(&mut self, ctx: &Context) {
        while let Ok(m) = self.work.rx.try_recv() {
            self.handle(ctx, m);
        }
    }

    pub(crate) fn handle(&mut self, ctx: &Context, m: Msg) {
        match m {
            Msg::Samples(list, missing) => {
                self.missing = missing;
                let first = !std::mem::replace(&mut self.loaded, true);
                self.samples = list.into_iter().map(Rc::new).collect();
                self.sync_reports();
                // Nach dem Öffnen gleich zeigen, was gerade läuft, sonst die erste Probe.
                if first
                    && self.file == Some(FilePage::Start)
                    && let Some(s) = self.samples.first()
                {
                    let dir = s.dir.clone();
                    self.select(&dir);
                }
            }
            Msg::Tools(Ok(t)) => self.tools = Tools::Known(t),
            Msg::Tools(Err(e)) => self.tools = Tools::Unknown(e),
            Msg::Data(r) => self.data_status(r),
            Msg::DataJob(job, active) => self.data_job(job, active),
            Msg::Ended(dir, code) => {
                self.work.refresh(&self.library.settings);
                self.children.retain(|d| *d != dir);
                if let Some(o) = last_words(self.tr(), &dir, code) {
                    self.outputs.insert(dir, o);
                }
            }
            Msg::Picked(what, paths) => {
                let Some(first) = paths.first().cloned() else {
                    return;
                };
                let s = &mut self.library.settings;
                match what {
                    Pick::Input => return self.take_files(paths),
                    Pick::SampleFolder => return self.open_folder(first),
                    Pick::Reference if self.file == Some(FilePage::New) => {
                        self.draft.reference = Some(first);
                        return;
                    }
                    Pick::Reference => s.reference = Some(first),
                    Pick::SamplesDir => s.samples_dir = Some(first),
                    Pick::DataDir => s.data_dir = Some(first),
                    Pick::Program => s.program = Some(first),
                }
                self.settings_changed(ctx);
                self.find_tools();
            }
        }
    }

    pub(crate) fn pick_input(&self) {
        let ext = ["bam", "cram", "gz", "fq", "fastq"];
        self.work.pick(
            Pick::Input,
            &self.tr().t("choose-files"),
            Some(("FASTQ, BAM, CRAM", &ext)),
        );
    }

    pub(crate) fn show_file(&mut self, page: FilePage) {
        if page == FilePage::New && self.file != Some(page) && self.draft.is_done() {
            self.draft = Draft::default();
        }
        self.file = Some(page);
    }

    /// Ansicht der offenen Probe; `None`, solange eine Seite im Bereich „Datei“ offen ist.
    pub(crate) fn view(&self) -> Option<Tab> {
        if self.file.is_some() {
            return None;
        }
        let (s, o) = (self.current()?, self.opened.as_ref()?);
        Some(o.view(&s))
    }

    /// Ergebnisseite des gezeigten Werkzeugs.
    pub(crate) fn tool_page(&self) -> Option<PathBuf> {
        let s = self.current()?;
        let step = s.run.as_ref()?.step(self.opened.as_ref()?.tool.as_ref()?)?;
        let html = (step.state == State::Done).then_some(step.files.html.as_ref()?)?;
        run::resolve(&s.dir, html).filter(|p| p.is_file())
    }

    pub(crate) fn notices(&mut self, ui: &mut Ui) {
        let tr = self.tr();
        if let Some((tone, text)) = &self.notice {
            let mut close = false;
            w::banner(ui, *tone, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(text);
                    close = w::text_button(ui, &tr.t("dismiss")).clicked();
                });
            });
            ui.add_space(8.0);
            if close {
                self.notice = None;
            }
        }
        // Nur dort, wo das Programm für den nächsten Schritt fehlt.
        let needed = match self.file {
            Some(FilePage::Start | FilePage::New) => true,
            Some(_) => false,
            None => self.current().is_some_and(|s| {
                !s.alive && s.file.is_some() && s.run.as_ref().is_none_or(|r| !r.complete())
            }),
        };
        if self.program.is_none() && needed {
            w::banner(ui, Tone::Warn, |ui| {
                ui.label(tr.t("program-missing"));
                if w::text_button(ui, &tr.t("choose-program")).clicked() {
                    self.work.pick(Pick::Program, &tr.t("choose-program"), None);
                }
            });
            ui.add_space(8.0);
        }
    }

    fn keys_window(&mut self, ctx: &Context) {
        if !self.keys {
            return;
        }
        let tr = self.tr();
        let r = egui::Modal::new(egui::Id::unique("tasten")).show(ctx, |ui| {
            ui.set_width(380.0);
            w::title(ui, &tr.t("keys"), "");
            ui.add_space(4.0);
            for c in actions::ALL.into_iter().chain([Cmd::Find]) {
                if let Some(k) = c.shortcut() {
                    w::row(ui, &tr.t(c.label()), |ui| {
                        ui.label(actions::keys_text(ctx, &k));
                    });
                }
            }
            use egui::gui_zoom::kb_shortcuts::{ZOOM_IN, ZOOM_OUT, ZOOM_RESET};
            let keys = [ZOOM_IN, ZOOM_OUT, ZOOM_RESET].map(|k| actions::keys_text(ctx, &k));
            w::row(ui, &tr.t("text-size"), |ui| {
                ui.label(keys.join("   "));
            });
            ui.add_space(8.0);
            w::small(ui, &tr.t("scroll-hint"));
            w::small(ui, &tr.t("map-hint"));
            w::primary(ui, true, &tr.t("window-close")).clicked()
        });
        if r.inner || r.should_close() || ctx.input(|i| i.key_pressed(Key::Escape)) {
            self.keys = false;
        }
    }

    fn drops(&mut self, ui: &mut Ui) {
        let (hover, dropped) = ui.input(|i| {
            let d: Vec<PathBuf> = i
                .raw
                .dropped_files
                .iter()
                .map(|f| f.path().to_path_buf())
                .collect();
            (!i.raw.hovered_files.is_empty(), d)
        });
        if hover {
            let p = palette(ui);
            let r = ui.max_rect().shrink(10.0);
            let q = ui.ctx().layer_painter(egui::LayerId::new(
                egui::Order::Foreground,
                egui::Id::unique("drop"),
            ));
            q.rect(
                r,
                CornerRadius::same(pj_design::RADIUS_CARD),
                color(p.paper).gamma_multiply(0.92),
                Stroke::new(2.0, color(p.accent_text)),
                egui::StrokeKind::Inside,
            );
            q.text(
                r.center(),
                egui::Align2::CENTER_CENTER,
                self.tr().t("drop-now"),
                bold(18.0),
                color(p.text),
            );
        }
        self.take_files(dropped);
    }
}

/// Exit 0, 3 und 4 erklärt `run.json`; sonst zählt, was das Programm zuletzt gesagt hat.
fn last_words(tr: Tr, dir: &Path, code: Option<i32>) -> Option<String> {
    if matches!(code, Some(0 | 3 | 4)) {
        return None;
    }
    let text = std::fs::read(dir.join(launch::OUTPUT)).unwrap_or_default();
    let text = String::from_utf8_lossy(&text);
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    if lines.is_empty() {
        let code = code.map_or("?".to_string(), |c| c.to_string());
        return Some(tr.f("ended-silent", &[("code", &code)]));
    }
    Some(lines[lines.len().saturating_sub(12)..].join("\n"))
}

/// Zustand einer Probe als Zeichen; fertig mit Fehlern ist ein Ausrufezeichen, kein Haken.
pub(crate) fn paint_sample(ui: &Ui, at: egui::Pos2, s: &Sample) {
    let state = shown_state(s);
    match &s.run {
        Some(r) if state == State::Done && !r.complete() => w::paint_attention(ui, at),
        _ => w::paint_state(ui, at, state),
    }
}

fn shown_state(s: &Sample) -> State {
    match &s.run {
        _ if s.problem.is_some() || s.interrupted() => State::Failed,
        _ if s.alive => State::Running,
        None => State::Waiting,
        Some(r) => r.state,
    }
}

pub(crate) fn status_text(tr: Tr, s: &Sample) -> String {
    let steps = |r: &genome_engine::run::Run| {
        let (done, all) = r.counts();
        tr.f(
            "status-running",
            &[("done", &done.to_string()), ("all", &all.to_string())],
        )
    };
    match &s.run {
        _ if s.problem.is_some() => tr.t("status-unreadable"),
        Some(r) if s.alive => steps(r),
        _ if s.alive => tr.t("status-starting"),
        _ if s.interrupted() => tr.t("status-interrupted"),
        None => tr.t("status-new"),
        Some(r) => match r.state {
            State::Done if !r.complete() => tr.t("status-partial"),
            State::Done if r.skipped() > 0 => tr.n("status-skipped", r.skipped()),
            State::Done => tr.t("status-done"),
            State::Failed => tr.t("status-failed"),
            State::Cancelled => tr.t("status-cancelled"),
            _ => tr.t("status-new"),
        },
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.receive(&ctx);
        self.keep_scale(&ctx);
        self.drops(ui);
        self.shortcuts(&ctx);
        command::show(self, &ctx);
        self.keys_window(&ctx);
        // Ohne offene Probe gibt es keine Arbeitsfläche.
        if self.current().is_none() && self.file.is_none() {
            self.file = Some(FilePage::Start);
        }
        window::title_bar(self, ui);
        if let Some(page) = self.file {
            file::show(self, ui, page);
            return;
        }
        ribbon::show(self, ui);
        window::status_bar(self, ui);
        // In einem schmalen Fenster braucht der Inhalt den Platz.
        self.panel_fits = ui.available_width() > 3.0 * panel::WIDTH;
        if self.panel_fits && !self.library.settings.panel_closed {
            panel::show(self, ui);
        }
        // Eine Handlung im Menüband kann eben zu „Datei“ gewechselt haben.
        if self.file.is_some() {
            ctx.request_repaint();
        }
        let p = palette(ui);
        egui::CentralPanel::default()
            .frame(Frame::new().fill(color(p.paper)).inner_margin(Margin {
                left: 14,
                right: 12,
                top: 4,
                bottom: 4,
            }))
            .show(ui, |ui| {
                self.notices(ui);
                sample::show(self, ui);
            });
    }
}

/// Texte zu Eingabeproblemen liegen bei den übrigen Texten der App.
pub(crate) fn problem_text(tr: Tr, p: input::Problem) -> String {
    tr.t(p.key())
}
