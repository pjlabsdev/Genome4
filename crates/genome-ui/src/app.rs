//! Zustand der App, Seitenleiste und Wechsel zwischen den Ansichten.

use crate::command::{self, Command};
use crate::format::Tr;
use crate::new_sample::{self, Draft};
use crate::sample::{self, Opened};
use crate::theme::{self, color, medium, palette};
use crate::widgets::{self as w, Tone};
use crate::work::{Msg, Pick, Work};
use crate::{settings, work};
use eframe::egui::{
    self, Align, Context, CornerRadius, Frame, Layout, Margin, RichText, ScrollArea, Sense, Stroke,
    Ui, vec2,
};
use genome_engine::input;
use genome_engine::launch::{self, Launch};
use genome_engine::library::{Library, Sample};
use genome_engine::run::State;
use genome_engine::text::Lang;
use genome_engine::tools::Tool;
use std::path::{Path, PathBuf};
use std::rc::Rc;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Page {
    Welcome,
    New,
    Sample,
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
    loaded: bool,
    pub(crate) page: Page,
    pub(crate) draft: Draft,
    pub(crate) opened: Option<Opened>,
    pub(crate) program: Option<PathBuf>,
    pub(crate) tools: Tools,
    pub(crate) work: Work,
    pub(crate) command: Option<Command>,
    notice: Option<(Tone, String)>,
}

impl App {
    pub fn new(ctx: &Context, library: Library, system_lang: Lang) -> App {
        theme::install(ctx);
        theme::choose(ctx, library.settings.theme);
        let mut app = App {
            work: Work::new(ctx, library.home.clone(), library.settings.clone()),
            library,
            system_lang,
            samples: Vec::new(),
            loaded: false,
            page: Page::Welcome,
            draft: Draft::default(),
            opened: None,
            program: None,
            tools: Tools::Asking,
            command: None,
            notice: None,
        };
        app.find_tools();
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
            }
            None => self.tools = Tools::Unknown(String::new()),
        }
    }

    /// Einstellungen sichern und überall anwenden.
    pub(crate) fn settings_changed(&mut self, ctx: &Context) {
        theme::choose(ctx, self.library.settings.theme);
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
        self.page = Page::Sample;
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
            o.sync(&s);
        }
    }

    pub(crate) fn start(&mut self, s: &Sample) {
        let tr = self.tr();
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
        if let Err(e) = work::open_with_system(target) {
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
        self.page = Page::New;
        self.draft.set_files(paths, &self.library.samples_dir());
    }

    fn receive(&mut self, ctx: &Context) {
        while let Ok(m) = self.work.rx.try_recv() {
            self.handle(ctx, m);
        }
    }

    pub(crate) fn handle(&mut self, ctx: &Context, m: Msg) {
        match m {
            Msg::Samples(list) => {
                let first = !std::mem::replace(&mut self.loaded, true);
                self.samples = list.into_iter().map(Rc::new).collect();
                self.sync_reports();
                // Nach dem Öffnen gleich zeigen, was gerade läuft, sonst die erste Probe.
                if first
                    && self.page == Page::Welcome
                    && let Some(s) = self.samples.first()
                {
                    let dir = s.dir.clone();
                    self.select(&dir);
                }
            }
            Msg::Tools(Ok(t)) => self.tools = Tools::Known(t),
            Msg::Tools(Err(e)) => self.tools = Tools::Unknown(e),
            Msg::Ended(dir, code) => {
                self.work.refresh(&self.library.settings);
                if let Some(o) = self.opened.as_mut().filter(|o| o.dir == dir) {
                    o.ended(code);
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
                    Pick::Reference if self.page == Page::New => {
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

    fn sidebar(&mut self, ui: &mut Ui) {
        let tr = self.tr();
        let p = palette(ui);
        ui.add_space(4.0);
        ui.label(RichText::new("Genome 4").font(medium(19.0)));
        ui.add_space(8.0);
        let new = egui::Button::new(tr.t("new-sample")).min_size(vec2(ui.available_width(), 36.0));
        // Auf der Seite „Neue Probe“ und bei leerer Liste steht die wichtigste Handlung rechts.
        if ui.add(new).clicked() {
            if self.page != Page::New && self.draft.is_done() {
                self.draft = Draft::default();
            }
            self.page = Page::New;
        }
        ui.add_space(6.0);
        w::small(ui, &tr.t("samples"));
        let bottom = 156.0;
        let mut open = None;
        ScrollArea::vertical()
            .max_height((ui.available_height() - bottom).max(80.0))
            .auto_shrink([false, false])
            .show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 2.0;
                for s in &self.samples {
                    let on = self.page == Page::Sample
                        && self.opened.as_ref().is_some_and(|o| o.dir == s.dir);
                    if sample_row(ui, tr, s, on) {
                        open = Some(s.dir.clone());
                    }
                }
                if self.loaded && self.samples.is_empty() {
                    w::small(ui, &tr.t("no-samples"));
                }
            });
        if let Some(d) = open {
            self.select(&d);
        }
        ui.with_layout(Layout::bottom_up(Align::Min), |ui| {
            ui.add_space(4.0);
            w::small(ui, &tr.t("local-only"));
            if ui
                .add(egui::Button::new(tr.t("settings")).frame(false))
                .clicked()
            {
                self.page = Page::Settings;
            }
            if ui
                .add(egui::Button::new(tr.t("open-folder")).frame(false))
                .clicked()
            {
                self.work
                    .pick(Pick::SampleFolder, &tr.t("open-folder"), None);
            }
            let find = egui::Button::new(tr.t("cmd-open"))
                .shortcut_text(command::shortcut_text())
                .min_size(vec2(ui.available_width(), 0.0))
                .frame(false);
            if ui.add(find).clicked() {
                self.command = Some(Command::default());
            }
            let y = ui.cursor().bottom() - 2.0;
            ui.painter()
                .hline(ui.max_rect().x_range(), y, Stroke::new(1.0, color(p.line)));
        });
    }

    fn welcome(&mut self, ui: &mut Ui) {
        let tr = self.tr();
        ui.add_space(40.0);
        w::title(ui, &tr.t("welcome-title"));
        w::muted(ui, &tr.t("welcome-text"));
        ui.add_space(10.0);
        if new_sample::drop_zone(ui, tr) {
            self.pick_input();
        }
    }

    fn notices(&mut self, ui: &mut Ui) {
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
        let needed = match self.page {
            Page::Welcome | Page::New => true,
            Page::Settings => false,
            Page::Sample => self.current().is_some_and(|s| {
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
                medium(18.0),
                color(p.text),
            );
        }
        self.take_files(dropped);
    }
}

fn sample_row(ui: &mut Ui, tr: Tr, s: &Sample, on: bool) -> bool {
    let p = palette(ui);
    let state = shown_state(s);
    let (rect, r) = ui.allocate_exact_size(vec2(ui.available_width(), 46.0), Sense::click());
    let status = status_text(tr, s);
    r.widget_info(|| {
        egui::WidgetInfo::selected(
            egui::accesskit::Role::Button,
            true,
            on,
            format!("{}, {status}", s.name),
        )
    });
    if on || r.hovered() || r.has_focus() {
        let fill = if on { p.surface } else { p.paper };
        ui.painter().rect(
            rect,
            CornerRadius::same(pj_design::RADIUS_CONTROL),
            color(fill),
            Stroke::new(
                1.0,
                color(if r.has_focus() { p.accent_text } else { p.line }),
            ),
            egui::StrokeKind::Inside,
        );
    }
    let center = rect.left_center() + vec2(17.0, 0.0);
    match &s.run {
        Some(r) if state == State::Done && !r.complete() => w::paint_attention(ui, center),
        _ => w::paint_state(ui, center, state),
    }
    let q = ui.painter_at(rect.shrink2(vec2(6.0, 0.0)));
    q.text(
        rect.left_top() + vec2(34.0, 7.0),
        egui::Align2::LEFT_TOP,
        &s.name,
        theme::mono(14.0),
        color(p.text),
    );
    q.text(
        rect.left_top() + vec2(34.0, 26.0),
        egui::Align2::LEFT_TOP,
        status,
        theme::sans(12.0),
        color(p.muted),
    );
    r.on_hover_cursor(egui::CursorIcon::PointingHand).clicked()
}

pub(crate) fn shown_state(s: &Sample) -> State {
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
        self.drops(ui);
        command::show(self, &ctx);
        let p = palette(ui);
        egui::Panel::left("proben")
            .exact_size(244.0)
            .resizable(false)
            .frame(
                Frame::new()
                    .fill(color(p.soft))
                    .inner_margin(Margin::symmetric(14, 14)),
            )
            .show(ui, |ui| self.sidebar(ui));
        egui::CentralPanel::default()
            .frame(
                Frame::new()
                    .fill(color(p.paper))
                    .inner_margin(Margin::symmetric(30, 22)),
            )
            .show(ui, |ui| {
                self.notices(ui);
                match self.page {
                    Page::Welcome => self.welcome(ui),
                    Page::New => new_sample::show(self, ui),
                    Page::Settings => settings::show(self, ui),
                    Page::Sample => sample::show(self, ui),
                }
            });
    }
}

/// Texte zu Eingabeproblemen liegen bei den übrigen Texten der App.
pub(crate) fn problem_text(tr: Tr, p: input::Problem) -> String {
    tr.t(p.key())
}
