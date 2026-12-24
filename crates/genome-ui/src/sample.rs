//! Ansicht einer Probe: Kopf, Analyse, Befunde, Protokoll.

use crate::app::{App, status_text};
use crate::compare::{self, CompareState};
use crate::format::{Tr, short_path};
use crate::icons::Icon;
use crate::map::{self, MapState};
use crate::report;
use crate::theme::{color, mono, palette};
use crate::variants::{self, VariantsState};
use crate::widgets::{self as w, Tone};
use eframe::egui::{self, Align, Layout, RichText, ScrollArea, Ui};
use genome_engine::journal::{self, Journal, Level};
use genome_engine::launch;
use genome_engine::library::Sample;
use genome_engine::report::Part;
use genome_engine::run::{self, Run, State, Step, StepError};
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::time::{Duration, Instant, SystemTime};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Tab {
    Findings,
    Variants,
    Map,
    Compare,
    Analysis,
    Log,
}

impl Tab {
    pub const ALL: [Tab; 6] = [
        Tab::Findings,
        Tab::Variants,
        Tab::Map,
        Tab::Compare,
        Tab::Analysis,
        Tab::Log,
    ];

    pub fn icon(self) -> Icon {
        match self {
            Tab::Findings => Icon::Findings,
            Tab::Variants => Icon::Variants,
            Tab::Map => Icon::Map,
            Tab::Compare => Icon::Compare,
            Tab::Analysis => Icon::Steps,
            Tab::Log => Icon::Log,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Tab::Findings => "tab-findings",
            Tab::Variants => "tab-variants",
            Tab::Map => "tab-map",
            Tab::Compare => "tab-compare",
            Tab::Analysis => "tab-analysis",
            Tab::Log => "tab-log",
        }
    }
}

/// Berichtsbaustein eines Schritts, gelesen oder mit Grund nicht lesbar.
pub(crate) struct Loaded {
    pub step: String,
    path: PathBuf,
    changed: Option<SystemTime>,
    pub part: Result<Part, String>,
}

pub(crate) struct Opened {
    pub dir: PathBuf,
    /// `None`: noch nicht gewählt, die App nimmt die passende Ansicht.
    pub tab: Option<Tab>,
    /// Gezeigtes Werkzeug; `None`: alle Kernaussagen.
    pub tool: Option<String>,
    /// Gewählter Befund: Schritt und Nummer im Bericht.
    pub picked: Option<(String, usize)>,
    pub parts: Vec<Loaded>,
    pub map: MapState,
    pub variants: VariantsState,
    pub compare: CompareState,
    journal: Journal,
    polled: Option<Instant>,
    journal_error: Option<String>,
    query: String,
    level: Level,
    /// Letzte Zeilen des Programms, wenn es ohne `run.json` endete.
    output: Option<String>,
}

impl Opened {
    pub fn new(dir: &Path) -> Opened {
        Opened {
            dir: dir.to_path_buf(),
            tab: None,
            tool: None,
            picked: None,
            parts: Vec::new(),
            map: MapState::default(),
            variants: VariantsState::default(),
            compare: CompareState::default(),
            journal: Journal::new(dir.join(journal::FILE)),
            polled: None,
            journal_error: None,
            query: String::new(),
            level: Level::Info,
            output: None,
        }
    }

    /// Zeigt ein Werkzeug oder alle. Ein Befund eines anderen Werkzeugs ist dann nicht mehr gemeint.
    pub fn show_tool(&mut self, tool: Option<String>) {
        self.tab = Some(Tab::Findings);
        if tool.is_some() && self.picked.as_ref().map(|p| &p.0) != tool.as_ref() {
            self.picked = None;
        }
        self.tool = tool;
    }

    /// Gewählte Ansicht, sonst die passende: Befunde, wenn es welche gibt.
    pub fn view(&self, s: &Sample) -> Tab {
        self.tab.unwrap_or(if self.parts.is_empty() || s.alive {
            Tab::Analysis
        } else {
            Tab::Findings
        })
    }

    /// Liest neue oder geänderte Berichtsbausteine und frühere Ergebnisse.
    pub fn sync(&mut self, s: &Sample, samples: &[Rc<Sample>]) {
        self.read(s);
        self.compare.sync(s, samples);
    }

    pub fn read(&mut self, s: &Sample) {
        let Some(run) = &s.run else {
            self.parts.clear();
            return;
        };
        let mut next = Vec::new();
        for step in &run.steps {
            let file = step.files.report.as_deref();
            let Some(path) = file.and_then(|f| run::resolve(&s.dir, f)) else {
                continue;
            };
            if step.state != State::Done || step.id == "report" {
                continue;
            }
            let changed = std::fs::metadata(&path).and_then(|m| m.modified()).ok();
            let known = self
                .parts
                .iter()
                .position(|l| l.path == path && l.changed == changed);
            next.push(match known {
                Some(i) => self.parts.swap_remove(i),
                None => Loaded {
                    step: step.id.clone(),
                    part: Part::load(&path).map_err(|e| e.to_string()),
                    path,
                    changed,
                },
            });
        }
        self.parts = next;
    }

    pub fn started(&mut self, dir: &Path) {
        if self.dir == dir {
            self.output = None;
            self.tab = Some(Tab::Analysis);
        }
    }

    /// Exit 0, 3 und 4 erklärt `run.json`; sonst zählt, was das Programm zuletzt gesagt hat.
    pub fn ended(&mut self, code: Option<i32>) {
        if !matches!(code, Some(0 | 3 | 4)) {
            let text = std::fs::read(self.dir.join(launch::OUTPUT)).unwrap_or_default();
            let text = String::from_utf8_lossy(&text);
            let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
            self.output = Some(lines[lines.len().saturating_sub(12)..].join("\n"));
        }
    }

    fn poll(&mut self) {
        let due = self
            .polled
            .is_none_or(|t| t.elapsed() > Duration::from_millis(500));
        if due {
            self.polled = Some(Instant::now());
            self.journal_error = self.journal.poll().err().map(|e| e.to_string());
        }
    }
}

pub(crate) fn step_name(tr: Tr, s: &Step) -> String {
    match &s.name {
        Some(n) if !n.get(tr.0).is_empty() => n.get(tr.0).into(),
        _ => s.id.clone(),
    }
}

/// Anteil am ganzen Lauf. Die Gewichte sind grobe Erfahrungswerte für 30x: Ausrichten und
/// Variantensuche dauern Stunden, die übrigen Schritte Minuten. Sie bestimmen nur, wie
/// gleichmäßig der Balken läuft.
pub(crate) fn overall(run: &Run) -> f32 {
    let weight = |s: &Step| match s.id.as_str() {
        "fq2bam" => 60.0,
        "call" => 25.0,
        "sv" | "cnv" | "anno" => 6.0,
        _ => 2.0,
    };
    let all: f32 = run.steps.iter().map(weight).sum();
    let done: f32 = run
        .steps
        .iter()
        .map(|s| {
            let f = match s.state {
                State::Running => s
                    .progress
                    .as_ref()
                    .and_then(|p| p.fraction())
                    .unwrap_or(0.0),
                other => f32::from(u8::from(other.finished())),
            };
            f * weight(s)
        })
        .sum();
    if all > 0.0 { done / all } else { 0.0 }
}

pub(crate) fn show(app: &mut App, ui: &mut Ui) {
    let tr = app.tr();
    let Some(s) = app.current() else {
        w::muted(ui, &tr.t("sample-gone"));
        return;
    };
    if let Some(p) = &s.problem {
        w::banner(ui, Tone::Error, |ui| {
            ui.label(tr.t("sample-unreadable"));
            w::code(ui, p);
        });
        ui.add_space(8.0);
    }
    match app.view() {
        Some(Tab::Findings) => report::show(app, ui, tr, &s),
        Some(Tab::Variants) => variants::show(app, ui, tr, &s),
        Some(Tab::Map) => map::show(app, ui, tr, &s),
        Some(Tab::Compare) => compare::show(app, ui, tr, &s),
        Some(Tab::Analysis) => analysis(app, ui, tr, &s),
        Some(Tab::Log) => log(app, ui, tr, &s),
        None => {}
    }
}

fn error_text(ui: &mut Ui, tr: Tr, e: &StepError) {
    ui.label(e.message.get(tr.0));
    for (key, t) in [("error-cause", &e.cause), ("error-action", &e.action)] {
        let t = t.get(tr.0);
        if !t.is_empty() {
            w::row(ui, &tr.t(key), |ui| ui.label(t));
        }
    }
    if !e.code.is_empty() {
        w::row(ui, &tr.t("error-code"), |ui| w::code(ui, &e.code));
    }
}

fn analysis(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(o) = &mut app.opened else { return };
    let mut page = None;
    w::title(ui, &tr.t("tab-analysis"), &status_text(tr, s));
    ScrollArea::vertical()
        .auto_shrink([false, false])
        .id_salt("analyse")
        .show(ui, |ui| {
            w::page_keys(ui);
            ui.set_max_width(ui.available_width().min(1000.0));
            if let Some(out) = &o.output {
                w::banner(ui, Tone::Error, |ui| {
                    ui.label(tr.t("ended-early"));
                    w::code(ui, out);
                });
                ui.add_space(8.0);
            }
            if s.interrupted() {
                w::banner(ui, Tone::Warn, |ui| ui.label(tr.t("interrupted-text")));
                ui.add_space(8.0);
            }
            let Some(run) = &s.run else {
                if s.alive {
                    ui.horizontal(|ui| {
                        ui.spinner();
                        w::muted(ui, &tr.t("status-starting"));
                    });
                } else {
                    w::muted(ui, &tr.t("not-started"));
                }
                return;
            };
            if let Some(e) = &run.error {
                w::banner(ui, Tone::Error, |ui| error_text(ui, tr, e));
                ui.add_space(8.0);
            }
            if s.alive {
                now_running(ui, tr, run);
            }
            w::card(ui, |ui| {
                for (i, step) in run.steps.iter().enumerate() {
                    if i > 0 {
                        let y = ui.cursor().top() - ui.spacing().item_spacing.y / 2.0;
                        let line = egui::Stroke::new(1.0, color(palette(ui).line));
                        ui.painter().hline(ui.max_rect().x_range(), y, line);
                    }
                    let has_report = o.parts.iter().any(|p| p.step == step.id);
                    if step_row(ui, tr, s, step, has_report) {
                        if has_report {
                            o.show_tool(Some(step.id.clone()));
                        } else {
                            page = page_of(s, step);
                        }
                    }
                }
            });
        });
    if let Some(page) = page {
        app.open_external(page);
    }
}

fn now_running(ui: &mut Ui, tr: Tr, run: &Run) {
    let f = overall(run);
    let active = run.steps.iter().find(|s| s.state == State::Running);
    w::card(ui, |ui| {
        w::progress(ui, f, &tr.t("progress"));
        ui.horizontal_wrapped(|ui| {
            ui.label(format!("{:.0} %", (f * 100.0).floor()));
            if let Some(s) = active {
                ui.label(step_name(tr, s));
                if let Some(p) = &s.progress
                    && !p.stage.is_empty()
                {
                    w::muted(ui, &p.stage);
                }
            }
        });
        let started = run.started.as_deref().and_then(run::seconds);
        let mut parts = Vec::new();
        if let Some(t) = started {
            let now = SystemTime::now()
                .duration_since(SystemTime::UNIX_EPOCH)
                .map_or(0, |d| d.as_secs() as i64);
            parts.push(tr.f("elapsed", &[("time", &tr.duration((now - t) as f64))]));
        }
        // Nur, was der Schritt selbst meldet; für den ganzen Lauf gibt es keine Schätzung.
        if let Some(eta) = active.and_then(|s| s.progress.as_ref()?.eta_s) {
            parts.push(tr.f("step-left", &[("time", &tr.duration(eta))]));
        }
        parts.push(tr.t("can-close"));
        w::small(ui, &parts.join(" "));
    });
    ui.add_space(6.0);
}

/// Ergebnisseite eines fertigen Schritts; der Gesamtbericht hat seinen eigenen Knopf.
fn page_of(s: &Sample, step: &Step) -> Option<PathBuf> {
    let html =
        (step.state == State::Done && step.id != "report").then_some(step.files.html.as_ref()?)?;
    run::resolve(&s.dir, html).filter(|p| p.is_file())
}

/// Eine Zeile je Schritt; `true`, wenn der Bericht geöffnet werden soll.
fn step_row(ui: &mut Ui, tr: Tr, s: &Sample, step: &Step, has_report: bool) -> bool {
    let p = palette(ui);
    let mut open = false;
    // Abgestürzt: ein „laufender“ Schritt läuft nicht mehr.
    let state = if step.state == State::Running && !s.alive {
        State::Cancelled
    } else {
        step.state
    };
    ui.horizontal(|ui| {
        ui.set_min_height(28.0);
        w::state_icon(ui, state);
        ui.label(step_name(tr, step));
        ui.label(
            RichText::new(tr.t(state_key(state)))
                .color(color(p.muted))
                .small(),
        );
        if state == State::Running
            && let Some(f) = step.progress.as_ref().and_then(|p| p.fraction())
        {
            ui.label(format!("{:.0} %", (f * 100.0).floor()));
        }
        let time = |t: &Option<String>| t.as_deref().and_then(run::seconds);
        if let (Some(a), Some(b)) = (time(&step.started), time(&step.finished)) {
            ui.label(
                RichText::new(tr.duration((b - a) as f64))
                    .font(mono(12.5))
                    .color(color(p.muted)),
            );
        }
        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            let mut tool = step.tool.clone();
            if let Some(v) = &step.version {
                tool = format!("{tool} {v}");
            }
            ui.label(RichText::new(tool).font(mono(12.0)).color(color(p.muted)));
            // Ohne Berichtsbaustein (Ausrichten) führt der Weg zur Webseite des Schritts.
            if has_report || page_of(s, step).is_some() {
                let text = tr.t(if has_report {
                    "view-result"
                } else {
                    "open-page"
                });
                let r = w::text_button(ui, &text);
                let name = format!("{}: {text}", step_name(tr, step));
                open = r.accessible_name(name).clicked();
            }
        });
    });
    if let Some(e) = &step.error {
        ui.indent(("fehler", &step.id), |ui| {
            w::banner(ui, Tone::Error, |ui| error_text(ui, tr, e));
        });
    } else if let Some(r) = &step.reason
        && !r.get(tr.0).is_empty()
    {
        ui.indent(("grund", &step.id), |ui| w::small(ui, r.get(tr.0)));
    }
    open
}

fn state_key(s: State) -> &'static str {
    match s {
        State::Waiting => "state-waiting",
        State::Running => "state-running",
        State::Done => "state-done",
        State::Failed => "state-failed",
        State::Skipped => "state-skipped",
        State::Cancelled => "state-cancelled",
        State::Unknown => "state-unknown",
    }
}

/// Eingabe, Referenz und Ordner. `max` 0: für die schmale Seitenleiste nur die Dateinamen, der
/// ganze Pfad steht im Hinweis.
pub(crate) fn input_rows(ui: &mut Ui, tr: Tr, s: &Sample, max: usize) {
    let mut line = |key: &str, all: &[&Path]| {
        if max > 0 {
            w::row(ui, &tr.t(key), |ui| {
                for p in all {
                    w::code(ui, &short_path(p, max));
                }
            });
            return;
        }
        ui.spacing_mut().item_spacing.y = 2.0;
        w::small(ui, &tr.t(key));
        for p in all {
            let name = p.file_name().unwrap_or(p.as_os_str()).to_string_lossy();
            let text = RichText::new(name).font(mono(12.0));
            ui.add(egui::Label::new(text).truncate())
                .on_hover_text(p.display().to_string());
        }
        ui.add_space(4.0);
    };
    if let Some(f) = &s.file {
        line("input", &f.input.files());
        if let Some(r) = &f.reference {
            line("reference", &[r]);
        }
    }
    line("folder", &[&s.dir]);
}

fn log(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(o) = &mut app.opened else { return };
    o.poll();
    if s.alive {
        ui.ctx().request_repaint_after(Duration::from_millis(600));
    }
    w::title(ui, &tr.t("tab-log"), "");
    ui.horizontal(|ui| {
        let hint = tr.t("log-search");
        ui.add(
            egui::TextEdit::singleline(&mut o.query)
                .hint_text(hint.clone())
                .margin(egui::Margin::symmetric(8, 5))
                .desired_width(300.0),
        )
        .accessible_name(hint);
        for (l, key) in [
            (Level::Debug, "log-all"),
            (Level::Info, "log-info"),
            (Level::Warn, "log-warn"),
            (Level::Error, "log-error"),
        ] {
            ui.radio_value(&mut o.level, l, tr.t(key));
        }
    });
    if let Some(e) = &o.journal_error {
        w::banner(ui, Tone::Error, |ui| ui.label(e));
    }
    if o.journal.entries.is_empty() {
        w::muted(ui, &tr.t("log-empty"));
        return;
    }
    let q = o.query.trim().to_lowercase();
    let hits: Vec<_> = o
        .journal
        .entries
        .iter()
        .filter(|e| e.level >= o.level)
        .filter(|e| {
            q.is_empty()
                || [&e.code, &e.msg, &e.tool]
                    .iter()
                    .any(|t| t.to_lowercase().contains(&q))
                || e.fields_text().to_lowercase().contains(&q)
        })
        .collect();
    let mut info = vec![tr.n("log-count", hits.len())];
    if o.journal.dropped > 0 {
        info.push(tr.n("log-dropped", o.journal.dropped));
    }
    if o.journal.broken > 0 {
        info.push(tr.n("log-broken", o.journal.broken));
    }
    w::small(ui, &info.join(" "));
    let p = palette(ui);
    let height = 20.0;
    ui.spacing_mut().item_spacing.y = 2.0;
    w::sheet(ui, |ui| {
        ScrollArea::both()
            .auto_shrink([false, false])
            .stick_to_bottom(true)
            .id_salt("protokoll")
            .show_rows(ui, height, hits.len(), |ui, range| {
                w::page_keys(ui);
                for e in &hits[range] {
                    let (word, tone) = match e.level {
                        Level::Error => ("ERROR", p.error),
                        Level::Warn => ("WARN ", p.warn),
                        _ => ("     ", p.muted),
                    };
                    ui.horizontal(|ui| {
                        ui.set_height(height);
                        ui.spacing_mut().item_spacing.x = 10.0;
                        let mut cell = |t: String, c| {
                            ui.add(
                                egui::Label::new(RichText::new(t).font(mono(12.0)).color(color(c)))
                                    .extend(),
                            );
                        };
                        cell(e.time.get(11..19).unwrap_or(&e.time).into(), p.muted);
                        cell(word.into(), tone);
                        cell(e.code.clone(), p.accent_text);
                        cell(e.msg.clone(), p.text);
                        cell(e.fields_text(), p.muted);
                    });
                }
            });
    });
}
