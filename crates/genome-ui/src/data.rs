//! Seite „Referenzdaten“: was da ist, was fehlt, und ein Knopf, der es holt.

use crate::app::{App, FilePage};
use crate::format::{Tr, short_path};
use crate::theme::{bold, color, palette};
use crate::widgets::{self as w, Tone};
use crate::work::Pick;
use eframe::egui::{Align, Layout, RichText, Sense, Ui, vec2};
use genome_engine::data::{self, Job, Part, PartState, Status};
use genome_engine::run::State;
use std::sync::mpsc::Sender;

#[derive(Default)]
pub(crate) struct Data {
    status: Option<Result<Status, String>>,
    job: Option<Job>,
    /// Es wird gerade geladen.
    busy: bool,
    /// Hält das Laden an; hat es eine frühere Sitzung gestartet, geht das nicht.
    stop: Option<Sender<()>>,
    can_stop: bool,
    stopped: bool,
}

enum Ask {
    Load(Vec<String>),
    Stop,
}

/// Name und Zweck eines Teils. Unbekannte Teile zeigt die App mit ihrer Kennung.
fn texts(id: &str) -> Option<(&'static str, &'static str)> {
    Some(match id {
        "ref" => ("data-ref", "data-ref-text"),
        "index" => ("data-index", "data-index-text"),
        "hla" => ("data-hla", "data-hla-text"),
        "kir" => ("data-kir", "data-kir-text"),
        "anno" => ("data-anno", "data-anno-text"),
        "loci" => ("data-loci", "data-loci-text"),
        _ => return None,
    })
}

fn name(tr: Tr, id: &str) -> String {
    texts(id).map_or_else(|| id.to_string(), |t| tr.t(t.0))
}

fn reason(code: &str) -> Option<&'static str> {
    Some(match code {
        "DATEN.NETZ" => "data-error-net",
        "DATEN.KEIN_PLATZ" => "data-error-space",
        "DATEN.PRUEFSUMME" => "data-error-checksum",
        "DATEN.PROGRAMM_FEHLT" => "data-error-program",
        "DATEN.REFERENZ_FEHLT" => "data-error-reference",
        "DATEN.PROZESSOR" => "data-error-processor",
        _ => return None,
    })
}

/// Fehlt das Programm, das den Teil baut, hilft Laden nicht.
fn loadable(p: &Part) -> bool {
    p.state != PartState::Ready && p.note.is_none()
}

impl Data {
    pub(crate) fn is_loading(&self) -> bool {
        self.busy
    }
}

impl App {
    pub(crate) fn data_status(&mut self, r: Result<Status, String>) {
        if let Ok(s) = &r
            && !self.data.busy
            && data::is_busy(&s.data_dir)
        {
            self.data.stop = Some(self.work.follow_data(s.data_dir.clone(), None));
            self.data.busy = true;
            self.data.can_stop = false;
        }
        self.data.status = Some(r);
    }

    pub(crate) fn data_job(&mut self, job: Job, active: bool) {
        let last = self.data.job.replace(job);
        let part = |j: &Option<Job>| j.as_ref().and_then(|j| j.part.clone());
        self.data.busy = active;
        // Ein Teil ist fertig, der nächste beginnt: Zustand neu lesen.
        if active
            && part(&last) != part(&self.data.job)
            && let Some(p) = self.program.clone()
        {
            let dir = self.library.settings.data_dir.clone();
            self.work.query_data(p, dir);
        }
        if !active {
            self.data.stop = None;
            // Was jetzt da ist, entscheidet auch, welche Analysen bereit sind.
            self.find_tools();
        }
    }

    fn load_data(&mut self, parts: Vec<String>) {
        let (Some(program), Some(Ok(s))) = (&self.program, &self.data.status) else {
            return;
        };
        match data::start(program, &s.data_dir, &parts) {
            Ok(child) => {
                let stop = self.work.follow_data(s.data_dir.clone(), Some(child));
                self.data.stop = Some(stop);
                self.data.can_stop = true;
                self.data.stopped = false;
                self.data.busy = true;
                self.data.job = None;
            }
            Err(e) => {
                let t = self.tr().f("start-failed", &[("error", &e.to_string())]);
                self.error(t);
            }
        }
    }
}

pub(crate) fn show(app: &mut App, ui: &mut Ui) {
    let tr = app.tr();
    w::muted(ui, &tr.t("data-text"));
    // Wer beim Anlegen einer Probe hierher geschickt wurde, findet zurück.
    if app.draft.is_open() && w::secondary(ui, &tr.t("data-back")).clicked() {
        app.show_file(FilePage::New);
    }
    ui.add_space(8.0);
    if app.program.is_none() {
        w::banner(ui, Tone::Warn, |ui| ui.label(tr.t("program-missing")));
        return;
    }
    let mut ask = None;
    match &app.data.status {
        None => {
            ui.horizontal(|ui| {
                ui.spinner();
                w::muted(ui, &tr.t("data-asking"));
            });
        }
        Some(Err(e)) => {
            w::banner(ui, Tone::Error, |ui| {
                ui.label(tr.t("data-unknown"));
                w::small(ui, e);
            });
        }
        Some(Ok(s)) => {
            overall(app, ui, tr, s, &mut ask);
            ui.add_space(14.0);
            for p in &s.parts {
                part(app, ui, tr, p, &mut ask);
            }
            ui.add_space(8.0);
            w::row(ui, &tr.t("folder"), |ui| {
                w::code(ui, &short_path(&s.data_dir, 80));
                if !app.data.busy && w::text_button(ui, &tr.t("choose")).clicked() {
                    app.work.pick(Pick::DataDir, &tr.t("data-folder"), None);
                }
            });
            if let Some(b) = s.free_bytes {
                w::row(ui, &tr.t("data-free"), |ui| ui.label(tr.bytes(b)));
            }
        }
    }
    match ask {
        Some(Ask::Load(parts)) => app.load_data(parts),
        // Der Faden meldet das Ende; bis dahin steht „Hält an“ da.
        Some(Ask::Stop) => {
            app.data.stopped = app.data.stop.as_ref().is_some_and(|s| s.send(()).is_ok());
        }
        None => {}
    }
}

fn overall(app: &App, ui: &mut Ui, tr: Tr, s: &Status, ask: &mut Option<Ask>) {
    let d = &app.data;
    if d.busy {
        let job = d.job.clone().unwrap_or_default();
        let part = job.part.as_deref().map(|p| name(tr, p));
        let what = match part {
            _ if d.stopped => tr.t("stopping"),
            Some(p) => tr.f("data-loading-part", &[("part", &p)]),
            None => tr.t("data-loading"),
        };
        ui.horizontal(|ui| {
            ui.label(RichText::new(what).font(bold(14.0)));
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                ui.label(format!("{:.0} %", job.fraction * 100.0));
            });
        });
        w::progress(ui, job.fraction, &tr.t("data-loading"));
        ui.add_space(4.0);
        w::small(ui, &tr.t("data-background"));
        if d.can_stop && !d.stopped && w::secondary(ui, &tr.t("data-stop")).clicked() {
            *ask = Some(Ask::Stop);
        }
        return;
    }
    for f in d.job.iter().flat_map(|j| &j.failures) {
        w::banner(ui, Tone::Error, |ui| {
            let part = match f.part.as_str() {
                "" => tr.t("data-folder"),
                id => name(tr, id),
            };
            ui.label(RichText::new(tr.f("data-failed", &[("part", &part)])).font(bold(14.0)));
            match reason(&f.code) {
                Some(key) => w::small(ui, &tr.t(key)),
                None => w::small(ui, &f.message),
            }
        });
        ui.add_space(6.0);
    }
    if s.ready {
        w::banner(ui, Tone::Info, |ui| ui.label(tr.t("data-ready")));
        return;
    }
    let open: Vec<&Part> = s.parts.iter().filter(|p| loadable(p)).collect();
    if open.is_empty() {
        return;
    }
    let bytes: u64 = open
        .iter()
        .map(|p| p.bytes_needed.unwrap_or(0).saturating_sub(p.bytes_present))
        .sum();
    ui.horizontal(|ui| {
        if w::primary(ui, true, &tr.t("data-load-all")).clicked() {
            *ask = Some(Ask::Load(open.iter().map(|p| p.id.clone()).collect()));
        }
        w::muted(ui, &tr.f("data-size", &[("size", &tr.bytes(bytes))]));
    });
}

fn part(app: &App, ui: &mut Ui, tr: Tr, p: &Part, ask: &mut Option<Ask>) {
    let active = app.data.busy
        && app.data.job.as_ref().and_then(|j| j.part.as_deref()) == Some(p.id.as_str());
    let (state, text) = match p.state {
        _ if active => (State::Running, tr.t("data-state-loading")),
        PartState::Ready => (State::Done, tr.t("data-state-ready")),
        PartState::Partial => (State::Waiting, tr.t("data-state-partial")),
        PartState::Outdated => (State::Waiting, tr.t("data-state-outdated")),
        PartState::Missing | PartState::Unknown => (State::Waiting, tr.t("data-state-missing")),
    };
    ui.horizontal_top(|ui| {
        let (r, _) = ui.allocate_exact_size(vec2(18.0, 24.0), Sense::hover());
        w::paint_state(ui, r.center(), state);
        ui.vertical(|ui| {
            ui.horizontal(|ui| {
                ui.label(RichText::new(name(tr, &p.id)).font(bold(14.0)));
                ui.colored_label(color(palette(ui).muted), text);
                if let Some(b) = p.bytes_needed {
                    ui.colored_label(color(palette(ui).muted), tr.bytes(b));
                }
                if loadable(p) && !app.data.busy {
                    let r = w::text_button(ui, &tr.t("data-load"));
                    let full = format!("{}: {}", name(tr, &p.id), tr.t("data-load"));
                    if r.accessible_name(full).clicked() {
                        *ask = Some(Ask::Load(vec![p.id.clone()]));
                    }
                }
            });
            if let Some((_, text)) = texts(&p.id) {
                w::small(ui, &tr.t(text));
            }
            if p.note.is_some() {
                let tool = format!("{}-wgs", p.id);
                w::small(ui, &tr.f("tool-no-program", &[("name", &tool)]));
            } else if !p.version.is_empty() {
                // Übrige Lizenzangaben des Programms sind deutscher Text; sie stehen im Handbuch.
                let license = Some(&p.license).filter(|l| l.starts_with("CC "));
                let all: Vec<&str> = [Some(&p.version), license]
                    .into_iter()
                    .flatten()
                    .map(String::as_str)
                    .collect();
                w::small(ui, &all.join(" · "));
            }
        });
    });
    ui.add_space(6.0);
}
