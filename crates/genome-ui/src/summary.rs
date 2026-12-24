//! Ansicht „Bericht“: der letzte Schritt. Zuerst, was vor dem Weitergeben zu prüfen ist, dann der
//! Gesamtbericht und die Seiten der einzelnen Werkzeuge.

use crate::actions::{Cmd, overall_report};
use crate::app::App;
use crate::file::{section, tile};
use crate::format::{Tr, short_path};
use crate::icons::Icon;
use crate::report::{certainty_name, without};
use crate::sample::{Tab, step_name};
use crate::widgets::{self as w, Tone};
use eframe::egui::{ScrollArea, Ui};
use genome_engine::library::Sample;
use genome_engine::report::{Certainty, Checksum};
use genome_engine::run::{self, State};
use std::path::PathBuf;

/// Was am ehesten eine Prüfung braucht, steht oben.
const LEVELS: [Certainty; 4] = [
    Certainty::None,
    Certainty::Partial,
    Certainty::Unstated,
    Certainty::Certain,
];

enum Click {
    Run(Cmd),
    /// Befunde nur dieser Sicherheit zeigen.
    Only(Certainty),
    Tool(String),
    Page(PathBuf),
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    w::title(ui, &tr.t("tab-report"), "");
    let mut click = None;
    ScrollArea::vertical()
        .auto_shrink([false, false])
        .id_salt("bericht")
        .show(ui, |ui| {
            w::page_keys(ui);
            ui.set_max_width(ui.available_width().min(780.0));
            check(app, ui, tr, s, &mut click);
            open(ui, tr, s, &mut click);
        });
    match click {
        Some(Click::Run(c)) => app.run(ui.ctx(), c),
        Some(Click::Only(c)) => {
            app.hidden = LEVELS.into_iter().filter(|x| *x != c).collect();
            app.run(ui.ctx(), Cmd::AllFindings);
        }
        Some(Click::Tool(t)) => {
            if let Some(o) = &mut app.opened {
                o.show_tool(Some(t));
            }
        }
        Some(Click::Page(p)) => app.open_external(p),
        None => {}
    }
}

/// Was fehlt, beschädigt oder unsicher ist.
fn check(app: &App, ui: &mut Ui, tr: Tr, s: &Sample, click: &mut Option<Click>) {
    let Some(o) = app.opened.as_ref().filter(|_| s.run.is_some()) else {
        return;
    };
    section(ui, &tr.t("report-check"));
    if s.alive {
        w::banner(ui, Tone::Info, |ui| ui.label(tr.t("findings-more")));
        ui.add_space(8.0);
    }
    if without(ui, tr, s) {
        *click = Some(Click::Run(Cmd::View(Tab::Analysis)));
    }
    let run = s.run.as_ref();
    for l in &o.parts {
        let (tone, key) = match &l.part {
            Err(_) => (Tone::Error, "report-unreadable"),
            Ok(p) if p.checksum == Checksum::Wrong => (Tone::Error, "checksum-wrong"),
            Ok(p) if p.quality_ok == Some(false) => (Tone::Warn, "quality-low"),
            Ok(_) => continue,
        };
        let step = run.and_then(|r| r.step(&l.step));
        let name = step.map_or_else(|| l.step.clone(), |x| step_name(tr, x));
        w::banner(ui, tone, |ui| {
            ui.label(format!("{name}: {}", tr.t(key)));
            let show = w::text_button(ui, &tr.t("view-result"));
            let label = format!("{name}: {}", tr.t("view-result"));
            if show.accessible_name(label).clicked() {
                *click = Some(Click::Tool(l.step.clone()));
            }
        });
        ui.add_space(8.0);
    }
    let parts = o.parts.iter().filter_map(|l| l.part.as_ref().ok());
    let all: Vec<Certainty> = parts
        .flat_map(|p| &p.findings)
        .map(|f| f.certainty)
        .collect();
    if all.is_empty() {
        return;
    }
    w::card(ui, |ui| {
        for c in LEVELS {
            let n = all.iter().filter(|x| **x == c).count();
            if n == 0 {
                continue;
            }
            ui.horizontal(|ui| {
                ui.set_min_height(24.0);
                let name = certainty_name(tr, c);
                w::certainty(ui, c, &name);
                ui.label(format!("{name}: {}", tr.n("count-findings", n)));
                let show = tr.t("report-show");
                let r = w::text_button(ui, &show);
                if r.accessible_name(format!("{name}: {show}")).clicked() {
                    *click = Some(Click::Only(c));
                }
            });
        }
    });
}

fn open(ui: &mut Ui, tr: Tr, s: &Sample, click: &mut Option<Click>) {
    section(ui, &tr.t("report-overall"));
    if overall_report(s).is_some() {
        let text = tr.t("open-report-hint");
        if tile(ui, Icon::Report, &tr.t("open-report"), &text).clicked() {
            *click = Some(Click::Run(Cmd::Report));
        }
    } else {
        w::muted(ui, &tr.t("gate-no-report"));
    }
    let steps = s.run.iter().flat_map(|r| &r.steps);
    let pages: Vec<_> = steps
        .filter(|x| x.state == State::Done && x.id != "report")
        .filter_map(|x| {
            let p = run::resolve(&s.dir, x.files.html.as_ref()?)?;
            p.is_file().then_some((x, p))
        })
        .collect();
    if !pages.is_empty() {
        section(ui, &tr.t("file-single"));
    }
    for (x, path) in pages {
        let v = x.version.as_deref().unwrap_or("");
        let text = format!("{} {v}", x.tool);
        if tile(ui, Icon::WebPage, &step_name(tr, x), text.trim()).clicked() {
            *click = Some(Click::Page(path));
        }
    }
    section(ui, &tr.t("folder"));
    let text = short_path(&s.dir, 90);
    if tile(ui, Icon::Folder, &tr.t("show-folder"), &text).clicked() {
        *click = Some(Click::Run(Cmd::Folder));
    }
    ui.add_space(8.0);
    w::small(ui, &tr.t("ruo"));
}
