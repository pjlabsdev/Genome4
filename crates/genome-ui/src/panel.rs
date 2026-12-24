//! Seitenleiste „Eigenschaften“ wie in Mindfrei: fester Kopf, eine Karte für das, was gerade
//! gemeint ist, darunter aufklappbare Abschnitte.

use crate::actions::Cmd;
use crate::app::{App, status_text};
use crate::format::{Tr, moment};
use crate::icons::{self, Icon};
use crate::map;
use crate::report::certainty_name;
use crate::sample::{Opened, Tab, input_rows, step_name};
use crate::theme::{bold, color, palette, sans};
use crate::variants;
use crate::widgets as w;
use eframe::egui::{
    self, Align, Align2, CornerRadius, Frame, Layout, Margin, RichText, ScrollArea, Sense, Stroke,
    StrokeKind, Ui, accesskit::Role, vec2,
};
use genome_engine::evidence::{self, Evidence, Measured};
use genome_engine::genes::{Genome, Region, thousands};
use genome_engine::library::Sample;
use genome_engine::report::{Certainty, Finding, Part};
use genome_engine::run::State;
use genome_engine::variants::{Doubt, Support, Variant};
use std::sync::Arc;

pub(crate) const WIDTH: f32 = 274.0;

enum Click {
    Run(Cmd),
    Map(Region),
    Tool(String),
    Open(String),
}

pub(crate) fn show(app: &mut App, root: &mut Ui) {
    let Some(s) = app.current() else { return };
    let tr = app.tr();
    let p = palette(root);
    let view = app.view();
    let mut click = None;
    let outer = Frame::new().fill(color(p.paper)).inner_margin(Margin {
        left: 0,
        right: 8,
        top: 0,
        bottom: 4,
    });
    egui::Panel::right("eigenschaften")
        .exact_size(WIDTH)
        .resizable(false)
        .show_separator_line(false)
        .frame(outer)
        .show(root, |ui| {
            let round = CornerRadius::same(pj_design::RADIUS_CARD);
            let line = Stroke::new(1.0, color(p.line));
            ui.painter().rect(
                ui.max_rect(),
                round,
                color(p.surface),
                line,
                StrokeKind::Inside,
            );
            Frame::new()
                .inner_margin(Margin {
                    left: 14,
                    right: 6,
                    top: 10,
                    bottom: 8,
                })
                .show(ui, |ui| {
                    ui.set_min_size(ui.available_size());
                    if head(ui, tr) {
                        click = Some(Click::Run(Cmd::Panel));
                    }
                    let Some(o) = &app.opened else { return };
                    ScrollArea::vertical()
                        .id_salt("eigenschaften")
                        .auto_shrink([false, false])
                        .content_margin(Margin {
                            right: 10,
                            ..Default::default()
                        })
                        .show(ui, |ui| match view {
                            Some(Tab::Findings) => {
                                finding(ui, tr, &s, o, &mut click);
                                sample(ui, tr, &s);
                            }
                            Some(Tab::Variants) => {
                                variant(ui, tr, o.variants.picked(), &mut click);
                                sample(ui, tr, &s);
                            }
                            Some(Tab::Compare) => {
                                if o.compare.shows_variants() {
                                    variant(ui, tr, o.compare.picked(&o.variants), &mut click);
                                }
                                sample(ui, tr, &s);
                            }
                            Some(Tab::Map) => {
                                let seen = o.map.region();
                                let near = |v: &&Variant| {
                                    let x = v.region();
                                    seen.is_some_and(|r| {
                                        r.contig == x.contig && r.start <= x.end && r.end >= x.start
                                    })
                                };
                                let picked = o.variants.picked().filter(near);
                                if picked.is_some() {
                                    variant(ui, tr, picked, &mut click);
                                }
                                place(ui, tr, o, &mut click);
                                sample(ui, tr, &s);
                            }
                            _ => {
                                sample(ui, tr, &s);
                                analysis(ui, tr, &s);
                            }
                        });
                });
        });
    match click {
        Some(Click::Run(c)) => app.run(root.ctx(), c),
        Some(Click::Map(r)) => {
            if let Some(o) = &mut app.opened {
                map::jump(o, r);
            }
        }
        Some(Click::Tool(t)) => {
            if let Some(o) = &mut app.opened {
                o.show_tool(Some(t));
            }
        }
        Some(Click::Open(url)) => app.open_external(url),
        None => {}
    }
}

fn head(ui: &mut Ui, tr: Tr) -> bool {
    let layout = Layout::right_to_left(Align::Center);
    ui.allocate_ui_with_layout(vec2(ui.available_width(), 28.0), layout, |ui| {
        let (r, resp) = ui.allocate_exact_size(vec2(26.0, 24.0), Sense::click());
        let name = tr.t("properties-close");
        resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, true, &name));
        w::button_ground(ui, r, &resp, false);
        let ink = color(palette(ui).muted);
        icons::paint(ui.painter(), r.center(), 18.0, Icon::Close, ink, true);
        let closed = resp.on_hover_text(name).clicked();
        ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
            ui.label(RichText::new(tr.t("properties")).font(bold(16.0)));
        });
        closed
    })
    .inner
}

/// Getöntes Feld: worum es gerade geht.
fn card(ui: &mut Ui, title: &str, text: &str) {
    let p = palette(ui);
    Frame::new()
        .fill(color(p.paper))
        .corner_radius(pj_design::RADIUS_CONTROL)
        .inner_margin(Margin {
            left: 10,
            right: 8,
            top: 7,
            bottom: 7,
        })
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.spacing_mut().item_spacing.y = 2.0;
            ui.add(egui::Label::new(RichText::new(title).font(bold(13.0))).wrap());
            if !text.is_empty() {
                w::small(ui, text);
            }
        });
    ui.add_space(4.0);
}

/// Abschnitt mit anklickbarer Überschrift über die ganze Breite.
fn section(ui: &mut Ui, title: &str, add: impl FnOnce(&mut Ui)) {
    let p = palette(ui);
    let id = egui::Id::unique(("abschnitt", title));
    let mut open = ui.data(|d| d.get_temp::<bool>(id)).unwrap_or(true);
    let (r, resp) = ui.allocate_exact_size(vec2(ui.available_width(), 34.0), Sense::click());
    if resp.clicked() {
        open = !open;
        ui.data_mut(|d| d.insert_temp(id, open));
    }
    resp.widget_info(|| egui::WidgetInfo::selected(Role::DisclosureTriangle, true, open, title));
    ui.painter()
        .hline(r.x_range(), r.top(), Stroke::new(1.0, color(p.line)));
    w::button_ground(ui, r.shrink2(vec2(0.0, 4.0)), &resp, false);
    let icon = if open { Icon::Down } else { Icon::Right };
    let q = ui.painter();
    icons::paint(
        q,
        r.left_center() + vec2(8.0, 0.0),
        14.0,
        icon,
        color(p.muted),
        true,
    );
    let at = r.left_center() + vec2(20.0, 0.0);
    q.text(at, Align2::LEFT_CENTER, title, bold(13.0), color(p.text));
    if open {
        add(ui);
        ui.add_space(8.0);
    }
}

/// Beschriftung über dem Wert; in der schmalen Leiste ist daneben kein Platz.
fn value(ui: &mut Ui, label: &str, text: &str) {
    ui.spacing_mut().item_spacing.y = 2.0;
    w::small(ui, label);
    ui.add(egui::Label::new(text).wrap());
    ui.add_space(4.0);
}

fn sample(ui: &mut Ui, tr: Tr, s: &Sample) {
    section(ui, &tr.t("group-sample"), |ui| {
        value(ui, &tr.t("sample-name"), &s.name);
        value(ui, &tr.t("state"), &status_text(tr, s));
        if let Some(a) = s.run.as_ref().and_then(|r| r.assembly.as_ref()) {
            value(ui, &tr.t("assembly"), a);
        }
        input_rows(ui, tr, s, 0);
    });
}

fn analysis(ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(r) = &s.run else { return };
    section(ui, &tr.t("group-analysis"), |ui| {
        let (done, all) = r.counts();
        let args = [("done", &*done.to_string()), ("all", &*all.to_string())];
        value(ui, &tr.t("progress"), &tr.f("status-running", &args));
        if r.finished.is_some() {
            value(ui, &tr.t("duration"), &tr.duration(r.worked() as f64));
        }
        let failed: Vec<_> = r
            .steps
            .iter()
            .filter(|x| x.state == State::Failed)
            .map(|x| step_name(tr, x))
            .collect();
        if !failed.is_empty() {
            value(ui, &tr.t("status-failed"), &failed.join(", "));
        }
    });
}

/// Nichts gewählt: sagt, was hier stehen kann.
fn nothing(ui: &mut Ui, tr: Tr, text: &str) {
    let p = palette(ui);
    ui.add_space(24.0);
    ui.vertical_centered(|ui| {
        let (r, _) = ui.allocate_exact_size(vec2(40.0, 40.0), Sense::hover());
        icons::paint(
            ui.painter(),
            r.center(),
            36.0,
            Icon::Select,
            color(p.muted),
            false,
        );
        ui.label(RichText::new(tr.t("nothing-picked")).font(bold(14.0)));
        w::small(ui, &tr.t(text));
    });
    ui.add_space(24.0);
}

fn variant(ui: &mut Ui, tr: Tr, picked: Option<&Variant>, click: &mut Option<Click>) {
    let Some(v) = picked else {
        nothing(ui, tr, "variant-none-picked");
        return;
    };
    let g = Genome::grch38();
    let place = g.label(v.region());
    let title = if v.gene.is_empty() { &place } else { &v.gene };
    let what = variants::change(v);
    card(ui, title, &format!("{place}  {what}"));
    if w::secondary(ui, &tr.f("on-map", &[("gene", &place)])).clicked() {
        *click = Some(Click::Map(v.region()));
    }
    if w::secondary(ui, &tr.t("copy-place")).clicked() {
        ui.ctx().copy_text(place);
    }
    ui.add_space(6.0);
    section(ui, &tr.t("variant-effect"), |ui| {
        value(
            ui,
            &tr.t("variant-consequence"),
            &variants::consequence(tr, &v.consequence),
        );
        for (key, text) in [
            ("variant-protein", &v.protein),
            ("variant-coding", &v.coding),
        ] {
            if !text.is_empty() {
                value(ui, &tr.t(key), text);
            }
        }
        if !v.transcript.is_empty() {
            let mane = if v.mane { " (MANE Select)" } else { "" };
            let text = format!("{}{mane}", v.transcript);
            value(ui, &tr.t("variant-transcript"), &text);
        }
        if let Some((c, t)) = &v.elsewhere {
            let c = variants::consequence(tr, c);
            let args = [("effect", &*c), ("transcript", t)];
            w::small(ui, &tr.f("variant-elsewhere", &args));
        }
    });
    section(ui, &tr.t("group-sample"), |ui| {
        let text = format!("{} ({})", variants::zygosity(tr, v), v.genotype);
        value(ui, &tr.t("variant-genotype"), &text);
        if let (Some(a), Some(d)) = (v.alt_depth, v.depth) {
            let args = [("alt", &*a.to_string()), ("all", &*d.to_string())];
            value(ui, &tr.t("variant-reads"), &tr.f("variant-reads-of", &args));
        }
        if let Some(q) = v.quality {
            let label = tr.t("variant-quality");
            value(ui, &label, &tr.number(f64::from(q), 0));
        }
        if let Some(c) = &v.caller {
            let percent = |p: f32| format!("{} %", tr.number(f64::from(p) * 100.0, 2));
            for (key, p) in [("variant-real", c.variant), ("variant-right", c.genotype)] {
                if let Some(p) = p {
                    value(ui, &tr.t(key), &percent(p));
                }
            }
        }
        let (level, note) = match v.support() {
            Support::Good => (Certainty::Certain, String::new()),
            Support::Weak if v.caller.as_ref().is_some_and(|c| c.unsure) => {
                let why = v.caller.as_ref().and_then(|c| c.doubt.as_ref());
                let why = why.map(|d| match d {
                    Doubt::Share => tr.t("doubt-share"),
                    Doubt::Few => tr.t("doubt-few"),
                    Doubt::Length => tr.t("doubt-length"),
                    Doubt::Near => tr.t("doubt-near"),
                    Doubt::Overlap => tr.t("doubt-overlap"),
                    Doubt::Copies => tr.t("doubt-copies"),
                    Doubt::Quality => tr.t("doubt-quality"),
                    Doubt::Depth => tr.t("doubt-depth"),
                    Doubt::Misfit => tr.t("doubt-misfit"),
                    Doubt::Other(name) => tr.f("doubt-other", &[("name", name)]),
                });
                let marked = tr.t("variant-unsure");
                let note = why.map_or(marked.clone(), |w| format!("{w} {marked}"));
                (Certainty::None, note)
            }
            Support::Weak => (Certainty::None, variants::rule(tr)),
            Support::Unstated => (Certainty::Unstated, String::new()),
        };
        w::small(ui, &tr.t("variant-support"));
        ui.horizontal(|ui| {
            w::certainty(ui, level, &certainty_name(tr, level));
            ui.label(tr.t(match level {
                Certainty::Certain => "variant-supported",
                Certainty::None => "uncertain",
                _ => "unstated",
            }));
        });
        if !note.is_empty() {
            w::small(ui, &note);
        }
    });
    section(ui, &tr.t("variant-known"), |ui| {
        value(ui, "gnomAD", &variants::frequency(tr, v.frequency));
        if !v.rsid.is_empty() {
            value(ui, "dbSNP", &v.rsid);
        }
        let Some(c) = &v.clinvar else {
            value(ui, "ClinVar", &tr.t("variant-no-clinvar"));
            return;
        };
        // Wortlaut von ClinVar, nicht übersetzt.
        value(ui, "ClinVar", &c.text);
        for (key, text) in [
            ("variant-review", &c.review),
            ("variant-disease", &c.disease),
            ("variant-clinvar-id", &c.id),
        ] {
            if !text.is_empty() {
                value(ui, &tr.t(key), text);
            }
        }
        w::small(ui, &tr.t("variant-clinvar-note"));
    });
}

fn finding(ui: &mut Ui, tr: Tr, s: &Sample, o: &Opened, click: &mut Option<Click>) {
    let picked = o.picked.as_ref().and_then(|(step, i)| {
        let l = o.parts.iter().find(|l| l.step == *step)?;
        let part = l.part.as_ref().ok()?;
        Some((l, part, part.findings.get(*i)?))
    });
    let Some((l, part, f)) = picked else {
        nothing(ui, tr, "nothing-picked-text");
        return;
    };
    let step = s.run.as_ref().and_then(|r| r.step(&l.step));
    let name = step.map_or_else(|| l.step.clone(), |x| step_name(tr, x));
    card(ui, &name, &format!("{} {}", part.tool, part.version));
    let finished = step.and_then(|x| x.finished.as_deref());
    let evidence = evidence_of(ui, part, f, finished);
    section(ui, &tr.t("cmd-finding"), |ui| {
        ui.add(egui::Label::new(part.text(&f.text, tr.0)).wrap());
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            w::certainty(ui, f.certainty, &certainty_name(tr, f.certainty));
            ui.label(certainty_name(tr, f.certainty));
        });
        if let Some(t) = &f.certainty_text {
            w::small(ui, &part.text(t, tr.0));
        }
        for a in &f.alternatives {
            w::small(ui, &part.text(a, tr.0));
        }
        ui.add_space(4.0);
        let gene = map::gene_of(&part.tool, f);
        // Nennt das Werkzeug die Stelle, führt der Weg gleich zu ihren Reads.
        let site = evidence.as_ref().as_ref().and_then(|e| e.pos_grch38);
        if let (Some(g), Some(pos)) = (gene, site) {
            let place = format!(
                "{}:{}",
                Genome::grch38().contigs[g.contig].name,
                thousands(u64::from(pos))
            );
            if w::secondary(ui, &tr.f("evidence-reads", &[("place", &place)])).clicked() {
                *click = Some(Click::Map(Region {
                    contig: g.contig,
                    start: pos.saturating_sub(NEAR).max(1),
                    end: pos + NEAR,
                }));
            }
        }
        if let Some(g) = gene
            && w::secondary(ui, &tr.f("on-map", &[("gene", &g.name)])).clicked()
        {
            *click = Some(Click::Map(g.region()));
        }
        if o.tool.is_none() && w::secondary(ui, &tr.t("full-result")).clicked() {
            *click = Some(Click::Tool(l.step.clone()));
        }
    });
    measured(ui, tr, part, f, evidence.as_ref().as_ref());
    origin(ui, tr, part, finished, click);
}

/// Bases links und rechts einer Stelle, bei denen einzelne Reads und Basen lesbar sind.
const NEAR: u32 = 40;

/// Messwerte zum Befund. Gelesen wird einmal je Ergebnis, nicht bei jedem Bild.
fn evidence_of(ui: &Ui, part: &Part, f: &Finding, finished: Option<&str>) -> Arc<Option<Evidence>> {
    let id = egui::Id::unique(("messwerte", &part.path, &f.source, finished));
    if let Some(known) = ui.data(|d| d.get_temp(id)) {
        return known;
    }
    let source = f.source.as_ref();
    let read = source.and_then(|(file, path)| evidence::load(part.path.parent()?, file, path));
    let read = Arc::new(read);
    ui.data_mut(|d| d.insert_temp(id, read.clone()));
    read
}

/// Warum die Aussage so lautet: die Zahlen des Werkzeugs, unverändert.
fn measured(ui: &mut Ui, tr: Tr, part: &Part, f: &Finding, evidence: Option<&Evidence>) {
    let Some((file, path)) = &f.source else {
        return;
    };
    // Höchstens drei Nachkommastellen, ohne Nullen am Ende.
    let digits = |n: f64| {
        let exact = |d: &usize| {
            let f = 10f64.powi(*d as i32);
            ((n * f).round() / f - n).abs() < 5e-4
        };
        (0..3).find(exact).unwrap_or(3)
    };
    section(ui, &tr.t("evidence-values"), |ui| {
        ui.spacing_mut().item_spacing.y = 2.0;
        ui.spacing_mut().interact_size.y = 18.0;
        for (name, v) in evidence.iter().flat_map(|e| &e.values) {
            let text = match v {
                Measured::Text(t) => t.clone(),
                Measured::Number(n) => tr.number(*n, digits(*n)),
                Measured::Flag(true) => tr.t("evidence-yes"),
                Measured::Flag(false) => tr.t("evidence-no"),
                Measured::Entries(n) => tr.n("evidence-entries", *n),
            };
            let name = if name.is_empty() { path } else { name };
            pair(ui, name, &text);
        }
        ui.add_space(2.0);
        let args = [("tool", &*part.tool), ("file", file), ("path", path)];
        w::small(ui, &tr.f("evidence-source", &args));
    });
}

/// Womit die Aussage entstand und wie gut das Werkzeug geprüft ist.
fn origin(ui: &mut Ui, tr: Tr, part: &Part, finished: Option<&str>, click: &mut Option<Click>) {
    section(ui, &tr.t("evidence-origin"), |ui| {
        let build = Some(&part.commit).filter(|c| !matches!(c.as_str(), "" | "unknown"));
        let build = build.map_or(String::new(), |c| format!(" ({c})"));
        let program = format!("{} {}{build}", part.tool, part.version);
        value(ui, &tr.t("evidence-program"), &program);
        if let Some(t) = finished {
            value(ui, &tr.t("evidence-finished"), &moment(tr, t));
        }
        for (name, version) in &part.data {
            let version = if version == "unknown" { "" } else { version };
            value(ui, name, version);
        }
    });
    section(ui, &tr.t("validation"), |ui| {
        for m in &part.validation {
            ui.add(egui::Label::new(part.text(m, tr.0)).wrap());
            ui.add_space(4.0);
        }
        if part.validation.is_empty() {
            w::muted(ui, &tr.t("evidence-no-validation"));
        }
        if let Some(p) = &part.paper
            && w::text_button(ui, &tr.t("evidence-paper")).clicked()
        {
            *click = Some(Click::Open(p.clone()));
        }
    });
}

/// Kurzer Name links, Wert rechts daneben.
fn pair(ui: &mut Ui, name: &str, text: &str) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 6.0;
        w::small(ui, name);
        ui.label(text);
    });
}

fn place(ui: &mut Ui, tr: Tr, o: &Opened, click: &mut Option<Click>) {
    let g = Genome::grch38();
    let p = palette(ui);
    let Some(r) = o.map.region() else {
        card(ui, &tr.t("map-whole"), &tr.t("map-hint-all"));
        return;
    };
    let contig = &g.contigs[r.contig];
    let mid = r.start / 2 + r.end / 2;
    let band = g.band_at(r.contig, mid).map_or("", |b| b.name.as_str());
    let span = f64::from(r.end - r.start + 1);
    let title = if span < 3e6 {
        format!("{} {}{band}", contig.name, &contig.name[3..])
    } else {
        contig.name.clone()
    };
    let width = tr.width(span);
    card(ui, &title, &width);
    section(ui, &tr.t("cmd-place"), |ui| {
        value(ui, &tr.t("from"), &thousands(u64::from(r.start)));
        value(ui, &tr.t("to"), &thousands(u64::from(r.end)));
        if w::secondary(ui, &tr.t("copy-place")).clicked() {
            ui.ctx().copy_text(g.label(r));
        }
    });
    let genes: Vec<_> = g.genes_in(r).collect();
    section(ui, &tr.n("genes-here", genes.len()), |ui| {
        ui.spacing_mut().item_spacing.y = 1.0;
        for x in genes.iter().take(GENES) {
            let (r, resp) =
                ui.allocate_exact_size(vec2(ui.available_width(), 24.0), Sense::click());
            resp.widget_info(|| egui::WidgetInfo::labeled(Role::Button, true, &x.name));
            w::button_ground(ui, r, &resp, false);
            let q = ui.painter();
            let at = r.left_center() + vec2(6.0, 0.0);
            q.text(at, Align2::LEFT_CENTER, &x.name, sans(13.0), color(p.text));
            let size = tr.width(f64::from(x.end - x.start + 1));
            let at = r.right_center() - vec2(6.0, 0.0);
            q.text(at, Align2::RIGHT_CENTER, size, sans(12.0), color(p.muted));
            if resp.clicked() {
                *click = Some(Click::Map(x.region()));
            }
        }
        if genes.len() > GENES {
            w::small(ui, &tr.n("genes-more", genes.len() - GENES));
        }
    });
}

/// So viele Gene stehen in der Leiste; bei mehr hilft Hineinzoomen.
const GENES: usize = 14;
