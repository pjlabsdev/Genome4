//! Befunde: Kernaussagen aller Werkzeuge und der Bericht eines einzelnen.
//!
//! Alles stammt aus den Berichtsbausteinen. Die Ansicht rechnet nichts und lässt nichts weg: was
//! sie nicht zeichnen kann, nennt sie.

use crate::actions::Cmd;
use crate::app::App;
use crate::compare::state_name;
use crate::format::Tr;
use crate::map;
use crate::sample::{Loaded, Opened, Tab, state_key, step_name};
use crate::theme::{bold, color, mono, palette, sans};
use crate::widgets::{self as w, Tone};
use eframe::egui::{
    self, Align2, CornerRadius, Grid, Rect, RichText, ScrollArea, Sense, Stroke, Ui, pos2, vec2,
};
use genome_engine::genes::{Genome, Region};
use genome_engine::library::Sample;
use genome_engine::report::{
    Block, Certainty, ChartKind, Checksum, Content, Finding, Msg, Part, Series, stretches,
};
use genome_engine::run::{self, State};

/// Was der Nutzer angeklickt hat; ausgeführt wird es nach dem Zeichnen.
enum Click {
    Tool(Option<String>),
    /// Schritt und Nummer des Befunds.
    Pick(String, usize),
    Open(std::ffi::OsString),
    Map(Region),
    /// Was sich seit dem vorigen Lauf geändert hat.
    News,
    Analysis,
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(o) = &app.opened else { return };
    if o.parts.is_empty() {
        w::title(ui, &tr.t("tab-findings"), "");
        if without(ui, tr, s) {
            app.run(ui.ctx(), Cmd::View(Tab::Analysis));
            return;
        }
        let key = if s.alive {
            "findings-soon"
        } else {
            "findings-none"
        };
        w::muted(ui, &tr.t(key));
        return;
    }
    let mut click = None;
    let one = o
        .tool
        .as_ref()
        .and_then(|t| o.parts.iter().find(|l| l.step == *t));
    match one {
        Some(l) => {
            ui.horizontal(|ui| {
                if w::secondary(ui, &tr.t("all-findings")).clicked() {
                    click = Some(Click::Tool(None));
                }
                ui.label(RichText::new(name(tr, s, &l.step)).font(sans(18.0)));
            });
            w::sheet(ui, |ui| {
                ScrollArea::vertical()
                    .auto_shrink([false, false])
                    .id_salt(("befunde", &o.tool))
                    .show(ui, |ui| {
                        w::page_keys(ui);
                        ui.set_max_width(ui.available_width().min(960.0));
                        tool(ui, tr, s, l, &mut click);
                        ui.add_space(16.0);
                    });
            });
        }
        None => overview(app, o, ui, tr, s, &mut click),
    }
    match click {
        Some(Click::Tool(t)) => {
            if let Some(o) = &mut app.opened {
                o.show_tool(t);
            }
        }
        Some(Click::Pick(step, i)) => {
            let Some(o) = &mut app.opened else { return };
            // Ohne Platz für die Seitenleiste zeigt das ganze Ergebnis die Einzelheiten.
            if !app.panel_fits {
                o.tool = Some(step.clone());
            }
            o.picked = Some((step, i));
            if app.library.settings.panel_closed && app.panel_fits {
                app.run(ui.ctx(), Cmd::Panel);
            }
        }
        Some(Click::Open(t)) => app.open_external(t),
        Some(Click::Map(r)) => {
            if let Some(o) = &mut app.opened {
                map::jump(o, r);
            }
        }
        Some(Click::News) => {
            if let Some(o) = &mut app.opened {
                o.tab = Some(Tab::Compare);
                o.compare.show_news(&app.samples);
            }
        }
        Some(Click::Analysis) => app.run(ui.ctx(), Cmd::View(Tab::Analysis)),
        None => {}
    }
}

fn name(tr: Tr, s: &Sample, id: &str) -> String {
    let step = s.run.as_ref().and_then(|r| r.step(id));
    step.map_or_else(|| id.to_string(), |x| step_name(tr, x))
}

pub(crate) fn certainty_name(tr: Tr, c: Certainty) -> String {
    tr.t(match c {
        Certainty::Certain => "certain",
        Certainty::Partial => "partial",
        Certainty::None => "uncertain",
        Certainty::Unstated => "unstated",
    })
}

/// Warnungen, die vor jedem Befund stehen müssen.
fn warnings(ui: &mut Ui, tr: Tr, s: &Sample, part: &Part) {
    if part.sample != s.name {
        let t = tr.f(
            "other-sample",
            &[("found", &part.sample), ("expected", &s.name)],
        );
        w::banner(ui, Tone::Warn, |ui| ui.label(t));
    }
    if part.checksum == Checksum::Wrong {
        w::banner(ui, Tone::Error, |ui| ui.label(tr.t("checksum-wrong")));
    }
    if part.quality_ok == Some(false) {
        w::banner(ui, Tone::Warn, |ui| ui.label(tr.t("quality-low")));
    }
}

/// Nennt Schritte, die kein Ergebnis brachten: was hier fehlt, ist nicht untersucht und nicht etwa
/// unauffällig. `true`, wenn der Nutzer den Grund sehen will.
fn without(ui: &mut Ui, tr: Tr, s: &Sample) -> bool {
    let Some(run) = s.run.as_ref().filter(|_| !s.alive) else {
        return false;
    };
    let open = |x: &&run::Step| x.state != State::Done && x.id != "report";
    let names: Vec<String> = run
        .steps
        .iter()
        .filter(open)
        .map(|x| {
            let state = match x.state {
                State::Running => State::Cancelled,
                other => other,
            };
            format!("{} ({})", step_name(tr, x), tr.t(state_key(state)))
        })
        .collect();
    if names.is_empty() {
        return false;
    }
    let text = tr.f("findings-without", &[("names", &names.join(", "))]);
    let show = w::banner(ui, Tone::Warn, |ui| {
        ui.label(text);
        w::text_button(ui, &tr.t("findings-why")).clicked()
    });
    ui.add_space(8.0);
    show
}

/// Höchstens so viele Aussagen je Werkzeug in der Übersicht; der Rest steht im Bericht.
const SHOWN: usize = 8;
/// Schmaler wird eine Spalte nicht.
const COLUMN: f32 = 268.0;
const GAP: f32 = 12.0;

/// Alle Kernaussagen als Tafel: je Werkzeug eine farbige Gruppe aus Karten, in Spalten verteilt.
fn overview(app: &App, o: &Opened, ui: &mut Ui, tr: Tr, s: &Sample, click: &mut Option<Click>) {
    let all: Vec<_> = o
        .parts
        .iter()
        .filter_map(|l| l.part.as_ref().ok())
        .flat_map(|p| &p.findings)
        .collect();
    let hidden = all
        .iter()
        .filter(|f| app.hidden.contains(&f.certainty))
        .count();
    let mut note = tr.n("count-findings", all.len());
    if hidden > 0 {
        note += &format!(" · {}", tr.n("findings-hidden", hidden));
    }
    if s.alive {
        note += &format!(" · {}", tr.t("findings-more"));
    }
    w::title(ui, &tr.t("tab-findings"), &note);
    if without(ui, tr, s) {
        *click = Some(Click::Analysis);
    }
    if let Some((n, state)) = o.compare.news(&o.parts) {
        w::banner(ui, Tone::Info, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label(tr.n("history-news", n));
                w::small(ui, &state_name(tr, state));
                if w::text_button(ui, &tr.t("history-show")).clicked() {
                    *click = Some(Click::News);
                }
            });
        });
        ui.add_space(8.0);
    }
    ScrollArea::vertical()
        .auto_shrink([false, false])
        .id_salt("befunde")
        .show(ui, |ui| {
            w::page_keys(ui);
            let width = ui.available_width() - 4.0;
            let n = ((width + GAP) / (COLUMN + GAP)).floor() as usize;
            let n = n.clamp(1, o.parts.len().max(1));
            let each = ((width + GAP) / n as f32 - GAP).min(380.0);
            // Jede Gruppe kommt in die bisher kürzeste Spalte. Geschätzt wird nach Textlänge,
            // damit nichts springt.
            let mut heights = vec![0.0_f32; n];
            let mut columns: Vec<Vec<usize>> = vec![Vec::new(); n];
            for (i, l) in o.parts.iter().enumerate() {
                let at = (0..n)
                    .min_by(|a, b| heights[*a].total_cmp(&heights[*b]))
                    .unwrap_or(0);
                columns[at].push(i);
                heights[at] += 60.0;
                for f in l.part.iter().flat_map(|p| {
                    p.findings
                        .iter()
                        .take(SHOWN)
                        .map(move |f| p.text(&f.text, tr.0))
                }) {
                    heights[at] += 30.0 + (f.len() as f32 * 7.0 / (each - 50.0)).ceil() * 17.0;
                }
            }
            ui.horizontal_top(|ui| {
                ui.spacing_mut().item_spacing.x = GAP;
                for c in &columns {
                    let layout = egui::Layout::top_down(egui::Align::Min);
                    ui.allocate_ui_with_layout(vec2(each, 0.0), layout, |ui| {
                        ui.set_width(each);
                        for &i in c {
                            group(app, o, ui, tr, s, i, click);
                            ui.add_space(12.0);
                        }
                    });
                }
            });
            w::small(ui, &tr.t("ruo"));
            ui.add_space(8.0);
        });
}

fn group(
    app: &App,
    o: &Opened,
    ui: &mut Ui,
    tr: Tr,
    s: &Sample,
    i: usize,
    click: &mut Option<Click>,
) {
    let p = palette(ui);
    let l = &o.parts[i];
    let ink = color(p.branches[i % p.branches.len()]);
    let name = name(tr, s, &l.step);
    let count = l.part.as_ref().map_or(0, |p| p.findings.len());
    // Kopf: Farbstreifen, Name, Anzahl; ein Klick öffnet das ganze Ergebnis.
    let (r, resp) = ui.allocate_exact_size(vec2(ui.available_width(), 30.0), Sense::click());
    let label = format!("{name}: {}", tr.t("full-result"));
    resp.widget_info(|| egui::WidgetInfo::labeled(egui::accesskit::Role::Button, true, &label));
    w::button_ground(ui, r, &resp, false);
    let q = ui.painter();
    let bar = Rect::from_min_size(r.left_top() + vec2(4.0, 6.0), vec2(4.0, 18.0));
    q.rect_filled(bar, 2, ink);
    let at = r.left_center() + vec2(16.0, 0.0);
    q.text(at, Align2::LEFT_CENTER, &name, bold(14.5), color(p.text));
    let at = r.right_center() - vec2(8.0, 0.0);
    q.text(at, Align2::RIGHT_CENTER, count, sans(12.5), color(p.muted));
    if resp.on_hover_text(tr.t("full-result")).clicked() {
        *click = Some(Click::Tool(Some(l.step.clone())));
    }
    let part = match &l.part {
        Ok(p) => p,
        Err(e) => {
            ui.label(tr.t("report-unreadable"));
            w::code(ui, e);
            return;
        }
    };
    warnings(ui, tr, s, part);
    let shown = part.findings.iter().enumerate();
    let shown = shown.filter(|(_, f)| !app.hidden.contains(&f.certainty));
    for (k, f) in shown.clone().take(SHOWN) {
        let on = o
            .picked
            .as_ref()
            .is_some_and(|(s, n)| *s == l.step && *n == k);
        let r = finding_card(ui, tr, part, f, ink, on);
        if r.clicked() {
            *click = Some(Click::Pick(l.step.clone(), k));
        }
        if r.double_clicked() {
            *click = Some(Click::Tool(Some(l.step.clone())));
        }
    }
    let rest = shown.count().saturating_sub(SHOWN);
    if rest > 0 && w::text_button(ui, &tr.n("more-findings", rest)).clicked() {
        *click = Some(Click::Tool(Some(l.step.clone())));
    }
    if part.findings.is_empty() {
        w::muted(ui, &tr.t("no-findings"));
    }
}

/// Karte einer Kernaussage mit Farbstreifen und Sicherheitsring.
fn finding_card(
    ui: &mut Ui,
    tr: Tr,
    part: &Part,
    f: &Finding,
    stripe: egui::Color32,
    on: bool,
) -> egui::Response {
    let p = palette(ui);
    let text = part.text(&f.text, tr.0);
    let width = ui.available_width();
    let inner = width - 52.0;
    let q = ui.painter();
    let body = q.layout(text.clone(), sans(13.5), color(p.text), inner);
    let certainty = certainty_name(tr, f.certainty);
    // Was sicher ist, braucht keinen Zusatz; der Ring sagt es schon.
    let note = (f.certainty != Certainty::Certain)
        .then(|| q.layout(certainty.clone(), sans(12.0), color(p.muted), inner));
    let extra = note.as_ref().map_or(0.0, |n| n.size().y + 2.0);
    let size = vec2(width, (body.size().y + extra + 16.0).max(34.0));
    let (r, resp) = ui.allocate_exact_size(size, Sense::click());
    let spoken = format!("{text}, {certainty}");
    resp.widget_info(|| {
        egui::WidgetInfo::selected(egui::accesskit::Role::Button, true, on, &spoken)
    });
    if !ui.is_rect_visible(r) {
        return resp;
    }
    let hot = resp.hovered() || resp.has_focus();
    let q = ui.painter();
    let round = CornerRadius::same(6);
    let (fill, line) = match (on, hot) {
        (true, _) => (p.accent_soft, Stroke::new(1.5, color(p.accent))),
        (_, true) => (p.soft, Stroke::new(1.0, color(p.line))),
        _ => (p.surface, Stroke::new(1.0, color(p.line))),
    };
    q.rect(r, round, color(fill), line, egui::StrokeKind::Inside);
    let bar = Rect::from_min_max(r.min + vec2(5.0, 7.0), pos2(r.min.x + 8.0, r.max.y - 7.0));
    q.rect_filled(bar, 2, stripe);
    w::paint_certainty(ui, q, r.min + vec2(24.0, 17.0), 6.0, f.certainty);
    let at = r.min + vec2(40.0, 8.0);
    let below = body.size().y + 2.0;
    q.galley(at, body, color(p.text));
    if let Some(n) = note {
        q.galley(at + vec2(0.0, below), n, color(p.muted));
    }
    resp.on_hover_text(certainty)
}

fn finding(ui: &mut Ui, tr: Tr, part: &Part, f: &Finding, click: &mut Option<Click>) {
    ui.horizontal_top(|ui| {
        w::certainty(ui, f.certainty, &certainty_name(tr, f.certainty));
        ui.vertical(|ui| {
            ui.spacing_mut().item_spacing.y = 3.0;
            ui.add(egui::Label::new(part.text(&f.text, tr.0)).wrap());
            let mut note = certainty_name(tr, f.certainty);
            if let Some(t) = &f.certainty_text {
                note = format!("{note}. {}", part.text(t, tr.0));
            }
            w::small(ui, &note);
            for a in &f.alternatives {
                w::small(ui, &part.text(a, tr.0));
            }
            if let Some((file, path)) = &f.source {
                w::small(ui, &tr.f("source", &[("file", file), ("path", path)]));
            }
            if let Some(g) = map::gene_of(&part.tool, f) {
                let r = w::text_button(ui, &tr.f("on-map", &[("gene", &g.name)]));
                if r.clicked() {
                    *click = Some(Click::Map(g.region()));
                }
            }
        });
    });
    ui.add_space(2.0);
}

fn tool(ui: &mut Ui, tr: Tr, s: &Sample, l: &Loaded, click: &mut Option<Click>) {
    let part = match &l.part {
        Ok(p) => p,
        Err(e) => {
            w::banner(ui, Tone::Error, |ui| {
                ui.label(tr.t("report-unreadable"));
                w::code(ui, e);
            });
            return;
        }
    };
    ui.label(RichText::new(part.text(&part.title, tr.0)).font(bold(18.0)));
    let mut meta = vec![format!("{} {}", part.tool, part.version)];
    meta.extend(part.assembly.clone().filter(|a| a != "unknown"));
    meta.extend(part.data.iter().map(|(n, v)| {
        format!("{n} {}", v.trim_start_matches("unknown"))
            .trim()
            .to_string()
    }));
    if let Some(t) = part.runtime_s {
        meta.push(tr.duration(t));
    }
    w::small(ui, &meta.join(" · "));
    let step = s.run.as_ref().and_then(|r| r.step(&l.step));
    let html = step
        .filter(|x| x.state == State::Done)
        .and_then(|x| run::resolve(&s.dir, x.files.html.as_ref()?))
        .filter(|p| p.is_file());
    if let Some(h) = html
        && w::secondary(ui, &tr.t("open-page")).clicked()
    {
        *click = Some(Click::Open(h.into()));
    }
    warnings(ui, tr, s, part);

    w::heading(ui, &tr.t("findings"));
    for f in &part.findings {
        finding(ui, tr, part, f, click);
    }
    if part.findings.is_empty() {
        w::muted(ui, &tr.t("no-findings"));
    }
    texts(ui, tr, part, "meaning", &part.meaning);
    for (i, b) in part.results.iter().enumerate() {
        w::heading(ui, &part.text(&b.title, tr.0));
        block(ui, tr, part, b, i, click);
    }
    quality(ui, tr, part);
    texts(ui, tr, part, "method", &part.method);
    texts(ui, tr, part, "validation", &part.validation);
    if !part.limits.is_empty() {
        w::heading(ui, &tr.t("limits"));
        for (m, own) in &part.limits {
            let t = part.text(m, tr.0);
            if *own {
                w::banner(ui, Tone::Info, |ui| {
                    ui.label(tr.f("limit-sample", &[("text", &t)]))
                });
            } else {
                paragraph(ui, &t);
            }
        }
    }
    if let Some(p) = &part.paper
        && w::text_button(ui, p).clicked()
    {
        *click = Some(Click::Open(p.into()));
    }
    if !part.references.is_empty() {
        w::heading(ui, &tr.t("literature"));
        for r in &part.references {
            w::small(ui, &r.apa);
            if let Some(u) = &r.url
                && w::text_button(ui, u).clicked()
            {
                *click = Some(Click::Open(u.into()));
            }
        }
    }
    if let Some(n) = &part.notice {
        ui.add_space(8.0);
        w::small(ui, &part.text(n, tr.0));
    }
}

fn paragraph(ui: &mut Ui, text: &str) {
    ui.add(egui::Label::new(text).wrap());
}

fn texts(ui: &mut Ui, tr: Tr, part: &Part, key: &str, all: &[Msg]) {
    if all.is_empty() {
        return;
    }
    w::heading(ui, &tr.t(key));
    for m in all {
        paragraph(ui, &part.text(m, tr.0));
    }
}

fn quality(ui: &mut Ui, tr: Tr, part: &Part) {
    if part.quality.is_empty() {
        return;
    }
    w::heading(ui, &tr.t("quality"));
    let p = palette(ui);
    ScrollArea::horizontal().id_salt("guete").show(ui, |ui| {
        Grid::new("guete").spacing(vec2(24.0, 8.0)).show(ui, |ui| {
            for k in ["quality-measure", "value", "requirement", "verdict"] {
                ui.label(RichText::new(tr.t(k)).color(color(p.muted)));
            }
            ui.end_row();
            for q in &part.quality {
                ui.label(part.text(&q.label, tr.0));
                w_code(ui, &part.text(&q.value, tr.0));
                let need = q.requirement.as_ref().map(|r| part.text(r, tr.0));
                let need = need.unwrap_or_default();
                if need.chars().count() <= 40 {
                    w_code(ui, &need);
                } else {
                    // Umbrechen, damit das Ergebnis daneben im Bild bleibt.
                    ui.vertical(|ui| {
                        ui.set_max_width(330.0);
                        let need = RichText::new(need).font(mono(13.0));
                        ui.add(egui::Label::new(need).wrap());
                    });
                }
                match q.ok {
                    Some(true) => ui.colored_label(color(p.ok), tr.t("met")),
                    Some(false) => ui.colored_label(color(p.error), tr.t("not-met")),
                    None => ui.label(""),
                };
                ui.end_row();
            }
        });
    });
}

/// Einzeilig, für Tabellen.
fn w_code(ui: &mut Ui, text: &str) {
    ui.add(egui::Label::new(RichText::new(text).font(mono(13.0))).extend());
}

fn block(ui: &mut Ui, tr: Tr, part: &Part, b: &Block, i: usize, click: &mut Option<Click>) {
    match &b.content {
        Content::Table { columns, rows } => {
            if let Some(r) = table(ui, tr, part, columns, rows, i) {
                *click = Some(Click::Map(r));
            }
        }
        Content::Chart {
            kind,
            value_label,
            row_label,
            rows,
        } => {
            let row = part.text(row_label, tr.0);
            let value = part.text(value_label, tr.0);
            chart(ui, tr, part, *kind, &row, &value, rows);
        }
        Content::Value(m) => w::code(ui, &part.text(m, tr.0)),
        Content::Other(kind) => w::muted(ui, &tr.f("block-unknown", &[("kind", kind)])),
    }
}

/// So viele Zeilen stehen sofort da; längere Tabellen rollen in sich.
const TABLE_HEIGHT: f32 = 420.0;

/// Stelle, die eine Tabellenzeile nennt: eine Zelle `chr6:26092913` oder Contig, Anfang und Ende
/// in den ersten drei Zellen. Dazu die Zelle, die zum Knopf wird.
fn place(cells: &[String]) -> Option<(usize, Region)> {
    let g = Genome::grch38();
    let span = match cells {
        [c, a, b, ..] if c.starts_with("chr") => g.parse_region(&format!("{c}:{a}-{b}")),
        _ => None,
    };
    // Unter 10.000 beginnt kein Chromosom mit lesbarer Folge: das sind Anzahlen je Chromosom.
    if let Some(r) = span.filter(|r| r.start >= 10_000) {
        return Some((0, r));
    }
    let single = |c: &String| (c.starts_with("chr") && c.contains(':')).then(|| g.parse_region(c));
    let mut all = cells.iter().enumerate();
    all.find_map(|(i, c)| Some((i, single(c)??)))
}

/// Gibt die Stelle zurück, wenn eine zur Karte führende Zelle angeklickt wurde.
fn table(
    ui: &mut Ui,
    tr: Tr,
    part: &Part,
    columns: &[Msg],
    rows: &[Vec<Msg>],
    i: usize,
) -> Option<Region> {
    let p = palette(ui);
    if rows.is_empty() {
        w::muted(ui, &tr.t("table-empty"));
        return None;
    }
    let mut chosen = None;
    ScrollArea::both()
        .id_salt(("tabelle", i))
        .max_height(TABLE_HEIGHT)
        .auto_shrink([false, true])
        .show(ui, |ui| {
            Grid::new(("tabelle", i))
                .spacing(vec2(22.0, 7.0))
                .show(ui, |ui| {
                    for c in columns {
                        let t = part.text(c, tr.0);
                        ui.add(egui::Label::new(RichText::new(t).color(color(p.muted))).extend());
                    }
                    ui.end_row();
                    for r in rows {
                        let cells: Vec<String> = r.iter().map(|m| part.text(m, tr.0)).collect();
                        let place = place(&cells);
                        for (k, text) in cells.iter().enumerate() {
                            match &place {
                                Some((at, region)) if *at == k => {
                                    let link = w::text_button(ui, text);
                                    if link.on_hover_text(tr.t("table-map")).clicked() {
                                        chosen = Some(*region);
                                    }
                                }
                                _ => w_code(ui, text),
                            }
                        }
                        ui.end_row();
                    }
                });
            // Platz für den Balken, der sonst auf der letzten Zeile liegt.
            ui.add_space(12.0);
        });
    chosen
}

/// Schöne Achsenteilung: Schritt 1, 2 oder 5 mal Zehnerpotenz, höchstens fünf Teile.
fn step(max: f64) -> f64 {
    let raw = max / 5.0;
    let base = 10f64.powf(raw.log10().floor());
    [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|m| m * base)
        .find(|s| *s >= raw * 0.999)
        .unwrap_or(base * 10.0)
}

/// Ab so vielen Zahlen auf der Achse stehen Balken nebeneinander statt untereinander.
const MANY: usize = 12;

/// Verlauf oder Säulen über einer Zahlenachse; am Zeiger steht der nächste Wert.
fn plot(
    ui: &mut Ui,
    tr: Tr,
    kind: ChartKind,
    axis: &str,
    value_label: &str,
    rows: &[Series],
    max: f64,
) {
    let p = palette(ui);
    let points: Vec<(f64, Option<f64>)> = rows
        .iter()
        .filter_map(|r| Some((r.at?, r.values.first().copied())))
        .collect();
    let first = points.iter().map(|a| a.0).fold(f64::INFINITY, f64::min);
    let last = points.iter().map(|a| a.0).fold(f64::NEG_INFINITY, f64::max);
    // Eine Säule ist so breit wie der kleinste Abstand; der Rand lässt ihr Platz.
    let gap = points
        .windows(2)
        .map(|a| (a[1].0 - a[0].0).abs())
        .filter(|d| *d > 0.0)
        .fold(f64::INFINITY, f64::min);
    let gap = if gap.is_finite() { gap } else { 1.0 };
    let pad = if kind == ChartKind::Line {
        0.0
    } else {
        gap / 2.0
    };
    let (low, high) = (first - pad, (last + pad).max(first - pad + 1e-9));
    let tick = step(max);
    let top = (max / tick - 1e-9).ceil() * tick;
    let digits = |t: f64| usize::try_from((-t.log10().floor()).max(0.0) as i64).unwrap_or(0);
    let mark = |t: f64| tr.number(t, digits(tick));
    let left = ui
        .painter()
        .layout_no_wrap(mark(top), mono(12.0), color(p.muted))
        .size()
        .x;
    let size = vec2(ui.available_width().min(860.0), 240.0);
    let (rect, response) = ui.allocate_exact_size(size, Sense::hover());
    let spoken = format!("{axis}, {value_label}");
    response.widget_info(|| egui::WidgetInfo::labeled(egui::accesskit::Role::Image, true, &spoken));
    let q = ui.painter_at(rect);
    let area = Rect::from_min_max(
        pos2(rect.left() + left + 10.0, rect.top() + 24.0),
        pos2(rect.right() - 16.0, rect.bottom() - 42.0),
    );
    let x = |v: f64| area.left() + ((v - low) / (high - low)) as f32 * area.width();
    let y = |v: f64| area.bottom() - (v / top) as f32 * area.height();
    let small = |at, align, text: &str| {
        q.text(at, align, text, sans(12.5), color(p.muted));
    };
    small(rect.left_top(), Align2::LEFT_TOP, value_label);
    small(
        pos2(area.center().x, rect.bottom() - 2.0),
        Align2::CENTER_BOTTOM,
        axis,
    );
    for i in 0..=(top / tick).round() as usize {
        let t = i as f64 * tick;
        let line = if i == 0 { p.muted } else { p.line };
        q.hline(area.x_range(), y(t), Stroke::new(1.0, color(line)));
        let at = pos2(area.left() - 6.0, y(t));
        q.text(
            at,
            Align2::RIGHT_CENTER,
            mark(t),
            mono(12.0),
            color(p.muted),
        );
    }
    let across = step(high - low);
    let mut t = (low / across).ceil() * across;
    while t <= high {
        q.vline(
            x(t),
            area.bottom()..=area.bottom() + 4.0,
            Stroke::new(1.0, color(p.muted)),
        );
        // `+ 0.0`: aus -0 wird 0.
        let text = tr.number(t + 0.0, digits(across));
        let at = pos2(x(t), area.bottom() + 6.0);
        q.text(at, Align2::CENTER_TOP, text, mono(12.0), color(p.muted));
        t += across;
    }
    let ink = color(p.series[0]);
    if kind == ChartKind::Line {
        // Wo ein Wert fehlt, bricht die Linie ab.
        for run in points.split(|a| a.1.is_none()) {
            let line = run.iter().filter_map(|(a, v)| Some(pos2(x(*a), y((*v)?))));
            q.add(egui::Shape::line(line.collect(), Stroke::new(1.5, ink)));
        }
    } else {
        for (a, v) in &points {
            let v = v.unwrap_or(0.0);
            let bar = Rect::from_min_max(
                pos2(x(a - gap * 0.42), y(v)),
                pos2(x(a + gap * 0.42), area.bottom()),
            );
            q.rect_filled(bar, CornerRadius::ZERO, ink);
        }
    }
    let Some(at) = response.hover_pos().filter(|h| area.contains(*h)) else {
        return;
    };
    let near = points
        .iter()
        .min_by(|a, b| (x(a.0) - at.x).abs().total_cmp(&(x(b.0) - at.x).abs()));
    if let Some((a, Some(v))) = near {
        q.vline(x(*a), area.y_range(), Stroke::new(1.0, color(p.muted)));
        let exact = |v: f64| tr.number(v, if v.fract() == 0.0 { 0 } else { 3 });
        let text = format!("{axis}: {}\n{value_label}: {}", exact(*a), exact(*v));
        response.on_hover_text_at_pointer(text);
    }
}

/// Kopien über das Genom. Mehr als sechs stehen am oberen Rand, damit eine einzelne Stelle den
/// Rest nicht zusammendrückt.
fn genome_wide(ui: &mut Ui, tr: Tr, axis: &str, value_label: &str, rows: &[Series], max: f64) {
    const TOP: f64 = 6.0;
    let p = palette(ui);
    let all = stretches(rows);
    let Some(whole) = all.last().map(|s| s.start + s.len) else {
        w::muted(ui, &tr.t("table-empty"));
        return;
    };
    let top = max.ceil().clamp(4.0, TOP);
    let size = vec2(ui.available_width().min(860.0), 240.0);
    let (rect, response) = ui.allocate_exact_size(size, Sense::hover());
    let spoken = format!("{axis}, {value_label}");
    response.widget_info(|| egui::WidgetInfo::labeled(egui::accesskit::Role::Image, true, &spoken));
    let q = ui.painter_at(rect);
    let area = Rect::from_min_max(
        pos2(rect.left() + 22.0, rect.top() + 26.0),
        pos2(rect.right() - 8.0, rect.bottom() - 42.0),
    );
    let x = |v: f64| area.left() + (v / whole) as f32 * area.width();
    let y = |v: f64| area.bottom() - (v.clamp(0.0, top) / top) as f32 * area.height();
    let muted = color(p.muted);
    q.text(
        rect.left_top(),
        Align2::LEFT_TOP,
        value_label,
        sans(12.5),
        muted,
    );
    let below = pos2(area.center().x, rect.bottom() - 2.0);
    q.text(below, Align2::CENTER_BOTTOM, axis, sans(12.5), muted);
    for (i, s) in all.iter().enumerate() {
        if i % 2 == 1 {
            let ground = Rect::from_x_y_ranges(x(s.start)..=x(s.start + s.len), area.y_range());
            q.rect_filled(ground, CornerRadius::ZERO, color(p.soft));
        }
    }
    for t in 0..=top as usize {
        // Zwei Kopien sind der Normalfall.
        let line = if t == 2 { p.muted } else { p.line };
        q.hline(area.x_range(), y(t as f64), Stroke::new(1.0, color(line)));
        let at = pos2(area.left() - 6.0, y(t as f64));
        q.text(at, Align2::RIGHT_CENTER, t.to_string(), mono(12.0), muted);
    }
    let mut free = f32::NEG_INFINITY;
    for (i, s) in all.iter().enumerate() {
        let ink = color(p.series[i % 2]);
        for (at, v) in &s.points {
            q.circle_filled(pos2(x(s.start + at + 0.5), y(*v)), 1.8, ink);
        }
        let short = s.name.trim_start_matches("chr").to_string();
        let g = q.layout_no_wrap(short, mono(12.0), muted);
        let left = x(s.start + s.len / 2.0) - g.size().x / 2.0;
        // Kleine Chromosomen stehen eng; was nicht passt, nennt der Zeiger.
        if left > free {
            free = left + g.size().x + 3.0;
            q.galley(pos2(left, area.bottom() + 6.0), g, muted);
        }
    }
    let Some(h) = response.hover_pos().filter(|h| area.contains(*h)) else {
        return;
    };
    let points = all
        .iter()
        .flat_map(|s| s.points.iter().map(move |(at, v)| (s, *at, *v)));
    let near = points
        .map(|(s, at, v)| (h.distance_sq(pos2(x(s.start + at + 0.5), y(v))), s, at, v))
        .min_by(|a, b| a.0.total_cmp(&b.0));
    if let Some((d, s, at, v)) = near
        && d < 100.0
    {
        q.circle_stroke(
            pos2(x(s.start + at + 0.5), y(v)),
            4.0,
            Stroke::new(1.5, color(p.text)),
        );
        let place = format!(
            "{}, {} Mb",
            s.name,
            tr.number(at, usize::from(at.fract() != 0.0))
        );
        let text = format!("{place}\n{value_label}: {}", tr.number(v, 2));
        response.on_hover_text_at_pointer(text);
    }
}

fn chart(
    ui: &mut Ui,
    tr: Tr,
    part: &Part,
    kind: ChartKind,
    row_label: &str,
    value_label: &str,
    rows: &[Series],
) {
    let p = palette(ui);
    let total = |r: &Series| match kind {
        ChartKind::StackedBar => r.values.iter().sum::<f64>(),
        _ => r.values.iter().copied().fold(0.0, f64::max),
    };
    let max = rows.iter().map(total).fold(0.0, f64::max);
    if kind == ChartKind::Scatter {
        genome_wide(ui, tr, row_label, value_label, rows, max);
        return;
    }
    if rows.is_empty() || !max.is_finite() || max <= 0.0 {
        w::muted(ui, &tr.t("table-empty"));
        return;
    }
    if kind == ChartKind::Line || rows.len() > MANY && rows.iter().all(|r| r.at.is_some()) {
        plot(ui, tr, kind, row_label, value_label, rows, max);
        return;
    }
    let tick = step(max);
    let top = (max / tick - 1e-9).ceil() * tick;
    let digits = usize::try_from((-tick.log10().floor()).max(0.0) as i64).unwrap_or(0);
    let labels: Vec<String> = rows.iter().map(|r| part.text(&r.label, tr.0)).collect();
    let widest = labels
        .iter()
        .chain([&row_label.to_string()])
        .map(|l| {
            ui.painter()
                .layout_no_wrap(l.clone(), mono(12.5), color(p.text))
                .size()
                .x
        })
        .fold(0.0, f32::max)
        .min(260.0);
    let (line, head, foot) = (22.0, 22.0, 42.0);
    let size = vec2(
        ui.available_width().min(860.0),
        head + rows.len() as f32 * line + foot,
    );
    let (rect, response) = ui.allocate_exact_size(size, Sense::hover());
    let spoken = format!("{row_label}, {value_label}");
    response.widget_info(|| egui::WidgetInfo::labeled(egui::accesskit::Role::Image, true, &spoken));
    let q = ui.painter_at(rect);
    let plot = Rect::from_min_max(
        pos2(rect.left() + widest + 14.0, rect.top() + head),
        pos2(rect.right() - 60.0, rect.bottom() - foot),
    );
    let x = |v: f64| plot.left() + (v / top) as f32 * plot.width();
    q.text(
        rect.left_top(),
        Align2::LEFT_TOP,
        row_label,
        sans(12.5),
        color(p.muted),
    );
    let mut t = 0.0;
    while t <= top * 1.0001 {
        q.vline(x(t), plot.y_range(), Stroke::new(1.0, color(p.line)));
        q.text(
            pos2(x(t), plot.bottom() + 5.0),
            Align2::CENTER_TOP,
            tr.number(t, digits),
            mono(12.0),
            color(p.muted),
        );
        t += tick;
    }
    q.hline(
        plot.x_range(),
        plot.bottom(),
        Stroke::new(1.0, color(p.muted)),
    );
    q.text(
        pos2(plot.center().x, rect.bottom() - 2.0),
        Align2::CENTER_BOTTOM,
        value_label,
        sans(12.5),
        color(p.muted),
    );
    for (i, (r, name)) in rows.iter().zip(&labels).enumerate() {
        let y = plot.top() + (i as f32 + 0.5) * line;
        let clip = q.with_clip_rect(Rect::from_min_max(
            pos2(rect.left(), rect.top()),
            pos2(plot.left() - 8.0, rect.bottom()),
        ));
        clip.text(
            pos2(rect.left(), y),
            Align2::LEFT_CENTER,
            name,
            mono(12.5),
            color(p.text),
        );
        let bar = |a: f64, b: f64, c| {
            let r = Rect::from_min_max(pos2(x(a), y - 6.5), pos2(x(b).max(x(a) + 1.0), y + 6.5));
            q.rect_filled(r, CornerRadius::same(2), color(c));
        };
        let mut value = r.values.first().copied().unwrap_or(0.0);
        match kind {
            ChartKind::Bar | ChartKind::Line | ChartKind::Scatter => bar(0.0, value, p.series[0]),
            ChartKind::StackedBar => {
                let mut at = 0.0;
                for (k, v) in r.values.iter().enumerate() {
                    bar(at, at + v, p.series[k.min(2)]);
                    at += v;
                }
                value = at;
            }
            ChartKind::Interval => {
                if let [lo, mid, hi] = r.values[..] {
                    let ink = Stroke::new(2.0, color(p.series[0]));
                    q.hline(x(lo)..=x(hi), y, ink);
                    q.circle_filled(pos2(x(mid), y), 4.0, color(p.accent_text));
                    value = mid;
                }
            }
        }
        let end = r.values.last().copied().unwrap_or(0.0).max(value);
        let shown = if value.fract().abs() < 1e-9 {
            0
        } else {
            digits + 1
        };
        q.text(
            pos2(x(end) + 6.0, y),
            Align2::LEFT_CENTER,
            tr.number(value, shown),
            mono(12.0),
            color(p.text),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::{place, step};
    use genome_engine::genes::Genome;

    #[test]
    fn places_in_table_rows() {
        let at = |cells: &[&str]| {
            let cells: Vec<String> = cells.iter().map(|c| c.to_string()).collect();
            place(&cells).map(|(i, r)| (i, Genome::grch38().label(r)))
        };
        let span = at(&["chr17", "45613817", "46277010", "Deletion"]);
        assert_eq!(span, Some((0, "chr17:45,613,817-46,277,010".into())));
        let single = at(&["KRT17", "c.784A>T", "chr17:41621643"]);
        assert_eq!(single, Some((2, "chr17:41,621,643".into())));
        assert_eq!(at(&["chr6", "13", "20"]), None);
        assert_eq!(at(&["chr6", "38", "16", "8"]), None);
        assert_eq!(at(&["chr6", "1.5", "4.3", "1891584"]), None);
        assert_eq!(at(&["HLA-A", "1"]), None);
    }

    #[test]
    fn round_ticks() {
        for (max, want) in [
            (5.0, 1.0),
            (60.0, 20.0),
            (99.0, 20.0),
            (0.7, 0.2),
            (3000.0, 1000.0),
        ] {
            assert!(
                (step(max) - want).abs() < 1e-9 * want,
                "{max}: {}",
                step(max)
            );
        }
    }
}
