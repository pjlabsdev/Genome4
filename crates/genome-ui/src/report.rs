//! Befunde: Kernaussagen aller Werkzeuge und der Bericht eines einzelnen.
//!
//! Alles stammt aus den Berichtsbausteinen. Die Ansicht rechnet nichts und lässt nichts weg: was
//! sie nicht zeichnen kann, nennt sie.

use crate::app::App;
use crate::format::Tr;
use crate::map;
use crate::sample::{Loaded, step_name};
use crate::theme::{color, medium, mono, palette, sans};
use crate::widgets::{self as w, Tone};
use eframe::egui::{
    self, Align2, CornerRadius, Grid, Rect, RichText, ScrollArea, Sense, Stroke, Ui, pos2, vec2,
};
use genome_engine::genes::Region;
use genome_engine::library::Sample;
use genome_engine::report::{
    Block, Certainty, ChartKind, Checksum, Content, Finding, Msg, Part, Series,
};
use genome_engine::run::{self, State};

/// Was der Nutzer angeklickt hat; ausgeführt wird es nach dem Zeichnen.
enum Click {
    Tool(Option<String>),
    Open(std::ffi::OsString),
    Map(Region),
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(o) = &app.opened else { return };
    if o.parts.is_empty() {
        let key = if s.alive {
            "findings-soon"
        } else {
            "findings-none"
        };
        w::muted(ui, &tr.t(key));
        return;
    }
    let name = |id: &str| {
        s.run
            .as_ref()
            .and_then(|r| r.step(id))
            .map_or_else(|| id.to_string(), |x| step_name(tr, x))
    };
    let mut click = None;
    ui.horizontal_wrapped(|ui| {
        if chip(ui, o.tool.is_none(), &tr.t("all-findings")) {
            click = Some(Click::Tool(None));
        }
        for l in &o.parts {
            if chip(ui, o.tool.as_ref() == Some(&l.step), &name(&l.step)) {
                click = Some(Click::Tool(Some(l.step.clone())));
            }
        }
    });
    ui.add_space(6.0);
    let one = o
        .tool
        .as_ref()
        .and_then(|t| o.parts.iter().find(|l| l.step == *t));
    ScrollArea::vertical()
        .auto_shrink([false, false])
        .id_salt(("befunde", &o.tool))
        .show(ui, |ui| {
            ui.set_max_width(ui.available_width().min(980.0));
            match one {
                Some(l) => tool(ui, tr, s, l, &mut click),
                None => {
                    if s.alive {
                        w::small(ui, &tr.t("findings-more"));
                    }
                    for l in &o.parts {
                        overview(ui, tr, s, l, &name(&l.step), &mut click);
                    }
                    w::small(ui, &tr.t("ruo"));
                }
            }
            ui.add_space(24.0);
        });
    match click {
        Some(Click::Tool(t)) => {
            if let Some(o) = &mut app.opened {
                o.tool = t;
            }
        }
        Some(Click::Open(t)) => app.open_external(t),
        Some(Click::Map(r)) => {
            if let Some(o) = &mut app.opened {
                map::jump(o, r);
            }
        }
        None => {}
    }
}

fn chip(ui: &mut Ui, on: bool, text: &str) -> bool {
    let p = palette(ui);
    let fill = color(if on { p.surface } else { p.paper });
    let line = color(if on { p.accent_text } else { p.line });
    let r = ui.add(
        egui::Button::new(RichText::new(text).color(color(p.text)))
            .fill(fill)
            .stroke(Stroke::new(1.0, line))
            .min_size(vec2(0.0, 32.0)),
    );
    let label = text.to_string();
    r.widget_info(|| egui::WidgetInfo::selected(egui::accesskit::Role::Button, true, on, &label));
    r.clicked()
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

/// Höchstens so viele Aussagen je Werkzeug in der Übersicht; der Rest steht im Bericht.
const SHOWN: usize = 6;

fn overview(ui: &mut Ui, tr: Tr, s: &Sample, l: &Loaded, name: &str, click: &mut Option<Click>) {
    w::card(ui, |ui| {
        ui.horizontal(|ui| {
            ui.label(RichText::new(name).font(medium(16.0)));
            let r = w::text_button(ui, &tr.t("full-result"));
            let label = format!("{name}: {}", tr.t("full-result"));
            if r.accessible_name(label).clicked() {
                *click = Some(Click::Tool(Some(l.step.clone())));
            }
        });
        let part = match &l.part {
            Ok(p) => p,
            Err(e) => {
                ui.label(tr.t("report-unreadable"));
                w::code(ui, e);
                return;
            }
        };
        warnings(ui, tr, s, part);
        for f in part.findings.iter().take(SHOWN) {
            finding(ui, tr, part, f, false, click);
        }
        if part.findings.len() > SHOWN {
            w::small(ui, &tr.n("more-findings", part.findings.len() - SHOWN));
        }
        if part.findings.is_empty() {
            w::muted(ui, &tr.t("no-findings"));
        }
    });
    ui.add_space(4.0);
}

fn finding(ui: &mut Ui, tr: Tr, part: &Part, f: &Finding, full: bool, click: &mut Option<Click>) {
    ui.horizontal_top(|ui| {
        w::certainty(ui, f.certainty, &certainty_name(tr, f.certainty));
        ui.vertical(|ui| {
            ui.spacing_mut().item_spacing.y = 3.0;
            ui.add(egui::Label::new(part.text(&f.text, tr.0)).wrap());
            let mut note = certainty_name(tr, f.certainty);
            if let Some(t) = &f.certainty_text {
                note = format!("{note}. {}", part.text(t, tr.0));
            }
            if full || f.certainty != Certainty::Certain {
                w::small(ui, &note);
            }
            if full {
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
    ui.label(RichText::new(part.text(&part.title, tr.0)).font(medium(18.0)));
    let mut meta = vec![format!("{} {}", part.tool, part.version)];
    meta.extend(part.assembly.clone());
    meta.extend(
        part.data
            .iter()
            .map(|(n, v)| format!("{n} {v}").trim().to_string()),
    );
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
    w::card(ui, |ui| {
        for f in &part.findings {
            finding(ui, tr, part, f, true, click);
        }
        if part.findings.is_empty() {
            w::muted(ui, &tr.t("no-findings"));
        }
    });
    texts(ui, tr, part, "meaning", &part.meaning);
    for (i, b) in part.results.iter().enumerate() {
        w::heading(ui, &part.text(&b.title, tr.0));
        block(ui, tr, part, b, i);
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
                w_code(ui, &need.unwrap_or_default());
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

fn block(ui: &mut Ui, tr: Tr, part: &Part, b: &Block, i: usize) {
    match &b.content {
        Content::Table { columns, rows } => table(ui, tr, part, columns, rows, i),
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

fn table(ui: &mut Ui, tr: Tr, part: &Part, columns: &[Msg], rows: &[Vec<Msg>], i: usize) {
    let p = palette(ui);
    if rows.is_empty() {
        w::muted(ui, &tr.t("table-empty"));
        return;
    }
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
                        for m in r {
                            w_code(ui, &part.text(m, tr.0));
                        }
                        ui.end_row();
                    }
                });
        });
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
    if rows.is_empty() || !max.is_finite() || max <= 0.0 {
        w::muted(ui, &tr.t("table-empty"));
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
            ChartKind::Bar => bar(0.0, value, p.series[0]),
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
    use super::step;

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
