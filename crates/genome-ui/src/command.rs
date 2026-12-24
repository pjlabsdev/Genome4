//! Befehlszeile (Cmd+K, sonst Strg+K): Gene, Stellen, Befunde, Proben und Handlungen in einem Feld.

use crate::app::{App, Page};
use crate::format::Tr;
use crate::map::{self, gene_of};
use crate::sample::{Opened, Tab, step_name};
use crate::theme::{color, medium, mono, palette, sans};
use eframe::egui::{
    self, Align2, Context, CornerRadius, Key, KeyboardShortcut, Modifiers, Sense, Ui, vec2,
};
use genome_engine::genes::{Genome, Hit, Region};
use genome_engine::library::Sample;
use std::path::PathBuf;

const SHORTCUT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::K);
/// Mehr Treffer liest niemand; wer sie braucht, tippt weiter.
const LIMIT: usize = 9;

#[derive(Default)]
pub(crate) struct Command {
    text: String,
    chosen: usize,
}

#[derive(Clone, Debug)]
enum Target {
    New,
    Settings,
    Sample(PathBuf),
    Tab(Tab),
    Report(PathBuf),
    Map(Region),
    Finding(String, Option<Region>),
}

struct Item {
    title: String,
    /// Art des Treffers, rechts daneben.
    kind: String,
    target: Target,
}

pub(crate) fn shortcut_text() -> &'static str {
    if cfg!(target_os = "macos") {
        "Cmd+K"
    } else {
        "Ctrl+K"
    }
}

fn items(app: &App, tr: Tr, text: &str) -> Vec<Item> {
    let q = text.trim().to_lowercase();
    let hit = |t: &str| q.is_empty() || t.to_lowercase().contains(&q);
    let mut out = Vec::new();
    let current = app.current();
    let mut add = |title: String, kind: &str, target| {
        out.push(Item {
            title,
            kind: tr.t(kind),
            target,
        });
    };
    if let (Some(s), Some(o)) = (&current, &app.opened) {
        if !q.is_empty() {
            findings(o, s, tr, &q, &mut add);
            let g = Genome::grch38();
            for h in g.search(text, 5) {
                match h {
                    Hit::Gene(i) => {
                        let x = &g.genes[i];
                        let place = g.label(x.region());
                        add(
                            format!("{}  {place}", x.name),
                            "cmd-gene",
                            Target::Map(x.region()),
                        );
                    }
                    Hit::Region(r) => add(g.label(r), "cmd-place", Target::Map(r)),
                }
            }
        }
        let html = s
            .run
            .as_ref()
            .and_then(|r| genome_engine::run::resolve(&s.dir, r.overall.html.as_ref()?));
        if let Some(p) = html.filter(|p| p.is_file())
            && hit(&tr.t("open-report"))
        {
            add(tr.t("open-report"), "cmd-action", Target::Report(p));
        }
        for (tab, key) in [
            (Tab::Findings, "tab-findings"),
            (Tab::Map, "tab-map"),
            (Tab::Analysis, "tab-analysis"),
            (Tab::Log, "tab-log"),
        ] {
            if hit(&tr.t(key)) {
                add(tr.t(key), "cmd-view", Target::Tab(tab));
            }
        }
    }
    for s in &app.samples {
        if hit(&s.name) && current.as_ref().is_none_or(|c| c.dir != s.dir) {
            add(s.name.clone(), "cmd-sample", Target::Sample(s.dir.clone()));
        }
    }
    for (key, target) in [("new-sample", Target::New), ("settings", Target::Settings)] {
        if hit(&tr.t(key)) {
            add(tr.t(key), "cmd-action", target);
        }
    }
    out.truncate(LIMIT);
    out
}

fn findings(o: &Opened, s: &Sample, tr: Tr, q: &str, add: &mut impl FnMut(String, &str, Target)) {
    let mut n = 0;
    for l in &o.parts {
        let Ok(part) = &l.part else { continue };
        let step = s.run.as_ref().and_then(|r| r.step(&l.step));
        let name = step.map_or_else(|| l.step.clone(), |x| step_name(tr, x));
        for f in &part.findings {
            let text = part.text(&f.text, tr.0);
            if n < 4 && (text.to_lowercase().contains(q) || name.to_lowercase().contains(q)) {
                n += 1;
                let gene = gene_of(&part.tool, f).map(|g| g.region());
                add(text, "cmd-finding", Target::Finding(l.step.clone(), gene));
            }
        }
    }
}

pub(crate) fn show(app: &mut App, ctx: &Context) {
    if ctx.input_mut(|i| i.consume_shortcut(&SHORTCUT)) {
        app.command = match app.command {
            Some(_) => None,
            None => Some(Command::default()),
        };
    }
    let Some(mut c) = app.command.take() else {
        return;
    };
    let tr = app.tr();
    let list = items(app, tr, &c.text);
    let (down, up, enter) = ctx.input_mut(|i| {
        (
            i.consume_key(Modifiers::NONE, Key::ArrowDown),
            i.consume_key(Modifiers::NONE, Key::ArrowUp),
            i.key_pressed(Key::Enter),
        )
    });
    if !list.is_empty() {
        c.chosen = (c.chosen + usize::from(down) + list.len() * usize::from(up) - usize::from(up))
            % list.len();
    }
    let mut target = None;
    let area = egui::Modal::default_area(egui::Id::unique("befehl"))
        .anchor(Align2::CENTER_TOP, vec2(0.0, 90.0));
    let r = egui::Modal::new(egui::Id::unique("befehl"))
        .area(area)
        .show(ctx, |ui| {
            ui.set_width(600.0);
            let field = ui.add(
                egui::TextEdit::singleline(&mut c.text)
                    .hint_text(tr.t("cmd-hint"))
                    .font(mono(16.0))
                    .margin(egui::Margin::symmetric(12, 11))
                    .desired_width(f32::INFINITY),
            );
            field.request_focus();
            if field.changed() {
                c.chosen = 0;
            }
            field.accessible_name(tr.t("cmd-hint"));
            ui.add_space(4.0);
            ui.spacing_mut().item_spacing.y = 2.0;
            for (i, item) in list.iter().enumerate() {
                if line(ui, item, i == c.chosen) || (enter && i == c.chosen) {
                    target = Some(item.target.clone());
                }
            }
            if list.is_empty() {
                crate::widgets::muted(ui, &tr.t("cmd-none"));
            }
        });
    if let Some(t) = target {
        go(app, t);
    } else if !r.should_close() {
        app.command = Some(c);
    }
}

fn line(ui: &mut Ui, item: &Item, on: bool) -> bool {
    let p = palette(ui);
    let (rect, r) = ui.allocate_exact_size(vec2(ui.available_width(), 34.0), Sense::click());
    r.widget_info(|| {
        let name = format!("{}, {}", item.title, item.kind);
        egui::WidgetInfo::selected(egui::accesskit::Role::Button, true, on, name)
    });
    let q = ui.painter_at(rect);
    if on || r.hovered() {
        q.rect_filled(
            rect,
            CornerRadius::same(pj_design::RADIUS_CONTROL),
            color(p.soft),
        );
    }
    let kind = q.text(
        rect.right_center() - vec2(12.0, 0.0),
        Align2::RIGHT_CENTER,
        &item.kind,
        sans(12.5),
        color(p.muted),
    );
    let mut text = rect;
    text.set_right(kind.left() - 10.0);
    q.with_clip_rect(text).text(
        rect.left_center() + vec2(12.0, 0.0),
        Align2::LEFT_CENTER,
        &item.title,
        if on { medium(13.5) } else { mono(13.5) },
        color(p.text),
    );
    r.on_hover_cursor(egui::CursorIcon::PointingHand).clicked()
}

fn go(app: &mut App, t: Target) {
    match t {
        Target::New => app.page = Page::New,
        Target::Settings => app.page = Page::Settings,
        Target::Sample(dir) => app.select(&dir),
        Target::Report(p) => app.open_external(p),
        other => {
            app.page = Page::Sample;
            let Some(o) = &mut app.opened else { return };
            match other {
                Target::Tab(t) => o.tab = Some(t),
                Target::Map(r) => map::jump(o, r),
                Target::Finding(step, gene) => {
                    o.tool = Some(step);
                    o.tab = Some(Tab::Findings);
                    // Die Karte steht beim Umschalten schon an der passenden Stelle.
                    if let Some(r) = gene {
                        o.map.go(r);
                    }
                }
                _ => {}
            }
        }
    }
}
