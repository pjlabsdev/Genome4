//! Suche über alles (Cmd+K, sonst Strg+K): Gene, Stellen, Befunde, Proben und alle Handlungen der App in
//! einem Feld.

use crate::actions::{self, Cmd};
use crate::app::App;
use crate::format::Tr;
use crate::icons::{self, Icon};
use crate::map::{self, gene_of};
use crate::report::certainty_name;
use crate::sample::{Opened, Tab, step_name};
use crate::theme::{color, palette, sans};
use crate::variants;
use eframe::egui::{self, Align2, Context, CornerRadius, Key, Modifiers, Sense, Ui, vec2};
use genome_engine::genes::{Genome, Hit, Region};
use genome_engine::library::Sample;
use genome_engine::report::Certainty;
use std::path::PathBuf;

/// Mehr Treffer liest niemand; wer sie braucht, tippt weiter.
const LIMIT: usize = 12;

#[derive(Default)]
pub(crate) struct Command {
    text: String,
    chosen: usize,
}

#[derive(Clone, Debug)]
enum Target {
    Run(Cmd),
    Sample(PathBuf),
    Map(Region),
    /// Schritt, Nummer im Bericht und Ort des Gens.
    Finding {
        step: String,
        at: usize,
        gene: Option<Region>,
        certainty: Certainty,
    },
    Compare(PathBuf),
    /// Varianten zu einem Gen, einer Stelle oder rsID.
    Variants(String),
}

struct Item {
    icon: Icon,
    title: String,
    /// Rechts daneben: Art des Treffers, bei Handlungen ihre Taste.
    kind: String,
    target: Target,
}

fn items(app: &App, ctx: &Context, tr: Tr, text: &str) -> Vec<Item> {
    let q = text.trim().to_lowercase();
    let hit = |t: &str| q.is_empty() || t.to_lowercase().contains(&q);
    let mut out = Vec::new();
    let current = app.current();
    let mut add = |title: String, kind: &str, target| {
        let icon = match &target {
            Target::Run(c) => c.icon(),
            Target::Sample(_) => Icon::New,
            Target::Map(_) => Icon::Focus,
            Target::Finding { .. } => Icon::Findings,
            Target::Variants(_) => Icon::Variants,
            Target::Compare(_) => Icon::Compare,
        };
        let key = match &target {
            Target::Run(c) => c.shortcut().map(|k| actions::keys_text(ctx, &k)),
            Target::Finding { certainty, .. } if *certainty != Certainty::Certain => {
                let kind = tr.t(kind);
                Some(format!("{kind} · {}", certainty_name(tr, *certainty)))
            }
            _ => None,
        };
        out.push(Item {
            icon,
            title,
            kind: key.unwrap_or_else(|| tr.t(kind)),
            target,
        });
    };
    if let (Some(s), Some(o)) = (&current, &app.opened)
        && !q.is_empty()
    {
        {
            findings(o, s, tr, &q, &mut add);
            let g = Genome::grch38();
            let hits = g.search(text, 5);
            let about = match hits.first() {
                Some(Hit::Gene(i)) => Some(g.genes[*i].name.clone()),
                Some(Hit::Region(r)) => Some(g.label(*r)),
                None if q.starts_with("rs") => Some(q.clone()),
                None => None,
            };
            for h in hits {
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
            if let Some(a) = about.filter(|_| variants::annotated(s).is_some()) {
                let title = tr.f("variants-of", &[("what", &a)]);
                add(title, "tab-variants", Target::Variants(a));
            }
        }
    }
    for s in &app.samples {
        if hit(&s.name) && current.as_ref().is_none_or(|c| c.dir != s.dir) {
            add(s.name.clone(), "cmd-sample", Target::Sample(s.dir.clone()));
        }
    }
    if let Some(now) = &current
        && !q.is_empty()
    {
        for s in app.samples.iter().filter(|s| s.dir != now.dir) {
            let title = tr.f("compare-with", &[("name", &s.name)]);
            if hit(&title) {
                add(title, "tab-compare", Target::Compare(s.dir.clone()));
            }
        }
    }
    // Nur, was gerade geht; warum etwas anderes nicht geht, sagt das Menüband.
    for c in actions::ALL {
        let label = tr.t(app.label_of(c));
        if app.gate(c).is_ok() && hit(&label) {
            add(label, "cmd-action", Target::Run(c));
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
        for (i, f) in part.findings.iter().enumerate() {
            let text = part.text(&f.text, tr.0);
            if n < 4 && (text.to_lowercase().contains(q) || name.to_lowercase().contains(q)) {
                n += 1;
                let gene = gene_of(&part.tool, f).map(|g| g.region());
                add(
                    text,
                    "cmd-finding",
                    Target::Finding {
                        step: l.step.clone(),
                        at: i,
                        gene,
                        certainty: f.certainty,
                    },
                );
            }
        }
    }
}

pub(crate) fn show(app: &mut App, ctx: &Context) {
    let Some(mut c) = app.command.take() else {
        return;
    };
    let tr = app.tr();
    let list = items(app, ctx, tr, &c.text);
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
        .anchor(Align2::CENTER_TOP, vec2(0.0, 70.0));
    let r = egui::Modal::new(egui::Id::unique("befehl"))
        .area(area)
        .show(ctx, |ui| {
            ui.set_width(520.0);
            let field = ui.add(
                egui::TextEdit::singleline(&mut c.text)
                    .hint_text(tr.t("cmd-hint"))
                    .font(sans(15.0))
                    .margin(egui::Margin::symmetric(10, 8))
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
        go(app, ctx, t);
    } else if !r.should_close() {
        app.command = Some(c);
    }
}

fn line(ui: &mut Ui, item: &Item, on: bool) -> bool {
    let p = palette(ui);
    let (rect, r) = ui.allocate_exact_size(vec2(ui.available_width(), 29.0), Sense::click());
    r.widget_info(|| {
        let name = format!("{}, {}", item.title, item.kind);
        egui::WidgetInfo::selected(egui::accesskit::Role::Button, true, on, name)
    });
    let q = ui.painter_at(rect);
    if on || r.hovered() {
        q.rect_filled(
            rect,
            CornerRadius::same(pj_design::RADIUS_CONTROL),
            color(if on { p.accent_soft } else { p.soft }),
        );
    }
    let at = rect.left_center() + vec2(18.0, 0.0);
    icons::paint(&q, at, 18.0, item.icon, color(p.text), false);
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
        rect.left_center() + vec2(36.0, 0.0),
        Align2::LEFT_CENTER,
        &item.title,
        sans(13.5),
        color(p.text),
    );
    r.on_hover_cursor(egui::CursorIcon::PointingHand).clicked()
}

fn go(app: &mut App, ctx: &Context, t: Target) {
    match t {
        Target::Run(c) => app.run(ctx, c),
        Target::Sample(dir) => app.select(&dir),
        Target::Map(r) => {
            app.file = None;
            if let Some(o) = &mut app.opened {
                map::jump(o, r);
            }
        }
        Target::Compare(dir) => {
            app.file = None;
            if let Some(o) = &mut app.opened {
                o.tab = Some(Tab::Compare);
                o.compare.choose(&dir, &app.samples);
            }
        }
        Target::Variants(what) => {
            app.file = None;
            if let Some(o) = &mut app.opened {
                variants::find(o, &what);
            }
        }
        Target::Finding { step, at, gene, .. } => {
            app.file = None;
            let Some(o) = &mut app.opened else { return };
            o.picked = Some((step.clone(), at));
            o.tool = Some(step);
            o.tab = Some(Tab::Findings);
            // Die Karte steht beim Umschalten schon an der passenden Stelle.
            if let Some(r) = gene {
                o.map.go(r);
            }
        }
    }
}
