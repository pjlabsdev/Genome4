//! Ansicht „Vergleich“: Befunde und Varianten einer zweiten Probe neben denen der offenen.
//!
//! Verglichen werden die Aussagen der Werkzeuge und die Allele der annotierten Varianten. Gedeutet
//! wird nichts: ob ein Unterschied etwas bedeutet, sagt die Ansicht nicht.

use crate::app::App;
use crate::format::Tr;
use crate::sample::{Loaded, Opened, step_name};
use crate::theme::{bold, color, palette};
use crate::variants::{self, Filter, VariantsState};
use crate::widgets::{self as w, Tone};
use eframe::egui::{self, RichText, ScrollArea, Ui, vec2};
use genome_engine::genes::{Region, thousands};
use genome_engine::library::Sample;
use genome_engine::report::{Alike, Finding, Part};
use genome_engine::variants::{Pair, Variant, pairs};
use std::path::{Path, PathBuf};
use std::rc::Rc;

/// Welche Varianten des Vergleichs zu sehen sind.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Side {
    #[default]
    Differences,
    First,
    Second,
    Both,
}

/// Ende der beiden Annotationen: daran ist zu erkennen, ob die Paare noch gelten.
type Stamp = [Option<String>; 2];

#[derive(Default)]
pub(crate) struct CompareState {
    other: Option<Box<Opened>>,
    show_variants: bool,
    /// Auch gleiche Aussagen zeigen.
    all_findings: bool,
    side: Side,
    filter: Filter,
    pairs: Option<(Stamp, Vec<Pair>)>,
    shown: Option<(Side, Filter, Shown)>,
    picked: Option<usize>,
}

#[derive(Default)]
struct Shown {
    list: Vec<usize>,
    both: usize,
    first: usize,
    second: usize,
}

impl CompareState {
    pub fn choose(&mut self, dir: &Path, samples: &[Rc<Sample>]) {
        if self.other.as_ref().is_none_or(|o| o.dir != dir) {
            self.other = Some(Box::new(Opened::new(dir)));
            self.pairs = None;
            self.shown = None;
            self.picked = None;
        }
        self.sync(samples);
    }

    /// Liest neue Berichte der zweiten Probe; ist sie nicht mehr in der Liste, endet der Vergleich.
    pub fn sync(&mut self, samples: &[Rc<Sample>]) {
        let Some(o) = &mut self.other else { return };
        match samples.iter().find(|s| s.dir == o.dir) {
            Some(s) => o.sync(s),
            None => *self = CompareState::default(),
        }
    }

    pub fn shows_variants(&self) -> bool {
        self.show_variants && self.other.is_some()
    }

    /// Gewählte Variante, aus der Probe, die sie hat.
    pub fn picked<'a>(&'a self, first: &'a VariantsState) -> Option<&'a Variant> {
        let list = |s: &'a VariantsState, i: usize| s.list()?.0.list.get(i);
        match *self.pairs.as_ref()?.1.get(self.picked?)? {
            Pair::First(i) | Pair::Both(i, _) => list(first, i),
            Pair::Second(i) => list(&self.other.as_ref()?.variants, i),
        }
    }
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let samples = &app.samples;
    let Some(o) = &mut app.opened else { return };
    w::title(ui, &tr.t("tab-compare"), "");
    let mut chosen: Option<PathBuf> = None;
    let other = o.compare.other.as_ref().map(|x| x.dir.clone());
    let second = samples.iter().find(|x| Some(&x.dir) == other.as_ref());
    ui.horizontal_wrapped(|ui| {
        let label = tr.t("compare-other");
        ui.label(&label);
        let text = second.map_or_else(|| tr.t("compare-choose"), |x| x.name.clone());
        let r = egui::ComboBox::from_id_salt("zweite-probe")
            .selected_text(text)
            .width(200.0)
            .show_ui(ui, |ui| {
                for x in samples.iter().filter(|x| x.dir != s.dir) {
                    let on = Some(&x.dir) == other.as_ref();
                    if ui.selectable_label(on, &x.name).clicked() {
                        chosen = Some(x.dir.clone());
                    }
                }
            });
        r.response.accessible_name(label);
        if second.is_some() {
            let c = &mut o.compare;
            ui.radio_value(&mut c.show_variants, false, tr.t("tab-findings"));
            ui.radio_value(&mut c.show_variants, true, tr.t("tab-variants"));
        }
    });
    let jump = match second {
        Some(b) if o.compare.show_variants => {
            let b = b.clone();
            variants_view(ui, tr, o, s, &b)
        }
        Some(b) => {
            let names = [&*s.name, &*b.name];
            findings_view(ui, tr, o, s, names);
            None
        }
        None => {
            w::muted(ui, &tr.t("compare-text"));
            None
        }
    };
    if let Some(dir) = chosen {
        o.compare.choose(&dir, &app.samples);
    }
    if let Some(r) = jump {
        crate::map::jump(o, r);
    }
}

/// Eine Aussage in beiden Proben; eine Seite kann fehlen.
struct Line<'a> {
    a: Option<&'a Finding>,
    b: Option<&'a Finding>,
    alike: Alike,
}

/// Gleiche Kennung heißt gleiche Frage. Kommt eine Kennung mehrmals vor, zählt die Reihenfolge.
fn lines<'a>(a: &'a [Finding], b: &'a [Finding]) -> Vec<Line<'a>> {
    let mut left: Vec<&Finding> = b.iter().collect();
    let mut out: Vec<Line> = a
        .iter()
        .map(|f| {
            let at = left.iter().position(|x| x.id == f.id);
            let g = at.map(|i| left.remove(i));
            let alike = g.map_or(Alike::Different, |g| f.text.alike(&g.text));
            Line {
                a: Some(f),
                b: g,
                alike,
            }
        })
        .collect();
    out.extend(left.into_iter().map(|g| Line {
        a: None,
        b: Some(g),
        alike: Alike::Different,
    }));
    out
}

fn findings_view(ui: &mut Ui, tr: Tr, o: &mut Opened, s: &Sample, names: [&str; 2]) {
    let c = &mut o.compare;
    let Some(other) = &c.other else { return };
    let part = |l: &'_ Loaded| l.part.is_ok();
    let steps: Vec<(&Loaded, &Loaded)> = o
        .parts
        .iter()
        .filter(|l| part(l))
        .filter_map(|l| {
            let twin = other.parts.iter().find(|x| x.step == l.step && part(x))?;
            Some((l, twin))
        })
        .collect();
    if steps.is_empty() {
        w::muted(ui, &tr.t("compare-nothing"));
        return;
    }
    let tools: Vec<(String, &Part, &Part, Vec<Line>)> = steps
        .into_iter()
        .filter_map(|(a, b)| {
            let (pa, pb) = (a.part.as_ref().ok()?, b.part.as_ref().ok()?);
            let step = s.run.as_ref().and_then(|r| r.step(&a.step));
            let name = step.map_or_else(|| a.step.clone(), |x| step_name(tr, x));
            Some((name, pa, pb, lines(&pa.findings, &pb.findings)))
        })
        .collect();
    let count = |k: Alike| {
        let all = tools.iter().flat_map(|t| &t.3);
        all.filter(|l| l.alike == k).count().to_string()
    };
    ui.horizontal_wrapped(|ui| {
        let mut only = !c.all_findings;
        ui.checkbox(&mut only, tr.t("compare-differences"));
        c.all_findings = !only;
        let args = [
            ("different", &*count(Alike::Different)),
            ("numbers", &*count(Alike::Numbers)),
            ("same", &*count(Alike::Same)),
        ];
        w::small(ui, &tr.f("compare-count", &args));
    });
    let all = c.all_findings;
    let p = palette(ui);
    w::sheet(ui, |ui| {
        ui.columns(2, |cols| {
            for (ui, name) in cols.iter_mut().zip(names) {
                ui.label(RichText::new(name).font(bold(15.0)));
            }
        });
        ui.separator();
        ScrollArea::vertical()
            .auto_shrink([false, false])
            .id_salt("vergleich")
            .show(ui, |ui| {
                let mut any = false;
                for (name, pa, pb, lines) in &tools {
                    let visible = |l: &&Line| all || l.alike != Alike::Same;
                    if !lines.iter().any(|l| visible(&l)) {
                        continue;
                    }
                    any = true;
                    w::heading(ui, name);
                    for l in lines.iter().filter(visible) {
                        let ink = match l.alike {
                            Alike::Different => p.text,
                            _ => p.muted,
                        };
                        let sides = [(l.a, pa), (l.b, pb)];
                        let r = ui.columns(2, |cols| {
                            for (ui, (f, part)) in cols.iter_mut().zip(sides) {
                                let text = match f {
                                    Some(f) => part.text(&f.text, tr.0),
                                    None => tr.t("compare-missing"),
                                };
                                let c = if f.is_some() { ink } else { p.muted };
                                let text = RichText::new(text).color(color(c));
                                ui.add(egui::Label::new(text).wrap());
                            }
                            cols[0].min_rect().union(cols[1].min_rect())
                        });
                        if l.alike == Alike::Different {
                            let bar = egui::Rect::from_min_max(
                                r.left_top() - vec2(8.0, 0.0),
                                r.left_bottom() - vec2(5.0, 0.0),
                            );
                            ui.painter().rect_filled(bar, 1, color(p.accent));
                        } else if l.alike == Alike::Numbers {
                            w::small(ui, &tr.t("compare-numbers"));
                        }
                        ui.add_space(6.0);
                    }
                }
                if !any {
                    w::muted(ui, &tr.t("compare-same"));
                }
            });
    });
}

fn variants_view(
    ui: &mut Ui,
    tr: Tr,
    o: &mut Opened,
    first: &Sample,
    second: &Sample,
) -> Option<Region> {
    let c = &mut o.compare;
    let other = c.other.as_mut()?;
    // Beide zugleich lesen; angezeigt wird, was noch fehlt.
    let a = variants::ready(ui, tr, &mut o.variants, first);
    let b = variants::ready(ui, tr, &mut other.variants, second);
    if !a || !b {
        return None;
    }
    let ((a, done_a), (b, done_b)) = (o.variants.list()?, other.variants.list()?);
    let stamp = [done_a.clone(), done_b.clone()];
    if c.pairs.as_ref().is_none_or(|p| p.0 != stamp) {
        c.pairs = Some((stamp, pairs(a, b)));
        c.shown = None;
        c.picked = None;
    }
    let list = &c.pairs.as_ref()?.1;
    let version = |s: &Sample| Some(s.run.as_ref()?.step("anno")?.version.clone());
    if version(first) != version(second) {
        w::banner(ui, Tone::Warn, |ui| ui.label(tr.t("compare-versions")));
    }
    ui.horizontal_wrapped(|ui| {
        for (side, text) in [
            (Side::Differences, tr.t("compare-any")),
            (Side::First, tr.f("compare-only", &[("name", &first.name)])),
            (
                Side::Second,
                tr.f("compare-only", &[("name", &second.name)]),
            ),
            (Side::Both, tr.t("compare-both")),
        ] {
            ui.radio_value(&mut c.side, side, text);
        }
    });
    // Die Schalter für Häufigkeit und ClinVar gelten nur, wenn beide Dateien die Angaben haben.
    let poorer = if a.has_frequency && a.has_clinvar {
        b
    } else {
        a
    };
    variants::filters(ui, tr, poorer, &mut c.filter);
    let known = c.shown.as_ref();
    if known.is_none_or(|(side, f, _)| *side != c.side || *f != c.filter) {
        let wanted = variants::wanted(&c.filter, a.has_frequency && b.has_frequency);
        let mut shown = Shown::default();
        for (n, pair) in list.iter().enumerate() {
            let (count, seen, fits) = match *pair {
                Pair::Both(i, j) => {
                    let (x, y) = (&a.list[i], &b.list[j]);
                    let changed = x.homozygous != y.homozygous;
                    let fits = c.side == Side::Both || c.side == Side::Differences && changed;
                    (&mut shown.both, wanted(x) || wanted(y), fits)
                }
                Pair::First(i) => {
                    let fits = matches!(c.side, Side::Differences | Side::First);
                    (&mut shown.first, wanted(&a.list[i]), fits)
                }
                Pair::Second(i) => {
                    let fits = matches!(c.side, Side::Differences | Side::Second);
                    (&mut shown.second, wanted(&b.list[i]), fits)
                }
            };
            if !seen {
                continue;
            }
            *count += 1;
            if fits {
                shown.list.push(n);
            }
        }
        c.shown = Some((c.side, c.filter.clone(), shown));
    }
    let shown = &c.shown.as_ref()?.2;
    let args = [
        ("both", &*thousands(shown.both as u64)),
        ("a", &*thousands(shown.first as u64)),
        ("b", &*thousands(shown.second as u64)),
        ("first", &first.name),
        ("second", &second.name),
    ];
    let count = tr.f("compare-variants", &args);
    w::small(ui, &format!("{count} {}", tr.t("compare-caution")));
    let columns = [(first.name.clone(), 0.13), (second.name.clone(), 0.13)];
    variants::table(ui, tr, &columns, &shown.list, &mut c.picked, |n| {
        let copies = |v: &Variant| variants::zygosity(tr, v);
        let none = || tr.t("compare-not-found");
        match list[n] {
            Pair::Both(i, j) => {
                let (x, y) = (&a.list[i], &b.list[j]);
                (x, vec![copies(x), copies(y)])
            }
            Pair::First(i) => (&a.list[i], vec![copies(&a.list[i]), none()]),
            Pair::Second(i) => (&b.list[i], vec![none(), copies(&b.list[i])]),
        }
    })
}
