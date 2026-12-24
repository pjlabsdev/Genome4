//! Ansicht „Vergleich“: Befunde und Varianten einer zweiten Probe oder eines früheren Stands
//! derselben Probe neben denen der offenen.
//!
//! Verglichen werden die Aussagen der Werkzeuge und die Allele der annotierten Varianten. Gedeutet
//! wird nichts: ob ein Unterschied etwas bedeutet, sagt die Ansicht nicht.

use crate::app::App;
use crate::format::{Tr, moment};
use crate::report::certainty_name;
use crate::sample::{Loaded, Opened, step_name};
use crate::theme::{bold, color, palette};
use crate::variants::{self, Cell, Filter, Has, VariantsState};
use crate::widgets::{self as w, Tone};
use eframe::egui::{self, RichText, ScrollArea, Ui, vec2};
use genome_engine::genes::Region;
use genome_engine::history::{self, Cause};
use genome_engine::library::Sample;
use genome_engine::report::{Alike, Certainty, Finding, Part};
use genome_engine::variants::{Inherited, Origin, Pair, Variant, both_copies, family, pairs};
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

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) enum Mode {
    #[default]
    Findings,
    Variants,
    Family,
}

/// Welche Varianten des Kindes zu sehen sind.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Group {
    #[default]
    All,
    Neither,
    First,
    Second,
    BothCopies,
    Conflict,
}

/// Ende der Annotationen: daran ist zu erkennen, ob der Vergleich noch gilt.
type Stamp = Vec<Option<String>>;

/// Das zweite Elternteil und die Herkunft der Varianten; das erste ist die zweite Probe.
#[derive(Default)]
struct Family {
    parent: Option<Box<Opened>>,
    from: Group,
    origins: Option<(Stamp, Vec<Inherited>)>,
    shown: Option<(Group, Filter, Vec<usize>)>,
    picked: Option<usize>,
}

#[derive(Default)]
pub(crate) struct CompareState {
    /// Frühere Stände der offenen Probe, der jüngste zuerst.
    earlier: Vec<Rc<Sample>>,
    /// Berichte des jüngsten, für den Hinweis bei den Befunden.
    latest: Option<Box<Opened>>,
    other: Option<Box<Opened>>,
    family: Family,
    mode: Mode,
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
    changed: usize,
    /// Nur auf einer Seite in der Liste, und dort nur wegen ClinVar: Gefunden war sie vielleicht
    /// auf beiden.
    listed: usize,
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
            // Dieselbe Probe kann nicht beide Elternteile sein.
            let parent = self.family.parent.take().filter(|p| p.dir != dir);
            self.family = Family {
                parent,
                from: self.family.from,
                ..Family::default()
            };
        }
        self.follow(samples);
    }

    fn choose_parent(&mut self, dir: &Path, samples: &[Rc<Sample>]) {
        if self.family.parent.as_ref().is_none_or(|o| o.dir != dir) {
            self.family = Family {
                parent: Some(Box::new(Opened::new(dir))),
                from: self.family.from,
                ..Family::default()
            };
        }
        self.follow(samples);
    }

    /// Liest die früheren Stände der offenen Probe `s` und neue Berichte der zweiten.
    pub fn sync(&mut self, s: &Sample, samples: &[Rc<Sample>]) {
        let earlier = history::load(&s.dir, &s.name);
        self.earlier = earlier.into_iter().map(Rc::new).collect();
        match self.earlier.first().cloned() {
            Some(e) => {
                let known = self.latest.take().filter(|o| o.dir == e.dir);
                let mut o = known.unwrap_or_else(|| Box::new(Opened::new(&e.dir)));
                o.read(&e);
                self.latest = Some(o);
            }
            None => self.latest = None,
        }
        self.follow(samples);
    }

    /// Zahl der Aussagen, die im jüngsten früheren Stand anders lauteten, und dieser Stand.
    pub fn news(&self, parts: &[Loaded]) -> Option<(usize, &Rc<Sample>)> {
        let changed = twins(parts, &self.latest.as_ref()?.parts)
            .flat_map(|(_, new, old)| lines(&new.findings, &old.findings))
            .filter(|l| l.alike == Alike::Different)
            .count();
        (changed > 0).then_some((changed, self.earlier.first()?))
    }

    /// Zeigt den jüngsten früheren Stand neben dem heutigen.
    pub fn show_news(&mut self, samples: &[Rc<Sample>]) {
        if let Some(e) = self.earlier.first().cloned() {
            self.mode = Mode::Findings;
            self.choose(&e.dir, samples);
        }
    }

    /// Ist die zweite Probe nicht mehr in der Liste, endet der Vergleich.
    fn follow(&mut self, samples: &[Rc<Sample>]) {
        if let Some(o) = &mut self.family.parent {
            match samples.iter().find(|s| s.dir == o.dir) {
                Some(s) => o.read(s),
                None => self.family = Family::default(),
            }
        }
        let Some(o) = &mut self.other else { return };
        match samples.iter().chain(&self.earlier).find(|s| s.dir == o.dir) {
            Some(s) => o.read(s),
            None => {
                *self = CompareState {
                    earlier: std::mem::take(&mut self.earlier),
                    latest: self.latest.take(),
                    ..CompareState::default()
                }
            }
        }
    }

    pub fn shows_variants(&self) -> bool {
        self.shown_mode() != Mode::Findings && self.other.is_some()
    }

    /// Gewählte Variante, aus der Probe, die sie hat.
    pub fn picked<'a>(&'a self, first: &'a VariantsState) -> Option<&'a Variant> {
        let list = |s: &'a VariantsState, i: usize| s.list()?.0.list.get(i);
        if self.shown_mode() == Mode::Family {
            return list(first, self.family.picked?);
        }
        match *self.pairs.as_ref()?.1.get(self.picked?)? {
            Pair::First(i) | Pair::Both(i, _) => list(first, i),
            Pair::Second(i) => list(&self.other.as_ref()?.variants, i),
        }
    }
}

/// Auswahl einer weiteren Probe; gibt den Ordner zurück, wenn eine andere gewählt wurde.
fn choice(
    ui: &mut Ui,
    label: String,
    empty: String,
    samples: &[&Rc<Sample>],
    current: Option<&Path>,
) -> Option<PathBuf> {
    let mut chosen = None;
    ui.label(&label);
    let now = samples.iter().find(|x| Some(&*x.dir) == current);
    let r = egui::ComboBox::from_id_salt(&label)
        .selected_text(now.map_or(empty, |x| x.name.clone()))
        .width(200.0)
        .show_ui(ui, |ui| {
            for x in samples {
                let on = Some(&*x.dir) == current;
                if ui.selectable_label(on, &x.name).clicked() {
                    chosen = Some(x.dir.clone());
                }
            }
        });
    r.response.accessible_name(label);
    chosen
}

/// Womit sich die offene Probe vergleichen lässt: ihre früheren Stände, dann die anderen Proben.
fn others(app: &App, tr: Tr) -> (Vec<Rc<Sample>>, usize) {
    let Some(o) = &app.opened else {
        return (Vec::new(), 0);
    };
    let named = |e: &Rc<Sample>| {
        Rc::new(Sample {
            name: state_name(tr, e),
            ..(**e).clone()
        })
    };
    let mut all: Vec<Rc<Sample>> = o.compare.earlier.iter().map(named).collect();
    let states = all.len();
    all.extend(app.samples.iter().filter(|x| x.dir != o.dir).cloned());
    (all, states)
}

/// Was im Menüband geändert wurde.
pub(crate) enum Change {
    Other(PathBuf),
    Parent(PathBuf),
    Mode(Mode),
    OnlyDifferences(bool),
    Filter(Filter),
}

pub(crate) fn change(app: &mut App, c: Change) {
    let Some(o) = &mut app.opened else { return };
    let state = &mut o.compare;
    match c {
        Change::Other(dir) => state.choose(&dir, &app.samples),
        Change::Parent(dir) => state.choose_parent(&dir, &app.samples),
        Change::Mode(m) => state.mode = m,
        Change::OnlyDifferences(on) => state.all_findings = !on,
        Change::Filter(f) => state.filter = f,
    }
}

impl CompareState {
    fn is_past(&self) -> bool {
        let other = self.other.as_ref();
        other.is_some_and(|o| self.earlier.iter().any(|e| e.dir == o.dir))
    }

    /// Gezeigter Inhalt; ein früherer Stand ist kein Elternteil.
    fn shown_mode(&self) -> Mode {
        match self.mode {
            Mode::Family if self.is_past() => Mode::Findings,
            m => m,
        }
    }
}

/// Auswahl der Proben im Menüband, untereinander.
pub(crate) fn pickers(app: &App, ui: &mut Ui, tr: Tr) -> Option<Change> {
    let state = &app.opened.as_ref()?.compare;
    let (all, states) = others(app, tr);
    let all: Vec<&Rc<Sample>> = all.iter().collect();
    let other = state.other.as_ref().map(|x| &*x.dir);
    let mut change = None;
    let empty = || tr.t("compare-choose");
    ui.vertical(|ui| {
        ui.spacing_mut().item_spacing.y = 6.0;
        let label = tr.t("compare-other");
        change = choice(ui, label, empty(), &all, other).map(Change::Other);
        if other.is_some() && state.shown_mode() == Mode::Family {
            let rest = all[states..].iter().copied();
            let rest: Vec<_> = rest.filter(|x| Some(&*x.dir) != other).collect();
            let parent = state.family.parent.as_ref().map(|x| &*x.dir);
            if let Some(d) = choice(ui, tr.t("family-parent"), empty(), &rest, parent) {
                change = Some(Change::Parent(d));
            }
        }
    });
    change
}

/// Der Inhalt des Vergleichs für die drei Schaltflächen im Menüband: Name, ob er gerade geht und
/// ob er zu sehen ist.
pub(crate) fn modes(app: &App) -> [(Mode, &'static str, bool, bool); 3] {
    let state = app.opened.as_ref().map(|o| &o.compare);
    let ready = state.is_some_and(|c| c.other.is_some());
    let past = state.is_some_and(CompareState::is_past);
    let now = state.map(CompareState::shown_mode);
    [
        (Mode::Findings, "tab-findings"),
        (Mode::Variants, "tab-variants"),
        (Mode::Family, "compare-family"),
    ]
    .map(|(m, key)| {
        let enabled = ready && !(past && m == Mode::Family);
        (m, key, enabled, ready && now == Some(m))
    })
}

/// Filter zum gezeigten Inhalt.
pub(crate) fn filters(app: &App, ui: &mut Ui, tr: Tr) -> Option<Change> {
    let o = app.opened.as_ref()?;
    let state = &o.compare;
    let mode = state.shown_mode();
    if mode == Mode::Findings {
        let mut only = !state.all_findings;
        let ready = state.other.is_some();
        let mut changed = false;
        crate::ribbon::choices(ui, |ui| {
            let text = tr.t("compare-differences");
            let r = ui.add_enabled(ready, egui::Checkbox::new(&mut only, text));
            changed = r.changed();
        });
        return changed.then_some(Change::OnlyDifferences(only));
    }
    let has = |v: &VariantsState| Some(Has::of(v.list()?.0));
    let second = || has(&state.other.as_ref()?.variants);
    // In einer Familie zählen die Angaben beim Kind.
    let has = match mode {
        Mode::Family => has(&o.variants),
        _ => has(&o.variants).and_then(|a| Some(a.and(second()?))),
    };
    variants::filters(ui, tr, has, &state.filter).map(Change::Filter)
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let (samples, states) = others(app, tr);
    let Some(o) = &mut app.opened else { return };
    let find = |x: &Option<Box<Opened>>| {
        let dir = &x.as_ref()?.dir;
        samples.iter().find(|x| x.dir == *dir).cloned()
    };
    let (second, third) = (find(&o.compare.other), find(&o.compare.family.parent));
    let past = o.compare.is_past();
    let Some(b) = second else {
        w::title(ui, &tr.t("tab-compare"), "");
        let mut chosen = None;
        if samples.is_empty() {
            w::muted(ui, &tr.t("compare-none"));
        } else {
            w::muted(ui, &tr.t("compare-text"));
            ui.add_space(6.0);
            ScrollArea::vertical()
                .id_salt("vergleich-auswahl")
                .show(ui, |ui| {
                    w::page_keys(ui);
                    ui.set_max_width(ui.available_width().min(780.0));
                    for (i, x) in samples.iter().enumerate() {
                        if i == states && states > 0 {
                            ui.add_space(8.0);
                        }
                        if crate::file::sample_tile(ui, tr, x, &x.name).clicked() {
                            chosen = Some(x.dir.clone());
                        }
                    }
                });
        }
        if let Some(dir) = chosen {
            change(app, Change::Other(dir));
        }
        return;
    };
    let mode = o.compare.shown_mode();
    let mut names = vec![&*s.name, &*b.name];
    if mode == Mode::Family {
        names.extend(third.as_ref().map(|x| &*x.name));
    }
    w::title(ui, &tr.t("tab-compare"), &names.join(" · "));
    let jump = match mode {
        Mode::Findings => {
            let now = tr.t("history-now");
            let first = if past { &now } else { &s.name };
            findings_view(ui, tr, o, s, [first, &b.name], past);
            None
        }
        Mode::Variants => variants_view(ui, tr, o, s, &b, past),
        Mode::Family => {
            if let Some(c) = third {
                family_view(ui, tr, o, [s, &b, &c])
            } else {
                let args = [("child", &*s.name), ("name", &*b.name)];
                w::muted(ui, &tr.f("family-text", &args));
                None
            }
        }
    };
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
            let alike = g.map_or(Alike::Different, |g| f.alike(g));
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

/// Lesbare Berichte desselben Schritts auf beiden Seiten.
fn twins<'a>(
    a: &'a [Loaded],
    b: &'a [Loaded],
) -> impl Iterator<Item = (&'a str, &'a Part, &'a Part)> {
    a.iter().filter_map(|x| {
        let y = b.iter().find(|y| y.step == x.step)?;
        Some((&*x.step, x.part.as_ref().ok()?, y.part.as_ref().ok()?))
    })
}

/// Zeitpunkt eines früheren Stands: `24.12.2026, 11:24 UTC`.
pub(crate) fn state_name(tr: Tr, s: &Sample) -> String {
    let run = s.run.as_ref();
    let time = run.and_then(|r| r.finished.as_deref().or(r.started.as_deref()));
    let time = moment(tr, time.unwrap_or_default());
    tr.f("history-state", &[("time", &*time)])
}

/// Warum neu gerechnet wurde.
fn causes(ui: &mut Ui, tr: Tr, now: &Part, before: &Part) {
    let all = history::causes(before, now);
    if all.is_empty() {
        w::small(ui, &tr.t("history-input"));
    }
    for c in &all {
        let (key, (name, from, to)) = match c {
            Cause::Program(n, a, b) | Cause::Data(n, a, b) => ("history-version", (n, a, b)),
            Cause::Build(n, a, b) => ("history-build", (n, a, b)),
        };
        let args = [("name", &**name), ("from", &**from), ("to", &**to)];
        w::small(ui, &tr.f(key, &args));
    }
}

fn findings_view(ui: &mut Ui, tr: Tr, o: &mut Opened, s: &Sample, names: [&str; 2], past: bool) {
    let c = &mut o.compare;
    let Some(other) = &c.other else { return };
    let tools: Vec<(String, &Part, &Part, Vec<Line>)> = twins(&o.parts, &other.parts)
        .map(|(id, a, b)| {
            let step = s.run.as_ref().and_then(|r| r.step(id));
            let name = step.map_or_else(|| id.to_string(), |x| step_name(tr, x));
            (name, a, b, lines(&a.findings, &b.findings))
        })
        .collect();
    if tools.is_empty() {
        w::muted(ui, &tr.t("compare-nothing"));
        return;
    }
    let count = |k: Alike| {
        let all = tools.iter().flat_map(|t| &t.3);
        all.filter(|l| l.alike == k).count().to_string()
    };
    {
        let args = [
            ("different", &*count(Alike::Different)),
            ("numbers", &*count(Alike::Numbers)),
            ("same", &*count(Alike::Same)),
        ];
        w::small(ui, &tr.f("compare-count", &args));
    }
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
                w::page_keys(ui);
                let mut any = false;
                for (name, pa, pb, lines) in &tools {
                    let visible = |l: &&Line| all || l.alike != Alike::Same;
                    let changed = lines.iter().any(|l| visible(&l));
                    // Beim früheren Stand zählt auch, dass ein neuer Lauf nichts geändert hat.
                    if !changed && !past {
                        continue;
                    }
                    any = true;
                    w::heading(ui, name);
                    if past {
                        causes(ui, tr, pa, pb);
                        ui.add_space(4.0);
                    }
                    if !changed {
                        w::muted(ui, &tr.t("compare-same"));
                    }
                    for l in lines.iter().filter(visible) {
                        let ink = match l.alike {
                            Alike::Different => p.text,
                            _ => p.muted,
                        };
                        let sides = [(l.a, pa), (l.b, pb)];
                        let back = ui.painter().add(egui::Shape::Noop);
                        let r = ui.columns(2, |cols| {
                            for (ui, (f, part)) in cols.iter_mut().zip(sides) {
                                let Some(f) = f else {
                                    w::muted(ui, &tr.t("compare-missing"));
                                    continue;
                                };
                                let text = RichText::new(part.text(&f.text, tr.0));
                                ui.horizontal_top(|ui| {
                                    let name = certainty_name(tr, f.certainty);
                                    w::certainty(ui, f.certainty, &name);
                                    ui.vertical(|ui| {
                                        let text = text.color(color(ink));
                                        ui.add(egui::Label::new(text).wrap());
                                        // Wie auf den Befundkarten: was sicher ist, sagt der Ring.
                                        if f.certainty != Certainty::Certain {
                                            w::small(ui, &name);
                                        }
                                    });
                                });
                            }
                            cols[0].min_rect().union(cols[1].min_rect())
                        });
                        if l.alike == Alike::Different {
                            // Hinterlegt wie eine markierte Stelle im Text.
                            let area = r.expand2(vec2(6.0, 3.0));
                            let round = pj_design::RADIUS_CONTROL;
                            let shape = egui::Shape::rect_filled(area, round, color(p.accent_soft));
                            ui.painter().set(back, shape);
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

/// Warnt, wenn die Proben mit verschiedenen Versionen annotiert sind.
fn versions(ui: &mut Ui, tr: Tr, samples: &[&Sample]) {
    let version = |s: &Sample| Some(s.run.as_ref()?.step("anno")?.version.clone());
    if samples.windows(2).any(|x| version(x[0]) != version(x[1])) {
        w::banner(ui, Tone::Warn, |ui| ui.label(tr.t("compare-versions")));
    }
}

/// Dieselbe Variante mit anderer Aussage. ClinVar und die Wirkung hängen von der Annotation ab
/// und zählen deshalb nur zwischen zwei Ständen einer Probe.
fn differs(x: &Variant, y: &Variant, past: bool) -> bool {
    let key = variants::clinvar_key;
    x.homozygous != y.homozygous || past && (key(x) != key(y) || x.impact != y.impact)
}

/// Was an einer Variante im früheren Stand anders war.
fn before(tr: Tr, now: &Variant, old: &Variant) -> String {
    let mut all = Vec::new();
    if now.homozygous != old.homozygous {
        all.push(variants::zygosity(tr, old));
    }
    if now.impact != old.impact {
        all.push(variants::consequence(tr, &old.consequence));
    }
    match (variants::clinvar_key(now), variants::clinvar_key(old)) {
        (a, b) if a == b => {}
        (_, Some(key)) => all.push(format!("ClinVar: {}", tr.t(key))),
        (_, None) => all.push(tr.t("history-no-clinvar")),
    }
    if all.is_empty() {
        all.push(tr.t("history-unchanged"));
    }
    all.join(", ")
}

fn variants_view(
    ui: &mut Ui,
    tr: Tr,
    o: &mut Opened,
    first: &Sample,
    second: &Sample,
    past: bool,
) -> Option<Region> {
    let c = &mut o.compare;
    let other = c.other.as_mut()?;
    if past && variants::annotated(second).is_none() {
        w::muted(ui, &tr.t("history-no-variants"));
        return None;
    }
    // Beide zugleich lesen; angezeigt wird, was noch fehlt.
    let a = variants::ready(ui, tr, &mut o.variants, first);
    let b = variants::ready(ui, tr, &mut other.variants, second);
    if !a || !b {
        return None;
    }
    let ((a, done_a), (b, done_b)) = (o.variants.list()?, other.variants.list()?);
    let stamp = vec![done_a.clone(), done_b.clone()];
    if c.pairs.as_ref().is_none_or(|p| p.0 != stamp) {
        c.pairs = Some((stamp, pairs(a, b)));
        c.shown = None;
        c.picked = None;
    }
    let list = &c.pairs.as_ref()?.1;
    if past {
        let anno = twins(&o.parts, &other.parts).find(|x| x.0 == "anno");
        if let Some((_, now, before)) = anno {
            causes(ui, tr, now, before);
        }
    } else {
        versions(ui, tr, &[first, second]);
    }
    let only = |s: &Sample| tr.f("compare-only", &[("name", &s.name)]);
    let (left, right) = if past {
        (tr.t("history-new"), tr.t("history-gone"))
    } else {
        (only(first), only(second))
    };
    ui.horizontal_wrapped(|ui| {
        for (side, text) in [
            (Side::Differences, tr.t("compare-any")),
            (Side::First, left),
            (Side::Second, right),
            (Side::Both, tr.t("compare-both")),
        ] {
            ui.radio_value(&mut c.side, side, text);
        }
    });
    variants::search(ui, tr, Has::of(a).and(Has::of(b)), &mut c.filter);
    let known = c.shown.as_ref();
    if known.is_none_or(|(side, f, _)| *side != c.side || *f != c.filter) {
        let wanted = variants::wanted(&c.filter, a.has_frequency && b.has_frequency);
        let mut shown = Shown::default();
        for (n, pair) in list.iter().enumerate() {
            let (count, seen, fits) = match *pair {
                Pair::Both(i, j) => {
                    let (x, y) = (&a.list[i], &b.list[j]);
                    let changed = differs(x, y, past);
                    shown.changed += usize::from(changed && (wanted(x) || wanted(y)));
                    let fits = c.side == Side::Both || c.side == Side::Differences && changed;
                    (&mut shown.both, wanted(x) || wanted(y), fits)
                }
                Pair::First(i) if past && !a.list[i].has_effect() => {
                    let fits = c.side == Side::Differences;
                    (&mut shown.listed, wanted(&a.list[i]), fits)
                }
                Pair::Second(i) if past && !b.list[i].has_effect() => {
                    let fits = c.side == Side::Differences;
                    (&mut shown.listed, wanted(&b.list[i]), fits)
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
        ("changed", &*tr.count(shown.changed as u64)),
        ("listed", &*tr.count(shown.listed as u64)),
        ("both", &*tr.count(shown.both as u64)),
        ("a", &*tr.count(shown.first as u64)),
        ("b", &*tr.count(shown.second as u64)),
        ("first", &first.name),
        ("second", &second.name),
    ];
    if past {
        w::small(ui, &tr.f("history-variants", &args));
        let columns = [
            (tr.t("variant-genotype"), 0.13),
            (tr.t("history-before"), 0.20),
        ];
        let copies = |v: &Variant| Cell::copies(tr, v);
        let absent = |v: &Variant| {
            Cell::text(tr.t(if v.has_effect() {
                "compare-not-found"
            } else {
                "history-no-clinvar"
            }))
        };
        return variants::table(
            ui,
            tr,
            &columns,
            &shown.list,
            &mut c.picked,
            |n| match list[n] {
                Pair::Both(i, j) => {
                    let (x, y) = (&a.list[i], &b.list[j]);
                    (x, vec![copies(x), Cell::text(before(tr, x, y))])
                }
                Pair::First(i) => {
                    let x = &a.list[i];
                    (x, vec![copies(x), absent(x)])
                }
                Pair::Second(i) => {
                    let y = &b.list[i];
                    (y, vec![absent(y), copies(y)])
                }
            },
        );
    }
    let count = tr.f("compare-variants", &args);
    w::small(ui, &format!("{count} {}", tr.t("compare-caution")));
    let weak = shown.list.iter().any(|n| match list[*n] {
        Pair::Both(i, j) => variants::weak(&a.list[i]) || variants::weak(&b.list[j]),
        Pair::First(i) => variants::weak(&a.list[i]),
        Pair::Second(i) => variants::weak(&b.list[i]),
    });
    if weak {
        variants::legend(ui, tr);
    }
    let columns = [(first.name.clone(), 0.13), (second.name.clone(), 0.13)];
    variants::table(ui, tr, &columns, &shown.list, &mut c.picked, |n| {
        let copies = |v: &Variant| Cell::copies(tr, v);
        let none = || Cell::text(tr.t("compare-not-found"));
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

/// Ab diesem Anteil von Varianten, die bei keinem Elternteil stehen, warnt die Ansicht: dann ist
/// eher eine Probe vertauscht. Messung: docs/handbuch/verfahren/varianten-in-der-app.md.
const STRANGER: f64 = 0.06;

/// Varianten des Kindes `samples[0]` mit ihrer Herkunft von den Eltern `samples[1]` und `[2]`.
fn family_view(ui: &mut Ui, tr: Tr, o: &mut Opened, samples: [&Sample; 3]) -> Option<Region> {
    let [child, first, second] = samples;
    let f = &mut o.compare.family;
    let (one, two) = (o.compare.other.as_mut()?, f.parent.as_mut()?);
    let ready = [
        variants::ready(ui, tr, &mut o.variants, child),
        variants::ready(ui, tr, &mut one.variants, first),
        variants::ready(ui, tr, &mut two.variants, second),
    ];
    if ready.contains(&false) {
        return None;
    }
    let (c, done) = o.variants.list()?;
    let (a, done_a) = one.variants.list()?;
    let (b, done_b) = two.variants.list()?;
    let stamp = vec![done.clone(), done_a.clone(), done_b.clone()];
    if f.origins.as_ref().is_none_or(|x| x.0 != stamp) {
        f.origins = Some((stamp, family(c, a, b)));
        f.shown = None;
        f.picked = None;
    }
    let origins = &f.origins.as_ref()?.1;
    versions(ui, tr, &samples);
    let strange = origins.iter().filter(|x| x.origin == Origin::Neither);
    let strange = strange.count() as f64 / origins.len().max(1) as f64;
    if strange > STRANGER {
        let share = tr.number(strange * 100.0, 0);
        let text = tr.f("family-stranger", &[("share", &*share)]);
        w::banner(ui, Tone::Warn, |ui| ui.label(text));
    }
    ui.horizontal_wrapped(|ui| {
        let from = |s: &Sample| tr.f("family-from", &[("name", &s.name)]);
        for (value, text, hint) in [
            (Group::All, tr.t("family-all"), ""),
            (
                Group::Neither,
                tr.t("family-neither"),
                "family-neither-hint",
            ),
            (Group::First, from(first), ""),
            (Group::Second, from(second), ""),
            (Group::BothCopies, tr.t("family-both"), "family-both-hint"),
            (
                Group::Conflict,
                tr.t("family-conflict"),
                "family-conflict-hint",
            ),
        ] {
            let r = ui.radio_value(&mut f.from, value, text);
            if !hint.is_empty() {
                r.on_hover_text(tr.t(hint));
            }
        }
    });
    let filter = &mut o.compare.filter;
    variants::search(ui, tr, Has::of(c), filter);
    let known = f.shown.as_ref();
    if known.is_none_or(|(from, x, _)| *from != f.from || x != filter) {
        let wanted = variants::wanted(filter, c.has_frequency);
        let mut list: Vec<usize> = (0..c.list.len()).filter(|&i| wanted(&c.list[i])).collect();
        match f.from {
            Group::All => {}
            Group::Neither => list.retain(|&i| origins[i].origin == Origin::Neither),
            Group::First => list.retain(|&i| origins[i].origin == Origin::First),
            Group::Second => list.retain(|&i| origins[i].origin == Origin::Second),
            Group::BothCopies => list = both_copies(c, origins, &list),
            Group::Conflict => list.retain(|&i| origins[i].conflict),
        }
        f.shown = Some((f.from, filter.clone(), list));
    }
    let shown = &f.shown.as_ref()?.2;
    let count = tr.f("family-count", &[("shown", &*tr.count(shown.len() as u64))]);
    w::small(ui, &format!("{count} {}", tr.t("compare-caution")));
    let weak = |i: &usize| {
        let [x, y] = origins[*i].parents;
        let of = |v: &genome_engine::variants::Variants, at: Option<usize>| {
            at.is_some_and(|j| variants::weak(&v.list[j]))
        };
        variants::weak(&c.list[*i]) || of(a, x) || of(b, y)
    };
    if shown.iter().any(weak) {
        variants::legend(ui, tr);
    }
    let columns = samples.map(|s| (s.name.clone(), 0.13));
    variants::table(ui, tr, &columns, shown, &mut f.picked, |i| {
        let v = &c.list[i];
        let copies = |parent: &genome_engine::variants::Variants, at: Option<usize>| match at {
            Some(j) => Cell::copies(tr, &parent.list[j]),
            None => Cell::text(tr.t("compare-not-found")),
        };
        let [x, y] = origins[i].parents;
        (v, vec![Cell::copies(tr, v), copies(a, x), copies(b, y)])
    })
}
