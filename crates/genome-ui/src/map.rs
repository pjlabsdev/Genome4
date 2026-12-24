//! Genom-Karte: Chromosomen, Gene, Abdeckung, einzelne Lesungen auf einer zoombaren Fläche.
//!
//! Gelesen wird die BAM in einem eigenen Faden. Beim Verschieben gilt immer nur die letzte
//! Anfrage; eine ältere bricht ab.

use crate::app::App;
use crate::format::Tr;
use crate::report::certainty_name;
use crate::sample::{Loaded, Opened, Tab};
use crate::theme::{color, mono, palette, sans};
use crate::variants::{self, VariantsState};
use crate::widgets as w;
use eframe::egui::{
    self, Align2, Color32, CornerRadius, Mesh, Painter, Rect, Response, Sense, Shape, Stroke, Ui,
    pos2, vec2,
};
use genome_engine::genes::{Gene, Genome, Hit, Region, thousands};
use genome_engine::library::Sample;
use genome_engine::reads::{
    Detail, INDEX_WINDOW, MAX_DEPTH_SPAN, MAX_READ_SPAN, Piece, ReadsError, Source, base_index,
};
use genome_engine::report::{Certainty, Finding};
use genome_engine::variants::{Class, Impact, Variant};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, Sender, channel};

const BASES: [&str; 5] = ["A", "C", "G", "T", "N"];
/// Näher heran als 40 Basen auf der ganzen Breite hilft niemandem.
pub(crate) const MIN_SPAN: f64 = 40.0;

/// Sichtbarer Ausschnitt; gebrochene Stellen, damit der Zoom nicht springt.
#[derive(Clone, Copy, Debug, PartialEq)]
struct View {
    contig: usize,
    start: f64,
    end: f64,
}

impl View {
    fn of(r: Region) -> View {
        View {
            contig: r.contig,
            start: f64::from(r.start),
            end: f64::from(r.end) + 1.0,
        }
    }

    fn span(&self) -> f64 {
        self.end - self.start
    }

    /// Hält den Ausschnitt im Chromosom.
    fn clamp(mut self, length: u32) -> View {
        let max = f64::from(length);
        let span = self.span().clamp(MIN_SPAN.min(max), max);
        let mid = (self.start + self.end) / 2.0;
        self.start = (mid - span / 2.0).clamp(1.0, max + 1.0 - span);
        self.end = self.start + span;
        self
    }

    fn zoom(self, factor: f64, at: f64, length: u32) -> View {
        let max = f64::from(length);
        let span = (self.span() * factor).clamp(MIN_SPAN.min(max), max);
        let k = (at - self.start) / self.span();
        let start = at - k * span;
        View {
            start,
            end: start + span,
            ..self
        }
        .clamp(length)
    }

    fn region(&self, length: u32) -> Region {
        let start = (self.start.floor().max(1.0) as u32).min(length);
        Region {
            contig: self.contig,
            start,
            end: ((self.end.ceil() - 1.0) as u32).clamp(start, length),
        }
    }
}

enum Request {
    Detail(Region, u64),
    Profile(usize),
}

enum Answer {
    Failed(ReadsError),
    Detail(Box<Prepared>),
    Profile(usize, Vec<f32>),
}

/// Ausschnitt mit den Abweichungen je Stelle, fertig zum Zeichnen.
struct Prepared {
    detail: Detail,
    /// Stelle, Base, Anzahl; nach Stelle sortiert. Nur gezählte Lesungen.
    variants: Vec<(u32, [u32; 5])>,
}

fn prepare(detail: Detail) -> Prepared {
    let mut at: HashMap<u32, [u32; 5]> = HashMap::new();
    for r in detail.reads.iter().filter(|r| !r.duplicate) {
        for &(pos, base) in &r.mismatches {
            at.entry(pos).or_default()[base_index(base)] += 1;
        }
    }
    let mut variants: Vec<_> = at.into_iter().collect();
    variants.sort_unstable_by_key(|v| v.0);
    Prepared { detail, variants }
}

struct Reader {
    bam: PathBuf,
    tx: Sender<Request>,
    rx: Receiver<Answer>,
    latest: Arc<AtomicU64>,
    asked: Option<Region>,
    detail: Option<Box<Prepared>>,
    profiles: HashMap<usize, Option<Vec<f32>>>,
    error: Option<ReadsError>,
}

impl Reader {
    fn new(bam: PathBuf, ctx: egui::Context) -> Reader {
        let (tx, requests) = channel();
        let (answers, rx) = channel();
        let latest = Arc::new(AtomicU64::new(0));
        let (path, newest) = (bam.clone(), latest.clone());
        std::thread::spawn(move || serve(&path, &requests, &answers, &newest, &ctx));
        Reader {
            bam,
            tx,
            rx,
            latest,
            asked: None,
            detail: None,
            profiles: HashMap::new(),
            error: None,
        }
    }

    fn receive(&mut self) {
        while let Ok(a) = self.rx.try_recv() {
            match a {
                Answer::Failed(e) => self.error = Some(e),
                Answer::Detail(d) => self.detail = Some(d),
                Answer::Profile(c, p) => {
                    self.profiles.insert(c, Some(p));
                }
            }
        }
    }

    /// Fragt nach, was der Ausschnitt braucht und noch nicht da oder unterwegs ist.
    fn want(&mut self, seen: Region, length: u32) {
        let span = seen.end - seen.start + 1;
        if span > MAX_DEPTH_SPAN {
            if let std::collections::hash_map::Entry::Vacant(e) = self.profiles.entry(seen.contig) {
                e.insert(None);
                let _ = self.tx.send(Request::Profile(seen.contig));
            }
            return;
        }
        let limit = if span <= MAX_READ_SPAN {
            MAX_READ_SPAN
        } else {
            MAX_DEPTH_SPAN
        };
        let covers = |r: &Region| {
            let size = r.end - r.start + 1;
            r.contig == seen.contig
                && r.start <= seen.start
                && r.end >= seen.end
                && (span > MAX_READ_SPAN || size <= MAX_READ_SPAN)
        };
        if self.asked.as_ref().is_some_and(covers) {
            return;
        }
        // Etwas Rand auf beiden Seiten, damit kleines Verschieben nichts nachlädt.
        let pad = ((limit - span) / 2).min(span.max(2_000));
        let region = Region {
            contig: seen.contig,
            start: seen.start.saturating_sub(pad).max(1),
            end: (seen.end + pad).min(length),
        };
        self.asked = Some(region);
        let n = self.latest.fetch_add(1, Ordering::Relaxed) + 1;
        let _ = self.tx.send(Request::Detail(region, n));
    }

    fn shown(&self, seen: Region) -> Option<&Prepared> {
        self.detail.as_deref().filter(|p| {
            let r = p.detail.region;
            r.contig == seen.contig && r.start <= seen.end && r.end >= seen.start
        })
    }
}

fn serve(
    path: &Path,
    requests: &Receiver<Request>,
    answers: &Sender<Answer>,
    newest: &AtomicU64,
    ctx: &egui::Context,
) {
    let mut source = match Source::open(path) {
        Ok(s) => s,
        Err(e) => {
            let _ = answers.send(Answer::Failed(e));
            ctx.request_repaint();
            return;
        }
    };
    while let Ok(r) = requests.recv() {
        let answer = match r {
            Request::Profile(c) => Answer::Profile(c, source.profile(c)),
            Request::Detail(region, n) => {
                let old = || newest.load(Ordering::Relaxed) != n;
                if old() {
                    continue;
                }
                match source.detail(region, &old) {
                    Ok(Some(d)) => Answer::Detail(Box::new(prepare(d))),
                    Ok(None) => continue,
                    Err(e) => Answer::Failed(e),
                }
            }
        };
        if answers.send(answer).is_err() {
            return;
        }
        ctx.request_repaint();
    }
}

#[derive(Default)]
pub(crate) struct MapState {
    /// `None`: alle Chromosomen.
    view: Option<View>,
    /// Frühere Ausschnitte, für „Zurück“.
    before: Vec<Option<View>>,
    reader: Option<Reader>,
    query: String,
    not_found: bool,
    /// Oberste Zeile der Lesungen.
    scroll: f32,
}

impl MapState {
    pub fn search(&mut self, text: &str) {
        let g = Genome::grch38();
        match g.search(text, 1).first() {
            Some(Hit::Gene(i)) => self.go(g.genes[*i].region()),
            Some(Hit::Region(r)) => self.go(*r),
            None => self.not_found = true,
        }
    }

    pub fn go(&mut self, r: Region) {
        let g = Genome::grch38();
        let length = g.contigs[r.contig].length;
        // Etwas Umgebung, damit der Anfang und das Ende eines Gens zu sehen sind.
        let pad = f64::from(r.end - r.start) * 0.08 + 20.0;
        let mut v = View::of(r);
        if r.end - r.start + 1 < length {
            v.start -= pad;
            v.end += pad;
        }
        self.show(Some(v.clamp(length)));
    }

    fn show(&mut self, v: Option<View>) {
        if v != self.view {
            self.before.push(self.view);
            // Mehr Schritte zurück geht niemand.
            if self.before.len() > 50 {
                self.before.remove(0);
            }
        }
        self.view = v;
        self.scroll = 0.0;
        self.not_found = false;
    }

    /// Alle Chromosomen.
    pub fn whole(&mut self) {
        self.show(None);
    }

    pub fn can_go_back(&self) -> bool {
        !self.before.is_empty()
    }

    pub fn back(&mut self) {
        if let Some(v) = self.before.pop() {
            self.view = v;
            self.scroll = 0.0;
        }
    }

    /// Breite des Ausschnitts und des Chromosoms; `None`, solange alle Chromosomen zu sehen sind.
    pub fn span(&self) -> Option<(f64, f64)> {
        let v = self.view?;
        let length = Genome::grch38().contigs[v.contig].length;
        Some((v.span(), f64::from(length)))
    }

    pub fn region(&self) -> Option<Region> {
        let v = self.view?;
        Some(v.region(Genome::grch38().contigs[v.contig].length))
    }

    /// Ändert die Breite um die Mitte des Ausschnitts.
    pub fn set_span(&mut self, bases: f64) {
        if let Some((now, _)) = self.span() {
            self.zoom_by(bases / now);
        }
    }

    pub fn zoom_by(&mut self, factor: f64) {
        if let Some(v) = self.view {
            let length = Genome::grch38().contigs[v.contig].length;
            self.view = Some(v.zoom(factor, (v.start + v.end) / 2.0, length));
        }
    }
}

/// Gen, um das es in einem Befund geht. Die Kennung nennt es (`kir-KIR2DL1`, `hla-A`); bei
/// Werkzeugen für ein einziges Gen steht es fest.
pub(crate) fn gene_of(tool: &str, finding: &Finding) -> Option<&'static Gene> {
    let g = Genome::grch38();
    if tool.starts_with("apoe") {
        return g.gene("APOE");
    }
    if tool.starts_with("lpa") {
        return g.gene("LPA");
    }
    if tool.starts_with("hla") {
        return g.gene(&format!("HLA-{}", finding.id.strip_prefix("hla-")?));
    }
    finding
        .id
        .split(|c: char| !c.is_ascii_alphanumeric())
        // Kleingeschriebenes wie `set` ist ein Wort, kein Gen.
        .filter(|t| t.len() >= 3 && t.chars().any(|c| c.is_ascii_uppercase()))
        .find_map(|t| g.gene(t))
}

/// Befunde eines Werkzeugs, die nahe beieinander liegen, als ein Punkt.
struct Spot {
    region: Region,
    step: String,
    names: Vec<String>,
    /// Gene, zu denen die Befunde gehören, jedes einmal.
    genes: Vec<String>,
    /// Die schwächste Angabe: ein Punkt verspricht nie mehr als sein unsicherster Befund.
    certainty: Certainty,
}

fn spots(parts: &[Loaded], tr: Tr) -> Vec<Spot> {
    let rank = |c: Certainty| match c {
        Certainty::None => 0,
        Certainty::Partial => 1,
        Certainty::Unstated => 2,
        Certainty::Certain => 3,
    };
    let mut out: Vec<Spot> = Vec::new();
    for l in parts {
        let Ok(part) = &l.part else { continue };
        for f in &part.findings {
            let Some(gene) = gene_of(&part.tool, f) else {
                continue;
            };
            let r = gene.region();
            let text = part.text(&f.text, tr.0);
            let near = out.iter_mut().find(|s| {
                s.step == l.step
                    && s.region.contig == r.contig
                    && r.start < s.region.end.saturating_add(4_000_000)
                    && s.region.start < r.end.saturating_add(4_000_000)
            });
            match near {
                Some(s) => {
                    s.region.start = s.region.start.min(r.start);
                    s.region.end = s.region.end.max(r.end);
                    s.names.push(text);
                    if !s.genes.contains(&gene.name) {
                        s.genes.push(gene.name.clone());
                    }
                    if rank(f.certainty) < rank(s.certainty) {
                        s.certainty = f.certainty;
                    }
                }
                None => out.push(Spot {
                    region: r,
                    step: l.step.clone(),
                    names: vec![text],
                    genes: vec![gene.name.clone()],
                    certainty: f.certainty,
                }),
            }
        }
    }
    out
}

pub(crate) fn show(app: &mut App, ui: &mut Ui, tr: Tr, s: &Sample) {
    let Some(o) = &mut app.opened else { return };
    let assembly = s.run.as_ref().and_then(|r| r.assembly.as_deref());
    if let Some(a) = assembly.filter(|a| *a != "GRCh38") {
        w::muted(ui, &tr.f("map-assembly", &[("assembly", a)]));
        return;
    }
    // Die BAM entsteht vielleicht erst während des Laufs.
    let bam = s.bam();
    if o.map.reader.as_ref().map(|r| &r.bam) != bam.as_ref() {
        o.map.reader = bam.map(|b| Reader::new(b, ui.ctx().clone()));
    }
    if let Some(r) = &mut o.map.reader {
        r.receive();
    }
    toolbar(o, ui, tr);
    if let Some(e) = o.map.reader.as_ref().and_then(|r| r.error.as_ref()) {
        let text = match e {
            ReadsError::NoIndex(_) => tr.t("map-no-index"),
            ReadsError::OtherAssembly(_) => tr.t("map-other"),
            ReadsError::Io(e) => tr.f("map-read-error", &[("error", &e.to_string())]),
        };
        w::small(ui, &text);
    }
    match o.map.view {
        None => w::sheet(ui, |ui| all_chromosomes(o, ui, tr)),
        Some(v) => region(o, ui, tr, v, s),
    }
}

/// Überschrift mit Stelle, Bande und Breite; rechts das Suchfeld.
fn toolbar(o: &mut Opened, ui: &mut Ui, tr: Tr) {
    let g = Genome::grch38();
    ui.horizontal(|ui| {
        ui.set_min_height(30.0);
        let c = color(palette(ui).muted);
        let (title, note) = match (o.map.view, o.map.region()) {
            (Some(v), Some(r)) => {
                if w::secondary(ui, &tr.t("map-whole")).clicked() {
                    o.map.whole();
                }
                let band = g.band_at(v.contig, r.start / 2 + r.end / 2);
                let band = band.filter(|_| v.span() < 3e6).map_or(String::new(), |b| {
                    format!("{}{}, ", &g.contigs[v.contig].name[3..], b.name)
                });
                (
                    g.label(r),
                    format!("{band}{}", tr.width(f64::from(r.end - r.start + 1))),
                )
            }
            _ => (tr.t("tab-map"), tr.t("map-genome")),
        };
        ui.label(egui::RichText::new(title).font(sans(18.0)));
        let note = if o.map.not_found {
            tr.t("map-not-found")
        } else {
            note
        };
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let r = ui.add(
                egui::TextEdit::singleline(&mut o.map.query)
                    .hint_text(tr.t("map-search"))
                    .margin(egui::Margin::symmetric(8, 5))
                    .desired_width(200.0_f32.min(ui.available_width() * 0.5)),
            );
            let r = r.accessible_name(tr.t("map-search"));
            if r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                let text = o.map.query.clone();
                o.map.search(&text);
            }
            if r.changed() {
                o.map.not_found = false;
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                ui.add(egui::Label::new(egui::RichText::new(note).color(c)).truncate());
            });
        });
    });
}

/// Chromosom als ruhiger Streifen mit Banden. Die Enden sind rund, das Zentromer ist schmal.
fn ideogram(ui: &Ui, q: &Painter, rect: Rect, contig: usize, ground: Color32) {
    let p = palette(ui);
    let c = &Genome::grch38().contigs[contig];
    let x = |b: u32| rect.left() + b as f32 / c.length as f32 * rect.width();
    let round = CornerRadius::same((rect.height() / 2.0).min(6.0) as u8);
    q.rect_filled(rect, round, color(p.line));
    for b in &c.bands {
        let r = Rect::from_min_max(pos2(x(b.start), rect.top()), pos2(x(b.end), rect.bottom()));
        if b.centromere {
            // Einschnürung: oben und unten ein Dreieck in Hintergrundfarbe.
            q.rect_filled(r, 0, ground);
            let mid = r.shrink2(vec2(0.0, r.height() * 0.3));
            q.rect_filled(mid, 0, color(p.muted));
        } else if let Some(stain) = b.stain.filter(|s| *s > 0) {
            let k = 0.12 + f32::from(stain) / 100.0 * 0.42;
            q.rect_filled(
                r.shrink2(vec2(0.0, 1.0)),
                0,
                color(p.muted).gamma_multiply(k),
            );
        }
    }
}

fn all_chromosomes(o: &mut Opened, ui: &mut Ui, tr: Tr) {
    let g = Genome::grch38();
    let p = palette(ui);
    let found = spots(&o.parts, tr);
    let rows = g.contigs.len() as f32;
    let height = ((ui.available_height() - 24.0) / rows).clamp(30.0, 34.0);
    let longest = g.contigs.iter().map(|c| c.length).max().unwrap_or(1) as f32;
    let mut go = None;
    let mut tool = None;
    egui::ScrollArea::vertical()
        .id_salt("chromosomen")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.spacing_mut().item_spacing.y = 0.0;
            let width = ui.available_width().min(1100.0);
            for (i, c) in g.contigs.iter().enumerate() {
                let (rect, r) = ui.allocate_exact_size(vec2(width, height), Sense::click());
                r.widget_info(|| {
                    egui::WidgetInfo::labeled(egui::accesskit::Role::Button, true, &c.name)
                });
                let q = ui.painter_at(rect.expand2(vec2(2.0, 0.0)));
                let strong = r.hovered() || r.has_focus();
                // Der Streifen liegt tiefer als die Mitte: Darüber stehen die Namen der Punkte.
                let middle = rect.top() + height * 0.65;
                q.text(
                    pos2(rect.left(), middle),
                    Align2::LEFT_CENTER,
                    &c.name[3..],
                    mono(13.0),
                    color(if strong { p.accent_text } else { p.text }),
                );
                let area = Rect::from_min_max(pos2(rect.left() + 40.0, rect.top()), rect.max);
                let w = (c.length as f32 / longest * area.width()).max(4.0);
                let strip = Rect::from_min_size(pos2(area.left(), middle - 5.0), vec2(w, 10.0));
                ideogram(ui, &q, strip, i, color(p.surface));
                if let Some(m) = r
                    .hover_pos()
                    .filter(|m| strip.expand2(vec2(0.0, 8.0)).contains(*m))
                {
                    let at = (m.x - strip.left()) / strip.width() * c.length as f32;
                    q.vline(m.x, rect.y_range(), Stroke::new(1.0, color(p.muted)));
                    let band = g.band_at(i, at as u32).map_or("", |b| b.name.as_str());
                    r.clone().on_hover_text_at_pointer(format!(
                        "{}{band}, {} Mb",
                        &c.name[3..],
                        tr.number(f64::from(at) / 1e6, 1)
                    ));
                }
                if r.clicked() {
                    go = Some(Region {
                        contig: i,
                        start: 1,
                        end: c.length,
                    });
                }
                // Punkte zuletzt: sie liegen über dem Streifen und nehmen den Klick.
                let mut here: Vec<&Spot> = found.iter().filter(|s| s.region.contig == i).collect();
                here.sort_by_key(|s| s.region.start);
                let place = |s: &Spot| {
                    let mid = (s.region.start / 2 + s.region.end / 2) as f32;
                    strip.left() + mid / c.length as f32 * strip.width()
                };
                let texts: Vec<_> = here
                    .iter()
                    .map(|s| q.layout_no_wrap(gene_label(s), sans(11.5), color(p.text)))
                    .collect();
                let dots: Vec<Dot> = here
                    .iter()
                    .zip(&texts)
                    .map(|(s, t)| Dot {
                        x: place(s),
                        width: t.size().x,
                        single: s.genes.len() == 1,
                    })
                    .collect();
                let room = (rect.left() + 25.0, rect.right());
                let names = name_places(&dots, room);
                for ((s, text), left) in here.iter().zip(texts).zip(names) {
                    let at = pos2(place(s), strip.center().y);
                    let hit =
                        Rect::from_center_size(pos2(at.x, rect.center().y), vec2(20.0, height));
                    let id = r.id.with(&s.step).with(s.region.start);
                    let dot = ui.interact(hit, id, Sense::click());
                    let name = s.names.join("\n");
                    dot.widget_info(|| {
                        egui::WidgetInfo::labeled(egui::accesskit::Role::Button, true, &name)
                    });
                    q.circle_filled(at, 8.5, color(p.surface));
                    w::paint_certainty(ui, &q, at, 6.0, s.certainty);
                    if dot.has_focus() || dot.hovered() {
                        q.circle_stroke(at, 9.0, Stroke::new(1.0, color(p.text)));
                    }
                    if let Some(left) = left {
                        q.galley(pos2(left, rect.top()), text, color(p.text));
                    }
                    let mut lines: Vec<&str> = s.names.iter().take(8).map(String::as_str).collect();
                    let more = tr.n("more-findings", s.names.len().saturating_sub(8));
                    if s.names.len() > 8 {
                        lines.push(&more);
                    }
                    let note = certainty_name(tr, s.certainty);
                    lines.push(&note);
                    if dot
                        .on_hover_cursor(egui::CursorIcon::PointingHand)
                        .on_hover_text(lines.join("\n"))
                        .clicked()
                    {
                        go = Some(s.region);
                        tool = Some(s.step.clone());
                    }
                }
            }
            w::small(ui, &tr.t("map-hint-all"));
        });
    if let Some(r) = go {
        o.map.go(r);
    }
    if tool.is_some() {
        o.tool = tool;
    }
}

/// Ein Gen heißt beim Namen. Mehrere heißen wie ihr Werkzeug, wenn sie dessen Namen tragen
/// (HLA, KIR), sonst nach dem ersten: „CYP2C19 +1“.
fn gene_label(s: &Spot) -> String {
    let family = s.step.to_uppercase();
    match &s.genes[..] {
        [one] => one.clone(),
        many if many.iter().all(|g| g.starts_with(&family)) => family,
        [first, others @ ..] => format!("{first} +{}", others.len()),
        [] => family,
    }
}

/// Punkt auf einem Chromosom mit der Breite seines Namens.
struct Dot {
    x: f32,
    width: f32,
    /// Trägt den Namen eines einzelnen Gens.
    single: bool,
}

/// Grenze der Suche in [`name_places`].
const STEPS: u32 = 5000;

/// Linke Kante des Namens zu jedem Punkt (von links nach rechts sortiert), `None` ohne Platz.
///
/// Ein Name steht rechts über seinem Punkt, sonst links, sonst mittig. Keiner deckt einen anderen
/// zu, ragt aus `room` oder steht seitlich über einem fremden Punkt. Fehlen muss dabei so wenig
/// wie möglich, am ehesten eine Gruppe. Bei sehr vielen Punkten gilt die beste Lösung, die in
/// [`STEPS`] Schritten zu finden ist, damit das Bild nicht stockt.
fn name_places(dots: &[Dot], room: (f32, f32)) -> Vec<Option<f32>> {
    fn search(
        dots: &[Dot],
        room: (f32, f32),
        cost: u32,
        now: &mut Vec<Option<f32>>,
        best: &mut (u32, Vec<Option<f32>>),
        steps: &mut u32,
    ) {
        if cost >= best.0 || *steps == 0 {
            return;
        }
        *steps -= 1;
        let Some(d) = dots.get(now.len()) else {
            *best = (cost, now.clone());
            return;
        };
        let sides = [
            (d.x + 13.0, 0),
            (d.x - 13.0 - d.width, 1),
            (d.x - d.width / 2.0, 2),
        ];
        for (left, price) in sides {
            let right = left + d.width;
            let own = left <= d.x && d.x <= right;
            let foreign = |o: &Dot| o.x != d.x && left <= o.x && o.x <= right;
            let covered = now
                .iter()
                .zip(dots)
                .any(|(l, o)| l.is_some_and(|l| left < l + o.width + 5.0 && l < right + 5.0));
            let outside = left < room.0 || right > room.1;
            if !outside && !covered && (own || !dots.iter().any(foreign)) {
                now.push(Some(left));
                search(dots, room, cost + price, now, best, steps);
                now.pop();
            }
        }
        now.push(None);
        search(
            dots,
            room,
            cost + if d.single { 100 } else { 60 },
            now,
            best,
            steps,
        );
        now.pop();
    }
    let mut best = (u32::MAX, Vec::new());
    let mut steps = STEPS;
    search(dots, room, 0, &mut Vec::new(), &mut best, &mut steps);
    best.1
}

/// Umrechnung zwischen Stelle und Bildpunkt.
struct Scale {
    view: View,
    left: f32,
    width: f32,
}

impl Scale {
    fn x(&self, pos: f64) -> f32 {
        self.left + ((pos - self.view.start) / self.view.span()) as f32 * self.width
    }

    fn pos(&self, x: f32) -> f64 {
        self.view.start + f64::from((x - self.left) / self.width) * self.view.span()
    }

    /// Bildpunkte je Base.
    fn per_base(&self) -> f32 {
        self.width / self.view.span() as f32
    }
}

fn region(o: &mut Opened, ui: &mut Ui, tr: Tr, v: View, sample: &Sample) {
    let g = Genome::grch38();
    let p = palette(ui);
    let length = g.contigs[v.contig].length;
    let seen = v.region(length);
    if let Some(r) = &mut o.map.reader {
        r.want(seen, length);
    }

    // Streifen des ganzen Chromosoms mit dem Fenster
    let (strip, sr) =
        ui.allocate_exact_size(vec2(ui.available_width(), 22.0), Sense::click_and_drag());
    let bar = strip.shrink2(vec2(2.0, 6.0));
    ideogram(ui, ui.painter(), bar, v.contig, color(p.paper));
    let at = |b: f64| bar.left() + (b / f64::from(length)) as f32 * bar.width();
    let window = Rect::from_min_max(
        pos2(at(v.start) - 1.0, strip.top() + 1.0),
        pos2(at(v.end).max(at(v.start) + 3.0) + 1.0, strip.bottom() - 1.0),
    );
    ui.painter().rect_stroke(
        window,
        CornerRadius::same(2),
        Stroke::new(1.5, color(p.text)),
        egui::StrokeKind::Middle,
    );
    let name = tr.f("map-strip", &[("name", &g.contigs[v.contig].name)]);
    sr.widget_info(|| egui::WidgetInfo::labeled(egui::accesskit::Role::ScrollBar, true, &name));
    if let Some(m) = sr.interact_pointer_pos() {
        let mid = f64::from((m.x - bar.left()) / bar.width()) * f64::from(length);
        let half = v.span() / 2.0;
        o.map.view = Some(
            View {
                start: mid - half,
                end: mid + half,
                ..v
            }
            .clamp(length),
        );
    }

    let area = vec2(
        ui.available_width(),
        (ui.available_height() - 22.0).max(200.0),
    );
    let (rect, r) = ui.allocate_exact_size(area, Sense::click_and_drag());
    let spoken = tr.f("map-spoken", &[("region", &g.label(seen))]);
    r.widget_info(|| egui::WidgetInfo::labeled(egui::accesskit::Role::Canvas, true, &spoken));
    let q = ui.painter_at(rect);
    q.rect_filled(
        rect,
        CornerRadius::same(pj_design::RADIUS_CARD),
        color(p.surface),
    );
    let inner = rect.shrink2(vec2(1.0, 0.0));
    let s = Scale {
        view: v,
        left: inner.left(),
        width: inner.width(),
    };
    let mut top = ruler(&q, p, &s, inner, seen, tr);
    top = genes(&q, p, &s, inner, top, seen);
    let marks_top = top + 16.0;
    if o.variants.poll(sample, ui.ctx()) && !o.variants.failed() {
        top = own_variants(ui, &q, p, &s, inner, top, seen, &mut o.variants, tr);
    }
    let data = o.map.reader.as_ref();
    let reads_top;
    match data {
        None => {
            q.text(
                pos2(inner.center().x, top + 40.0),
                Align2::CENTER_CENTER,
                tr.t("map-no-bam"),
                sans(14.0),
                color(p.muted),
            );
            reads_top = inner.bottom();
        }
        Some(d) => {
            let shown = d.shown(seen);
            top = depth(&q, p, &s, inner, top, seen, d, shown, tr);
            reads_top = top;
            if seen.end - seen.start < MAX_READ_SPAN {
                if let Some(x) = shown.filter(|x| !x.detail.counts.is_empty()) {
                    let low = Rect::from_min_max(pos2(inner.left(), top), inner.max);
                    let line = row_height(&s);
                    let max = (x.detail.rows as f32 * line - low.height()).max(0.0);
                    o.map.scroll = o.map.scroll.clamp(0.0, max);
                    let hover = r.hover_pos().filter(|m| low.contains(*m));
                    let tip = reads(ui, low, p, &s, x, o.map.scroll, hover, tr);
                    if let Some(t) = tip {
                        r.clone().on_hover_text_at_pointer(t);
                    }
                }
            } else {
                q.text(
                    pos2(inner.center().x, top + 24.0),
                    Align2::CENTER_CENTER,
                    tr.t(if seen.end - seen.start < MAX_DEPTH_SPAN {
                        "map-zoom-reads"
                    } else {
                        "map-zoom-depth"
                    }),
                    sans(13.5),
                    color(p.muted),
                );
            }
        }
    }
    // Die gewählte Variante durch Abdeckung und Reads hindurch.
    if let Some(x) = o.variants.picked().map(Variant::region)
        && x.contig == seen.contig
    {
        let line = Stroke::new(1.0, color(p.muted));
        let (a, b) = (s.x(f64::from(x.start)), s.x(f64::from(x.end) + 1.0));
        q.vline(a, marks_top..=rect.bottom(), line);
        if b - a > 3.0 {
            q.vline(b, marks_top..=rect.bottom(), line);
        }
    }
    q.rect_stroke(
        rect,
        CornerRadius::same(pj_design::RADIUS_CARD),
        Stroke::new(1.0, color(p.line)),
        egui::StrokeKind::Inside,
    );
    steer(o, ui, &r, &s, reads_top, length);
    w::small(ui, &tr.t("map-hint"));
}

/// Rang einer Variante auf der Karte: liegen mehrere übereinander, ist die mit dem höchsten zu sehen.
fn weight(v: &Variant) -> u8 {
    match v.clinvar.as_ref().map(|c| c.class) {
        Some(Class::Pathogenic) => 3,
        _ if v.impact == Impact::High => 2,
        Some(Class::Conflicting) => 1,
        _ => 0,
    }
}

/// Spur mit den aufgeführten Varianten der Probe. Ein Klick wählt sie aus; die Einzelheiten stehen
/// dann rechts.
#[allow(clippy::too_many_arguments)]
fn own_variants(
    ui: &Ui,
    q: &Painter,
    p: Pal,
    s: &Scale,
    r: Rect,
    top: f32,
    seen: Region,
    state: &mut VariantsState,
    tr: Tr,
) -> f32 {
    /// So nah beieinander wären Punkte nicht mehr zu treffen.
    const NEAR: f32 = 9.0;
    let wide = s.view.span() > 8e6;
    q.hline(r.x_range(), top, Stroke::new(1.0, color(p.line)));
    let title = match state.list() {
        None => tr.t("variants-reading"),
        Some(_) if wide => tr.t("map-variants-wide"),
        Some(_) => tr.t("map-variants"),
    };
    let at = pos2(r.left() + 8.0, top + 4.0);
    q.text(at, Align2::LEFT_TOP, title, sans(12.0), color(p.muted));
    let bottom = top + 38.0;
    let Some((all, _)) = state.list() else {
        return bottom;
    };
    let mut here: Vec<(f32, usize)> = (all.list.iter().enumerate())
        .filter(|(_, v)| {
            let x = v.region();
            x.contig == seen.contig && x.start <= seen.end && x.end >= seen.start
        })
        .filter(|(_, v)| !wide || weight(v) == 3)
        .map(|(i, v)| (s.x(f64::from(v.pos) + 0.5), i))
        .collect();
    here.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Benachbarte zu einem Punkt: Ort, Nummer der schwersten, Anzahl.
    let mut marks: Vec<(f32, usize, usize)> = Vec::new();
    let mut from = f32::NEG_INFINITY;
    for (x, i) in here {
        let stronger = |j: usize| {
            state.is_picked(i) || !state.is_picked(j) && weight(&all.list[i]) > weight(&all.list[j])
        };
        match marks.last_mut() {
            Some(m) if x - from < NEAR => {
                if stronger(m.1) {
                    (m.0, m.1) = (x, i);
                }
                m.2 += 1;
            }
            _ => {
                from = x;
                marks.push((x, i, 1));
            }
        }
    }
    let mut chosen = None;
    for (x, i, n) in marks {
        let v = &all.list[i];
        let at = pos2(x, top + 27.0);
        let id = ui.scope_id().with(("variante", i));
        let hit = Rect::from_center_size(at, vec2(NEAR + 3.0, 20.0)).intersect(r);
        let resp = ui.interact(hit, id, Sense::click());
        let mut name = format!("{} {}, ", v.gene, variants::what(v));
        name += &variants::consequence(tr, &v.consequence);
        let known = variants::clinvar(tr, v);
        if !known.is_empty() {
            name = format!("{name}, ClinVar: {known}");
        }
        let weak = variants::weak(v);
        if weak {
            name = format!("{name}, {}", tr.t("uncertain"));
        }
        if n > 1 {
            let more = (n - 1).to_string();
            name = format!("{name}\n{}", tr.f("map-variants-more", &[("n", &*more)]));
        }
        resp.widget_info(|| {
            let on = state.is_picked(i);
            egui::WidgetInfo::selected(egui::accesskit::Role::Button, true, on, &name)
        });
        let (ink, size) = match weight(v) {
            3 => (p.error, 4.5),
            2 => (p.accent_text, 4.5),
            1 => (p.warn, 4.0),
            _ => (p.muted, 3.0),
        };
        // Ein schwach belegter Genotyp ist nur ein Ring.
        if weak {
            q.circle_stroke(at, size - 0.5, Stroke::new(1.5, color(ink)));
        } else {
            q.circle_filled(at, size, color(ink));
        }
        if state.is_picked(i) || resp.hovered() || resp.has_focus() {
            q.circle_stroke(at, size + 2.5, Stroke::new(1.5, color(p.text)));
        }
        let resp = resp.on_hover_cursor(egui::CursorIcon::PointingHand);
        if resp.on_hover_text(name).clicked() {
            chosen = Some(i);
        }
    }
    if let Some(i) = chosen {
        state.pick(i);
    }
    bottom
}

/// Ziehen verschiebt, Rad oder zwei Finger blättern, Strg/Cmd mit Rad oder Spreizen zoomt.
fn steer(o: &mut Opened, ui: &Ui, r: &Response, s: &Scale, reads_top: f32, length: u32) {
    let mut v = s.view;
    let per_pixel = v.span() / f64::from(s.width);
    if r.dragged() {
        let d = r.drag_delta();
        v.start -= f64::from(d.x) * per_pixel;
        v.end -= f64::from(d.x) * per_pixel;
        o.map.scroll -= d.y;
    }
    if r.double_clicked()
        && let Some(m) = r.interact_pointer_pos()
    {
        v = v.zoom(0.35, s.pos(m.x), length);
    }
    if r.clicked() {
        r.request_focus();
    }
    if let Some(m) = r.hover_pos() {
        let (zoom, wheel) = ui.input(|i| (i.zoom_delta(), i.smooth_scroll_delta()));
        if zoom != 1.0 {
            v = v.zoom(1.0 / f64::from(zoom), s.pos(m.x), length);
        }
        v.start -= f64::from(wheel.x) * per_pixel;
        v.end -= f64::from(wheel.x) * per_pixel;
        if m.y > reads_top {
            o.map.scroll -= wheel.y;
        } else if wheel.y != 0.0 {
            // Über Genen und Abdeckung gibt es nichts zu rollen; dort zoomt das Rad.
            v = v.zoom(f64::from(-wheel.y * 0.004).exp(), s.pos(m.x), length);
        }
    }
    if r.has_focus() {
        use egui::Key;
        let mid = (v.start + v.end) / 2.0;
        let step = v.span() * 0.2;
        ui.input(|i| {
            let mut by = 0.0;
            if i.key_pressed(Key::ArrowLeft) {
                by -= step;
            }
            if i.key_pressed(Key::ArrowRight) {
                by += step;
            }
            v.start += by;
            v.end += by;
            // Mit Cmd ändert dieselbe Taste die Schriftgröße.
            if i.modifiers.command {
                return;
            }
            if i.key_pressed(Key::Plus) || i.key_pressed(Key::Equals) {
                v = v.zoom(0.5, mid, length);
            }
            if i.key_pressed(Key::Minus) {
                v = v.zoom(2.0, mid, length);
            }
        });
        // Pfeiltasten gehören der Karte, nicht dem Wechsel zwischen Bedienelementen.
        ui.memory_mut(|m| {
            m.set_focus_lock_filter(
                r.id,
                egui::EventFilter {
                    horizontal_arrows: true,
                    ..Default::default()
                },
            );
        });
    }
    if v != s.view {
        o.map.view = Some(v.clamp(length));
    }
}

type Pal = &'static pj_design::Palette;

fn ruler(q: &Painter, p: Pal, s: &Scale, r: Rect, seen: Region, tr: Tr) -> f32 {
    let span = s.view.span();
    let raw = span / f64::from((r.width() / 130.0).max(2.0));
    let base = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|m| m * base)
        .find(|x| *x >= raw)
        .unwrap_or(base * 10.0)
        .max(1.0);
    let y = r.top() + 26.0;
    let mut t = (f64::from(seen.start) / step).ceil() * step;
    while t <= f64::from(seen.end) {
        let x = s.x(t + 0.5_f64.min(step / 2.0));
        q.vline(x, y - 5.0..=y, Stroke::new(1.0, color(p.muted)));
        let label = if step >= 1e5 {
            let digits = if step >= 1e6 { 0 } else { 1 };
            format!("{} Mb", tr.number(t / 1e6, digits))
        } else {
            thousands(t as u64)
        };
        q.text(
            pos2(x, y - 7.0),
            Align2::CENTER_BOTTOM,
            label,
            mono(11.5),
            color(p.muted),
        );
        t += step;
    }
    q.hline(r.x_range(), y, Stroke::new(1.0, color(p.line)));
    y + 8.0
}

fn genes(q: &Painter, p: Pal, s: &Scale, r: Rect, top: f32, seen: Region) -> f32 {
    let g = Genome::grch38();
    const LINE: f32 = 26.0;
    const LANES: usize = 4;
    // Auf wenigen Kilobasen liegen selten mehr als zwei Gene übereinander.
    let lanes = if s.view.span() < 60_000.0 { 2 } else { LANES };
    let bottom = top + LINE * lanes as f32;
    let ink = color(p.accent_text);
    if s.view.span() > 8e6 {
        // Zu viele für Namen: Dichte als feine Striche.
        let mut last = f32::NEG_INFINITY;
        for x in g.genes_in(seen) {
            let (a, b) = (s.x(f64::from(x.start)), s.x(f64::from(x.end)));
            if b > last + 0.5 {
                let y = top + 14.0;
                let bar = Rect::from_min_max(pos2(a, y), pos2(b.max(a + 1.0), y + 10.0));
                q.rect_filled(bar, 0, ink.gamma_multiply(0.55));
                last = b.max(a + 1.0);
            }
        }
        return top + 38.0;
    }
    let mut free = [f32::NEG_INFINITY; LANES];
    for x in g.genes_in(seen) {
        let a = s.x(f64::from(x.start));
        let b = s.x(f64::from(x.end) + 1.0).max(a + 2.0);
        let name = q.layout_no_wrap(x.name.clone(), mono(11.5), color(p.text));
        // Der Name bleibt im Bild, auch wenn das Gen links hinausragt.
        let text = a.max(r.left() + 4.0);
        // Neben dem Namen steht noch der Pfeil der Leserichtung.
        let end = b.max(text + name.size().x + 16.0) + 10.0;
        let lane = free[..lanes].iter().position(|f| *f <= a.max(r.left()));
        let Some(lane) = lane else { continue };
        free[lane] = end;
        let y = top + lane as f32 * LINE;
        let mid = y + 19.0;
        q.hline(a..=b, mid, Stroke::new(1.0, ink));
        for &(e0, e1) in &x.exons {
            let (e0f, e1f) = (f64::from(e0), f64::from(e1) + 1.0);
            let (l, h) = (s.x(e0f), s.x(e1f).max(s.x(e0f) + 1.0));
            if h < r.left() || l > r.right() {
                continue;
            }
            let thin = Rect::from_min_max(pos2(l, mid - 2.0), pos2(h, mid + 2.0));
            q.rect_filled(thin, 0, ink);
            // Kodierender Teil höher als die Enden, wie in jedem Genom-Browser.
            if let Some((c0, c1)) = x.cds {
                let (c0, c1) = (f64::from(c0).max(e0f), (f64::from(c1) + 1.0).min(e1f));
                if c0 < c1 {
                    let (l, h) = (s.x(c0), s.x(c1).max(s.x(c0) + 1.0));
                    let box_ = Rect::from_min_max(pos2(l, mid - 5.0), pos2(h, mid + 5.0));
                    q.rect_filled(box_, CornerRadius::same(1), ink);
                }
            }
        }
        let tip = text + name.size().x + 5.0;
        q.galley(pos2(text, y - 1.0), name, color(p.text));
        // Leserichtung als kleiner Pfeil neben dem Namen
        let (from, to) = if x.forward {
            (tip, tip + 9.0)
        } else {
            (tip + 9.0, tip)
        };
        let k = if x.forward { -1.0 } else { 1.0 };
        let c = Stroke::new(1.2, color(p.muted));
        let ay = y + 7.0;
        q.hline(from.min(to)..=from.max(to), ay, c);
        q.line_segment([pos2(to, ay), pos2(to + 3.0 * k, ay - 3.0)], c);
        q.line_segment([pos2(to, ay), pos2(to + 3.0 * k, ay + 3.0)], c);
    }
    bottom + 4.0
}

/// Säulen als ein Netz: eine Zeichnung statt tausend Rechtecke.
fn columns(q: &Painter, r: Rect, heights: &[f32], fill: Color32) {
    let mut m = Mesh::default();
    let w = r.width() / heights.len().max(1) as f32;
    for (i, h) in heights.iter().enumerate() {
        if *h > 0.0 {
            let x = r.left() + i as f32 * w;
            let y = r.bottom() - h.min(1.0) * r.height();
            m.add_colored_rect(
                Rect::from_min_max(pos2(x, y), pos2(x + w, r.bottom())),
                fill,
            );
        }
    }
    q.add(Shape::mesh(m));
}

#[allow(clippy::too_many_arguments)]
fn depth(
    q: &Painter,
    p: Pal,
    s: &Scale,
    r: Rect,
    top: f32,
    seen: Region,
    reader: &Reader,
    shown: Option<&Prepared>,
    tr: Tr,
) -> f32 {
    let area = Rect::from_min_max(
        pos2(r.left(), top + 20.0),
        pos2(r.right(), top + 20.0 + 84.0),
    );
    q.hline(r.x_range(), top, Stroke::new(1.0, color(p.line)));
    let title = |t: String| {
        q.text(
            pos2(r.left() + 8.0, top + 4.0),
            Align2::LEFT_TOP,
            t,
            sans(12.0),
            color(p.muted),
        );
    };
    let fill = color(p.series[1]).gamma_multiply(0.75);
    let bottom = area.bottom() + 6.0;
    let n = (r.width() as usize).max(1);
    let bounds = |i: usize| {
        let a = s.view.start + s.view.span() * i as f64 / n as f64;
        let b = s.view.start + s.view.span() * (i + 1) as f64 / n as f64;
        (a, b)
    };
    if seen.end - seen.start >= MAX_DEPTH_SPAN {
        let profile = reader.profiles.get(&seen.contig).and_then(|x| x.as_ref());
        let Some(profile) = profile else {
            title(tr.t("map-loading"));
            return bottom;
        };
        let w = f64::from(INDEX_WINDOW);
        let values: Vec<f32> = (0..n)
            .map(|i| {
                let (a, b) = bounds(i);
                let from = ((a / w) as usize).min(profile.len());
                let to = ((b / w) as usize + 1).clamp(from, profile.len());
                let part = &profile[from..to];
                part.iter().sum::<f32>() / part.len().max(1) as f32
            })
            .collect();
        // Einzelne Wiederholungen sammeln riesige Mengen; das 95. Perzentil bestimmt die Höhe.
        let mut sorted: Vec<f32> = values.iter().copied().filter(|v| *v > 0.0).collect();
        sorted.sort_by(f32::total_cmp);
        let high = sorted.get(sorted.len() * 95 / 100).copied().unwrap_or(1.0) * 1.3;
        let heights: Vec<f32> = values.iter().map(|v| v / high).collect();
        columns(q, area, &heights, fill);
        title(tr.t("map-amount"));
        return bottom;
    }
    let Some(d) = shown else {
        title(tr.t("map-loading"));
        return bottom;
    };
    let region = d.detail.region;
    let index = |pos: f64| (pos - f64::from(region.start)).max(0.0) as usize;
    let values: Vec<f32> = (0..n)
        .map(|i| {
            let (a, b) = bounds(i);
            if b <= f64::from(region.start) {
                return 0.0;
            }
            let from = index(a).min(d.detail.depth.len());
            let to = index(b).max(from + 1).min(d.detail.depth.len());
            let part = &d.detail.depth[from.min(to)..to];
            part.iter().sum::<u32>() as f32 / part.len().max(1) as f32
        })
        .collect();
    let max = values.iter().copied().fold(1.0, f32::max);
    let high = max * 1.05;
    let heights: Vec<f32> = values.iter().map(|v| v / high).collect();
    columns(q, area, &heights, fill);
    title(tr.f("map-depth", &[("max", &tr.number(f64::from(max), 0))]));
    // Abweichungen: Anteil je Base in ihrer Farbe
    let from = d.variants.partition_point(|v| v.0 < seen.start);
    for (pos, counts) in d.variants[from..].iter().take_while(|v| v.0 <= seen.end) {
        let all = d.detail.depth[(pos - region.start) as usize] as f32;
        let other: u32 = counts.iter().sum();
        if all < 4.0 || (other as f32) < 0.15 * all {
            continue;
        }
        let (a, b) = (s.x(f64::from(*pos)), s.x(f64::from(*pos) + 1.0));
        let (a, b) = (a, b.max(a + 2.0));
        let mut y = area.bottom();
        for (i, k) in counts.iter().enumerate().filter(|(_, k)| **k > 0) {
            let h = *k as f32 / high * area.height();
            let bar = Rect::from_min_max(pos2(a, y - h), pos2(b, y));
            q.rect_filled(bar, 0, color(p.bases[i]));
            y -= h;
        }
    }
    bottom
}

fn row_height(s: &Scale) -> f32 {
    if s.per_base() >= 7.0 { 16.0 } else { 9.0 }
}

/// Zeichnet die Lesungen und liefert den Text zur Lesung unter dem Zeiger.
#[allow(clippy::too_many_arguments)]
fn reads(
    ui: &Ui,
    r: Rect,
    p: Pal,
    s: &Scale,
    x: &Prepared,
    scroll: f32,
    hover: Option<egui::Pos2>,
    tr: Tr,
) -> Option<String> {
    let q = ui.painter_at(r);
    q.hline(r.x_range(), r.top(), Stroke::new(1.0, color(p.line)));
    let line = row_height(s);
    let letters = s.per_base() >= 7.0;
    let gap = if line > 12.0 { 2.0 } else { 1.5 };
    let mut tip = None;
    let plain = color(p.series[1]);
    for read in &x.detail.reads {
        let y = r.top() + 6.0 + read.row as f32 * line - scroll;
        if y + line < r.top() || y > r.bottom() {
            continue;
        }
        let (a, b) = (s.x(f64::from(read.start)), s.x(f64::from(read.end) + 1.0));
        if b < r.left() || a > r.right() {
            continue;
        }
        let body = Rect::from_min_max(pos2(a, y), pos2(b, y + line - gap));
        // Phase in zwei Farben, dazu die Kante: Farbe allein trägt keine Bedeutung.
        let base = match read.haplotype {
            Some(1) => color(p.series[0]),
            Some(2) => color(p.bases[1]),
            _ => plain,
        };
        // Schwach verankerte Lesungen und Duplikate treten zurück.
        let k = if read.mapq == 0 || read.duplicate {
            0.14
        } else if read.mapq < 20 || read.secondary {
            0.26
        } else {
            0.42
        };
        let fill = base.gamma_multiply(k);
        let mid = body.center().y;
        for piece in &read.pieces {
            match *piece {
                Piece::Match { start, len, .. } => {
                    let (l, h) = (
                        s.x(f64::from(start)),
                        s.x(f64::from(start) + f64::from(len)),
                    );
                    let box_ = Rect::from_min_max(
                        pos2(l, body.top()),
                        pos2(h.max(l + 1.0), body.bottom()),
                    );
                    q.rect_filled(box_, 0, fill);
                }
                Piece::Deletion { start, len } | Piece::Skip { start, len } => {
                    let l = s.x(f64::from(start));
                    let h = s.x(f64::from(start) + f64::from(len));
                    q.hline(l..=h, mid, Stroke::new(1.5, color(p.text)));
                }
                Piece::Insertion { .. } => {}
            }
        }
        // Leserichtung: dunklere Kante am 3'-Ende
        let edge = if read.forward { b } else { a };
        if b - a > 6.0 {
            q.vline(edge, body.y_range(), Stroke::new(1.5, base));
        }
        if letters {
            draw_letters(&q, p, s, read, body);
        }
        for &(pos, c) in &read.mismatches {
            let l = s.x(f64::from(pos));
            let h = s.x(f64::from(pos) + 1.0).max(l + 1.5);
            if h < r.left() || l > r.right() {
                continue;
            }
            let i = base_index(c);
            let cell = Rect::from_min_max(pos2(l, body.top()), pos2(h, body.bottom()));
            q.rect_filled(cell, 0, color(p.bases[i]));
            if letters {
                q.text(
                    cell.center(),
                    Align2::CENTER_CENTER,
                    BASES[i],
                    mono(11.0),
                    color(p.surface),
                );
            }
        }
        for piece in &read.pieces {
            if let Piece::Insertion { before, len } = *piece {
                let l = s.x(f64::from(before));
                q.vline(l, body.y_range(), Stroke::new(2.0, color(p.text)));
                if letters {
                    q.text(
                        pos2(l + 2.0, body.top()),
                        Align2::LEFT_TOP,
                        len,
                        mono(9.0),
                        color(p.text),
                    );
                }
            }
        }
        if hover.is_some_and(|m| body.expand2(vec2(1.0, gap / 2.0)).contains(m)) {
            q.rect_stroke(
                body,
                0,
                Stroke::new(1.0, color(p.text)),
                egui::StrokeKind::Outside,
            );
            tip = Some(read_text(read, tr));
        }
    }
    if let Some(m) = hover
        && letters
    {
        let pos = s.pos(m.x).floor();
        q.rect_filled(
            Rect::from_min_max(pos2(s.x(pos), r.top()), pos2(s.x(pos + 1.0), r.bottom())),
            0,
            color(p.text).gamma_multiply(0.1),
        );
        let i = (pos - f64::from(x.detail.region.start)) as usize;
        if let Some(c) = x.detail.counts.get(i) {
            let name = &Genome::grch38().contigs[s.view.contig].name;
            let mut t = format!("{name}:{}", thousands(pos as u64));
            for (b, n) in BASES.iter().zip(c).filter(|(_, n)| **n > 0) {
                t += &format!("  {b} {n}");
            }
            tip = Some(match tip {
                Some(r) => format!("{t}\n{r}"),
                None => t,
            });
        }
    }
    // Hinweise, die zur Ansicht gehören, nicht zu einer einzelnen Lesung
    let mut notes = Vec::new();
    if x.detail.no_md && !x.detail.reads.is_empty() {
        notes.push(tr.t("map-no-md"));
    }
    if x.detail.hidden > 0 {
        notes.push(tr.n("map-hidden", x.detail.hidden));
    }
    if x.detail.reads.is_empty() {
        notes.push(tr.t("map-no-reads"));
    }
    if !notes.is_empty() {
        let at = pos2(r.left() + 8.0, r.bottom() - 6.0);
        let g = q.layout_no_wrap(notes.join(" "), sans(12.5), color(p.text));
        let back = Rect::from_min_size(at - vec2(4.0, g.size().y), g.size() + vec2(8.0, 4.0));
        q.rect_filled(back, CornerRadius::same(3), color(p.soft));
        q.galley(at - vec2(0.0, g.size().y - 2.0), g, color(p.text));
    }
    tip
}

fn draw_letters(q: &Painter, p: Pal, s: &Scale, read: &genome_engine::reads::Read, body: Rect) {
    let clip = q.clip_rect();
    let (first, last) = (s.pos(clip.left()), s.pos(clip.right()));
    for piece in &read.pieces {
        let Piece::Match {
            start,
            len,
            read: at,
        } = *piece
        else {
            continue;
        };
        for i in 0..len {
            let pos = f64::from(start + i);
            if pos + 1.0 < first || pos > last {
                continue;
            }
            let b = base_index(read.bases[(at + i) as usize]);
            q.text(
                pos2((s.x(pos) + s.x(pos + 1.0)) / 2.0, body.center().y),
                Align2::CENTER_CENTER,
                BASES[b],
                mono(11.0),
                color(p.muted),
            );
        }
    }
}

fn read_text(r: &genome_engine::reads::Read, tr: Tr) -> String {
    let mut t = tr.f(
        "read-tip",
        &[
            ("start", &thousands(u64::from(r.start))),
            ("end", &thousands(u64::from(r.end))),
            ("mapq", &r.mapq.to_string()),
        ],
    );
    for (on, key) in [
        (r.forward, "read-forward"),
        (!r.forward, "read-reverse"),
        (r.duplicate, "read-duplicate"),
        (r.secondary, "read-secondary"),
    ] {
        if on {
            t += &format!("\n{}", tr.t(key));
        }
    }
    if let Some(h) = r.haplotype {
        t += &format!("\n{}", tr.f("read-phase", &[("n", &h.to_string())]));
    }
    t
}

/// Springt aus einem Befund zu seinem Gen.
pub(crate) fn jump(o: &mut Opened, r: Region) {
    o.map.go(r);
    o.tab = Some(Tab::Map);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zoom_keeps_the_place_under_the_pointer_and_stays_inside() {
        let v = View {
            contig: 0,
            start: 1000.0,
            end: 2000.0,
        };
        let z = v.zoom(0.5, 1250.0, 1_000_000);
        assert_eq!((z.start, z.end), (1125.0, 1625.0));
        let out = v.zoom(1e9, 1500.0, 5_000);
        assert_eq!((out.start, out.end), (1.0, 5001.0));
        assert_eq!(out.region(5_000).end, 5_000);
        assert_eq!(v.zoom(1e-9, 1500.0, 1_000_000).span(), MIN_SPAN);
        let left = View {
            start: -500.0,
            end: 500.0,
            ..v
        };
        assert_eq!(left.clamp(1_000_000).start, 1.0);
    }

    #[test]
    fn several_genes_are_named_after_the_first_or_their_family() {
        let label = |step: &str, genes: &[&str]| {
            gene_label(&Spot {
                region: Region {
                    contig: 0,
                    start: 1,
                    end: 2,
                },
                step: step.into(),
                names: Vec::new(),
                genes: genes.iter().map(|g| g.to_string()).collect(),
                certainty: Certainty::Certain,
            })
        };
        assert_eq!(label("loci", &["CYP2C19"]), "CYP2C19");
        assert_eq!(label("loci", &["CYP2C19", "CYP2C9"]), "CYP2C19 +1");
        assert_eq!(label("hla", &["HLA-A", "HLA-B"]), "HLA");
    }

    #[test]
    fn names_on_a_chromosome_stay_apart_and_with_their_dot() {
        let dots = |list: &[(f32, f32, bool)]| -> Vec<Dot> {
            list.iter()
                .map(|&(x, width, single)| Dot { x, width, single })
                .collect()
        };
        // Chromosom 19 von HG002: CYP4F2, CYP2B6 +2, APOE, KIR im großen und im kleinen Fenster.
        let wide = dots(&[
            (134.0, 36.0, true),
            (228.0, 52.0, false),
            (249.0, 28.0, true),
            (288.0, 17.0, false),
        ]);
        let at = name_places(&wide, (40.0, 1050.0));
        assert!(at.iter().all(Option::is_some), "{at:?}");
        assert!(at[1].unwrap() + 52.0 < 249.0, "nicht über APOE: {at:?}");
        let small = dots(&[
            (104.0, 36.0, true),
            (157.0, 52.0, false),
            (166.0, 28.0, true),
            (186.0, 17.0, false),
        ]);
        let at = name_places(&small, (40.0, 600.0));
        assert!(
            at[0].is_some() && at[2].is_some() && at[3].is_some(),
            "{at:?}"
        );
        // Am rechten Rand kommt der Name nach links.
        let at = name_places(&dots(&[(565.0, 38.0, true)]), (40.0, 600.0));
        assert_eq!(at, [Some(565.0 - 13.0 - 38.0)]);
        // Bei vielen Punkten dicht an dicht endet die Suche mit einer brauchbaren Lösung.
        let many: Vec<_> = (0..40)
            .map(|i| (50.0 + i as f32 * 10.0, 40.0, true))
            .collect();
        let at = name_places(&dots(&many), (40.0, 600.0));
        assert_eq!(at.len(), 40);
        assert!(at.iter().flatten().count() >= 5, "{at:?}");
    }
}
