//! Diagramme aus Daten eines Berichtsteils als SVG. Arten: `bar`, `stacked_bar`, `interval`,
//! `line`, `scatter`.

use serde_json::Value;

use crate::html::esc;

const W: f64 = 900.0;

fn label(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        Value::Null => String::new(),
        other => other.to_string(),
    }
}

fn number(x: f64) -> String {
    if x.fract() == 0.0 {
        format!("{x:.0}")
    } else {
        format!("{x:.1}")
    }
}

/// Rundet die obere Grenze der Achse auf 1, 2 oder 5 mal einer Zehnerpotenz.
fn nice(max: f64) -> f64 {
    if max <= 0.0 {
        return 1.0;
    }
    let p = 10f64.powf(max.log10().floor());
    [1.0, 2.0, 5.0, 10.0]
        .iter()
        .map(|m| m * p)
        .find(|x| *x >= max)
        .unwrap_or(max)
}

/// `None`, wenn die Art unbekannt ist oder die Daten nicht zueinander passen.
pub fn svg(chart: &Value, x_label: &str, y_label: &str) -> Option<String> {
    let xs = chart["x"]["values"].as_array()?;
    let ys = chart["y"]["values"].as_array()?;
    if xs.is_empty() {
        return None;
    }
    match chart["type"].as_str()? {
        // Namen an der senkrechten Achse: liegende Balken, sonst stehende.
        "bar" if ys.iter().all(Value::is_string) => {
            let parts: Vec<Value> = xs.iter().map(|x| Value::from(vec![x.clone()])).collect();
            stacked(&parts, ys, x_label)
        }
        "bar" => bars(xs, ys, x_label, y_label),
        "stacked_bar" => stacked(xs, ys, x_label),
        "interval" => interval(xs, x_label),
        "line" => line(xs, ys, x_label, y_label),
        "scatter" => along_genome(xs, ys, x_label, y_label),
        _ => None,
    }
}

fn bars(xs: &[Value], ys: &[Value], x_label: &str, y_label: &str) -> Option<String> {
    if xs.len() != ys.len() {
        return None;
    }
    let v: Vec<f64> = ys.iter().map(|y| y.as_f64().unwrap_or(0.0)).collect();
    let top = nice(v.iter().copied().fold(0.0, f64::max));
    let slanted = xs.len() > 14 || xs.iter().any(|x| label(x).chars().count() > 8);
    let (left, y0, h) = (56.0, 24.0, 180.0);
    let total = y0 + h + if slanted { 96.0 } else { 46.0 };
    let step = (W - left - 10.0) / xs.len() as f64;
    let bar = (step * 0.7).min(80.0);
    let mut o = format!(
        "<svg viewBox=\"0 0 {W} {total}\" role=\"img\"><title>{} / {}</title>\
         <text class=\"axt\" x=\"0\" y=\"12\">{}</text>",
        esc(y_label),
        esc(x_label),
        esc(y_label)
    );
    for t in [0.0, 0.5, 1.0] {
        let y = y0 + h - h * t;
        o.push_str(&format!(
            "<line class=\"grid\" x1=\"{left}\" x2=\"{W}\" y1=\"{y:.1}\" y2=\"{y:.1}\"/>\
             <text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>",
            left - 8.0,
            y + 4.0,
            number(top * t)
        ));
    }
    for (i, (x, y)) in xs.iter().zip(&v).enumerate() {
        let cx = left + step * (i as f64 + 0.5);
        let bh = h * y / top;
        o.push_str(&format!(
            "<rect class=\"bar1\" x=\"{:.1}\" y=\"{:.1}\" width=\"{bar:.1}\" height=\"{bh:.1}\"/>",
            cx - bar / 2.0,
            y0 + h - bh
        ));
        if xs.len() <= 16 {
            o.push_str(&format!(
                "<text class=\"vl\" x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>",
                y0 + h - bh - 5.0,
                number(*y)
            ));
        }
        // Bei vielen Balken nur jede n-te Beschriftung, sonst liegen sie übereinander.
        if i % xs.len().div_ceil(34) != 0 {
            continue;
        }
        let name = esc(&label(x));
        let ly = y0 + h + 16.0;
        o.push_str(&if slanted {
            format!(
                "<text class=\"ax\" x=\"{cx:.1}\" y=\"{ly:.1}\" text-anchor=\"end\" \
                 transform=\"rotate(-60 {cx:.1} {ly:.1})\">{name}</text>"
            )
        } else {
            format!(
                "<text class=\"ax\" x=\"{cx:.1}\" y=\"{ly:.1}\" text-anchor=\"middle\">{name}</text>"
            )
        });
    }
    o.push_str(&format!(
        "<text class=\"axt\" x=\"{W}\" y=\"{:.1}\" text-anchor=\"end\">{}</text></svg>",
        total - 4.0,
        esc(x_label)
    ));
    Some(o)
}

/// Verlauf über einer Achse aus aufsteigenden Zahlen; wo ein Wert fehlt, bricht die Linie ab.
fn line(xs: &[Value], ys: &[Value], x_label: &str, y_label: &str) -> Option<String> {
    if xs.len() != ys.len() || xs.len() < 2 {
        return None;
    }
    let x: Vec<f64> = xs.iter().map(Value::as_f64).collect::<Option<_>>()?;
    let (first, last) = (x[0], x[x.len() - 1]);
    if last <= first || x.windows(2).any(|w| w[1] < w[0]) {
        return None;
    }
    let top = nice(ys.iter().filter_map(Value::as_f64).fold(0.0, f64::max));
    let (left, y0, h) = (56.0, 24.0, 180.0);
    let total = y0 + h + 46.0;
    let px = |v: f64| left + (W - left - 10.0) * (v - first) / (last - first);
    let mut o = format!(
        "<svg viewBox=\"0 0 {W} {total}\" role=\"img\"><title>{} / {}</title>\
         <text class=\"axt\" x=\"0\" y=\"12\">{}</text>",
        esc(y_label),
        esc(x_label),
        esc(y_label)
    );
    for t in [0.0, 0.5, 1.0] {
        let y = y0 + h - h * t;
        o.push_str(&format!(
            "<line class=\"grid\" x1=\"{left}\" x2=\"{W}\" y1=\"{y:.1}\" y2=\"{y:.1}\"/>\
             <text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>",
            left - 8.0,
            y + 4.0,
            number(top * t)
        ));
    }
    // Marken auf runden Werten
    let step = nice((last - first) / 8.0);
    let mut tick = (first / step).ceil() * step;
    while tick <= last {
        o.push_str(&format!(
            "<text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>",
            px(tick),
            y0 + h + 16.0,
            number(tick)
        ));
        tick += step;
    }
    let mut path = String::new();
    let mut pen = false;
    for (x, y) in x.iter().zip(ys) {
        let Some(y) = y.as_f64() else {
            pen = false;
            continue;
        };
        path.push_str(&format!(
            "{}{:.1} {:.1}",
            if pen { "L" } else { "M" },
            px(*x),
            y0 + h - h * y.max(0.0) / top
        ));
        pen = true;
    }
    o.push_str(&format!(
        "<path class=\"ln\" d=\"{path}\"/>\
         <text class=\"axt\" x=\"{W}\" y=\"{:.1}\" text-anchor=\"end\">{}</text></svg>",
        total - 4.0,
        esc(x_label)
    ));
    Some(o)
}

/// Höchster Wert der senkrechten Achse; einzelne Ausreißer darüber stehen am oberen Rand.
/// Sonst drückt ein Abschnitt mit 60 Kopien alle anderen auf die Nulllinie.
const GENOME_TOP: f64 = 6.0;

/// Punkte entlang des Genoms: `xs` = `chr6:12` (Contig und Stelle, die Einheit ist gleich für
/// alle), `ys` = Zahl oder nichts. Die Contigs stehen nebeneinander, abwechselnd getönt.
fn along_genome(xs: &[Value], ys: &[Value], x_label: &str, y_label: &str) -> Option<String> {
    if xs.len() != ys.len() {
        return None;
    }
    struct Contig<'a> {
        name: &'a str,
        points: Vec<(f64, f64)>,
        length: f64,
    }
    let mut contigs: Vec<Contig> = Vec::new();
    for (x, y) in xs.iter().zip(ys) {
        let (name, at) = x.as_str()?.rsplit_once(':')?;
        let at: f64 = at
            .parse()
            .ok()
            .filter(|a: &f64| a.is_finite() && *a >= 0.0)?;
        if contigs.last().is_none_or(|c| c.name != name) {
            contigs.push(Contig {
                name,
                points: Vec::new(),
                length: 0.0,
            });
        }
        let c = contigs.last_mut()?;
        c.length = c.length.max(at + 1.0);
        if let Some(y) = y.as_f64() {
            c.points.push((at, y));
        }
    }
    let highest = contigs
        .iter()
        .flat_map(|c| c.points.iter().map(|p| p.1))
        .fold(0.0, f64::max);
    let top = highest.ceil().clamp(4.0, GENOME_TOP);
    let (left, y0, h) = (56.0, 24.0, 180.0);
    let total = y0 + h + 46.0;
    let scale = (W - left - 10.0) / contigs.iter().map(|c| c.length).sum::<f64>();
    let mut o = format!(
        "<svg viewBox=\"0 0 {W} {total}\" role=\"img\"><title>{} / {}</title>\
         <text class=\"axt\" x=\"0\" y=\"12\">{}</text>",
        esc(y_label),
        esc(x_label),
        esc(y_label)
    );
    let mut start = left;
    let mut free = 0.0;
    for (i, c) in contigs.iter().enumerate() {
        let w = c.length * scale;
        if i % 2 == 1 {
            o.push_str(&format!(
                "<rect class=\"band\" x=\"{start:.1}\" y=\"{y0}\" width=\"{w:.1}\" height=\"{h}\"/>"
            ));
        }
        let name = c.name.strip_prefix("chr").unwrap_or(c.name);
        let (mid, half) = (start + w / 2.0, name.chars().count() as f64 * 3.6 + 2.0);
        // Schmale Contigs am Ende: lieber ein Name weniger als zwei übereinander.
        if mid - half >= free {
            free = mid + half;
            o.push_str(&format!(
                "<text class=\"ax\" x=\"{mid:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text>",
                y0 + h + 16.0,
                esc(name)
            ));
        }
        start += w;
    }
    for t in 0..=top as u32 {
        let y = y0 + h - h * f64::from(t) / top;
        o.push_str(&format!(
            "<line class=\"grid\" x1=\"{left}\" x2=\"{W}\" y1=\"{y:.1}\" y2=\"{y:.1}\"/>\
             <text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{t}{}</text>",
            left - 8.0,
            y + 4.0,
            if f64::from(t) == top && highest > top {
                "+"
            } else {
                ""
            }
        ));
    }
    // Ein Pfad aus Strichen der Länge 0 mit runden Enden statt tausender Kreise.
    let mut path = String::new();
    let mut start = left;
    for c in &contigs {
        for (x, y) in &c.points {
            path.push_str(&format!(
                "M{:.1} {:.1}h0",
                start + (x + 0.5) * scale,
                y0 + h - h * y.clamp(0.0, top) / top
            ));
        }
        start += c.length * scale;
    }
    o.push_str(&format!(
        "<path class=\"dots\" d=\"{path}\"/>\
         <text class=\"axt\" x=\"{W}\" y=\"{:.1}\" text-anchor=\"end\">{}</text></svg>",
        total - 4.0,
        esc(x_label)
    ));
    Some(o)
}

/// Eine liegende Zeile je Eintrag in `ys`, die Teile stehen in `xs`.
fn stacked(xs: &[Value], ys: &[Value], x_label: &str) -> Option<String> {
    if xs.len() != ys.len() {
        return None;
    }
    let rows: Vec<Vec<f64>> = xs
        .iter()
        .map(|r| {
            r.as_array()
                .map(|r| r.iter().map(|v| v.as_f64().unwrap_or(0.0)).collect())
        })
        .collect::<Option<_>>()?;
    let top = rows
        .iter()
        .map(|r| r.iter().sum::<f64>())
        .fold(0.0, f64::max)
        .max(1.0);
    let longest = ys.iter().map(|y| label(y).chars().count()).max();
    let left = (longest.unwrap_or(0) as f64 * 7.4 + 16.0).clamp(180.0, 380.0);
    let row = 34.0;
    let total = row * rows.len() as f64 + 26.0;
    let scale = (W - left - 60.0) / top;
    let mut o = format!(
        "<svg viewBox=\"0 0 {W} {total}\" role=\"img\"><title>{}</title>",
        esc(x_label)
    );
    for (i, (parts, y)) in rows.iter().zip(ys).enumerate() {
        let y0 = row * i as f64 + 6.0;
        o.push_str(&format!(
            "<text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>",
            left - 10.0,
            y0 + 14.0,
            esc(&label(y))
        ));
        let mut x = left;
        for (k, p) in parts.iter().enumerate().filter(|(_, p)| **p > 0.0) {
            let w = p * scale;
            o.push_str(&format!(
                "<rect class=\"bar{}\" x=\"{x:.1}\" y=\"{y0:.1}\" width=\"{w:.1}\" height=\"20\"/>",
                k.min(2) + 1
            ));
            x += w;
        }
        o.push_str(&format!(
            "<text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\">{}</text>",
            x + 8.0,
            y0 + 14.0,
            parts
                .iter()
                .map(|p| number(*p))
                .collect::<Vec<_>>()
                .join(" / ")
        ));
    }
    o.push_str(&format!(
        "<text class=\"axt\" x=\"{left}\" y=\"{:.1}\">{}</text></svg>",
        total - 6.0,
        esc(x_label)
    ));
    Some(o)
}

/// `xs` = untere Grenze, Wert, obere Grenze.
fn interval(xs: &[Value], x_label: &str) -> Option<String> {
    let v: Vec<f64> = xs.iter().map(Value::as_f64).collect::<Option<_>>()?;
    let [low, mid, high] = v[..] else { return None };
    let top = nice(high * 1.05);
    let px = |x: f64| 20.0 + (W - 40.0) * x / top;
    let mut o = format!(
        "<svg viewBox=\"0 0 {W} 92\" role=\"img\"><title>{}</title>",
        esc(x_label)
    );
    for i in 0..=5 {
        let x = top * f64::from(i) / 5.0;
        o.push_str(&format!(
            "<line class=\"grid\" x1=\"{0:.1}\" x2=\"{0:.1}\" y1=\"26\" y2=\"56\"/>\
             <text class=\"ax\" x=\"{0:.1}\" y=\"72\" text-anchor=\"middle\">{1}</text>",
            px(x),
            number(x)
        ));
    }
    o.push_str(&format!(
        "<line class=\"iv\" x1=\"{:.1}\" x2=\"{:.1}\" y1=\"41\" y2=\"41\"/>\
         <circle class=\"bar1\" cx=\"{:.1}\" cy=\"41\" r=\"7\"/>\
         <text class=\"vl\" x=\"{:.1}\" y=\"16\" text-anchor=\"middle\">{} ({} – {})</text>\
         <text class=\"axt\" x=\"{W}\" y=\"88\" text-anchor=\"end\">{}</text></svg>",
        px(low),
        px(high),
        px(mid),
        px(mid).clamp(120.0, W - 120.0),
        number(mid),
        number(low),
        number(high),
        esc(x_label)
    ));
    Some(o)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn axis_ends_on_round_numbers() {
        assert_eq!((nice(0.0), nice(7.0), nice(43.0)), (1.0, 10.0, 50.0));
    }

    #[test]
    fn data_that_do_not_fit_give_no_chart() {
        let c = |t: &str, x: Value, y: Value| json!({"type": t, "x": {"values": x}, "y": {"values": y}});
        assert!(svg(&c("bar", json!(["a", "b"]), json!([1, 2])), "x", "y").is_some());
        assert!(svg(&c("bar", json!(["a", "b"]), json!([1])), "x", "y").is_none());
        let lying = svg(&c("bar", json!([3, 4]), json!(["a", "b"])), "x", "y").unwrap();
        assert!(lying.contains(">a</text>") && lying.contains(">4</text>"));
        assert!(svg(&c("interval", json!([1, 2, 3]), json!([0])), "x", "y").is_some());
        assert!(svg(&c("interval", json!([1, null, 3]), json!([0])), "x", "y").is_none());
        assert!(svg(&c("stacked_bar", json!([[1, 2]]), json!(["s"])), "x", "y").is_some());
        assert!(
            svg(
                &c("line", json!([1, 101, 201]), json!([5, null, 9])),
                "x",
                "y"
            )
            .is_some()
        );
        assert!(svg(&c("line", json!([1, 101]), json!([5])), "x", "y").is_none());
        assert!(svg(&c("line", json!([101, 1]), json!([5, 6])), "x", "y").is_none());
        let genome = svg(
            &c(
                "scatter",
                json!(["chr1:0", "chr1:2", "chr2:0"]),
                json!([2.0, null, 61.5]),
            ),
            "x",
            "y",
        )
        .unwrap();
        assert_eq!(genome.matches("h0").count(), 2);
        assert!(genome.contains(">1</text>") && genome.contains(">6+</text>"));
        assert!(svg(&c("scatter", json!(["1"]), json!([1])), "x", "y").is_none());
        assert!(svg(&c("kreis", json!([1]), json!([1])), "x", "y").is_none());
    }
}
