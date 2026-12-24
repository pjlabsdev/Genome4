//! Berichtsbausteine der Werkzeuge (`NAME.report.json`, Schema `genome.report.v1`).
//!
//! Der Baustein bringt seine Texte in beiden Sprachen mit. Die App setzt sie ein und zeigt den
//! Inhalt; sie rechnet und deutet nichts.

use crate::text::Lang;
use serde_json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

pub const SCHEMA: &str = "genome.report.v1";

/// Sicherheit einer Kernaussage.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Certainty {
    Certain,
    Partial,
    None,
    /// Der Baustein macht keine Angabe.
    Unstated,
}

/// Text des Bausteins: Schlüssel mit Werten oder ein fertiger Wert.
#[derive(Clone, Debug, PartialEq)]
pub struct Msg(Value);

#[derive(Clone, Debug)]
pub struct Finding {
    pub id: String,
    pub text: Msg,
    pub certainty: Certainty,
    /// Zusatz zur Sicherheit, z. B. gestützte Felder eines HLA-Namens.
    pub certainty_text: Option<Msg>,
    pub alternatives: Vec<Msg>,
    /// Stelle im Ergebnis, aus der die Aussage stammt (`Datei`, `Pfad`).
    pub source: Option<(String, String)>,
}

#[derive(Clone, Debug)]
pub struct Series {
    /// Beschriftung der Zeile.
    pub label: Msg,
    /// Ort auf der Achse, wenn die Beschriftung eine Zahl ist.
    pub at: Option<f64>,
    /// Leer: an dieser Stelle gibt es keinen Wert.
    pub values: Vec<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChartKind {
    Bar,
    /// Verlauf über einer Zahlenachse.
    Line,
    /// Punkte über das Genom; die Zeilen heißen `chr6:12` (Contig und Stelle in Mb).
    Scatter,
    StackedBar,
    /// Je Zeile Untergrenze, Wert, Obergrenze.
    Interval,
}

#[derive(Clone, Debug)]
pub enum Content {
    Table {
        columns: Vec<Msg>,
        rows: Vec<Vec<Msg>>,
    },
    Chart {
        kind: ChartKind,
        value_label: Msg,
        row_label: Msg,
        rows: Vec<Series>,
    },
    Value(Msg),
    /// Art, die diese Version nicht zeichnen kann; sie wird genannt statt verschwiegen.
    Other(String),
}

#[derive(Clone, Debug)]
pub struct Block {
    pub id: String,
    pub title: Msg,
    pub content: Content,
}

#[derive(Clone, Debug)]
pub struct Quality {
    pub label: Msg,
    pub value: Msg,
    pub requirement: Option<Msg>,
    /// `None`: nur zur Kenntnis.
    pub ok: Option<bool>,
}

#[derive(Clone, Debug)]
pub struct Reference {
    pub apa: String,
    pub url: Option<String>,
}

/// Prüfsumme des Bausteins (CRC-32 des kompakten JSON ohne das Feld `checksum`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Checksum {
    Ok,
    Wrong,
    Missing,
}

#[derive(Clone, Debug)]
pub struct Part {
    pub path: PathBuf,
    pub tool: String,
    pub version: String,
    pub commit: String,
    pub sample: String,
    pub assembly: Option<String>,
    pub runtime_s: Option<f64>,
    /// Datenstände, z. B. `IPD-IMGT/HLA 3.62.0`.
    pub data: Vec<(String, String)>,
    pub title: Msg,
    pub notice: Option<Msg>,
    pub findings: Vec<Finding>,
    pub results: Vec<Block>,
    pub quality_ok: Option<bool>,
    pub quality: Vec<Quality>,
    pub meaning: Vec<Msg>,
    pub method: Vec<Msg>,
    pub paper: Option<String>,
    pub validation: Vec<Msg>,
    /// Text und ob die Grenze nur diese Probe betrifft.
    pub limits: Vec<(Msg, bool)>,
    pub references: Vec<Reference>,
    pub checksum: Checksum,
    messages: [HashMap<String, String>; 2],
}

#[derive(Debug, thiserror::Error)]
pub enum ReportError {
    #[error("{0}")]
    Io(#[from] std::io::Error),
    #[error("{path}: {source}")]
    Json {
        path: PathBuf,
        source: serde_json::Error,
    },
    #[error("{path}: schema {found}, expected {SCHEMA}")]
    Schema { path: PathBuf, found: String },
}

/// Wie zwei Proben in einer Aussage übereinstimmen.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Alike {
    Same,
    /// Dieselbe Aussage mit anderen Zahlen, etwa der Zahl der Reads.
    Numbers,
    Different,
}

impl Msg {
    pub fn alike(&self, other: &Msg) -> Alike {
        alike(&self.0, &other.0)
    }
}

impl Finding {
    /// Dieselbe Aussage mit anderer Sicherheit ist nicht dieselbe.
    pub fn alike(&self, other: &Finding) -> Alike {
        if self.certainty != other.certainty {
            return Alike::Different;
        }
        self.text.alike(&other.text)
    }
}

fn number(v: &Value) -> Option<f64> {
    match v {
        Value::Number(n) => n.as_f64(),
        // Fertig gesetzte Zahlen tragen Leerzeichen zwischen den Tausendern.
        Value::String(s) => s.replace(char::is_whitespace, "").parse().ok(),
        _ => None,
    }
}

fn alike(a: &Value, b: &Value) -> Alike {
    if a == b {
        return Alike::Same;
    }
    match (a, b) {
        (Value::Object(x), Value::Object(y)) if x.len() == y.len() => x
            .iter()
            .map(|(k, v)| y.get(k).map_or(Alike::Different, |w| alike(v, w)))
            .max()
            .unwrap_or(Alike::Same),
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => x
            .iter()
            .zip(y)
            .map(|(v, w)| alike(v, w))
            .max()
            .unwrap_or(Alike::Same),
        _ if number(a).is_some() && number(b).is_some() => Alike::Numbers,
        _ => Alike::Different,
    }
}

fn string(v: &Value) -> String {
    v.as_str().unwrap_or_default().to_string()
}

fn list(v: &Value) -> &[Value] {
    v.as_array().map(Vec::as_slice).unwrap_or_default()
}

fn some(v: &Value) -> Option<Msg> {
    (!v.is_null()).then(|| Msg(v.clone()))
}

/// Text oder Liste von Texten, auch als `{"text": …}`.
fn texts(v: &Value) -> Vec<Msg> {
    match v {
        Value::Null => Vec::new(),
        Value::Array(a) => a.iter().flat_map(texts).collect(),
        Value::Object(o) if o.contains_key("text") => texts(&o["text"]),
        _ => vec![Msg(v.clone())],
    }
}

fn messages(v: &Value) -> HashMap<String, String> {
    v.as_str()
        .unwrap_or_default()
        .lines()
        .filter_map(|l| l.split_once(" = "))
        .map(|(k, t)| (k.trim().to_string(), t.to_string()))
        .collect()
}

/// Zahlen einer Zeile; ein einzelner Wert zählt als Zeile mit einem Wert.
fn numbers(v: &Value) -> Vec<f64> {
    match v {
        Value::Array(a) => a.iter().filter_map(Value::as_f64).collect(),
        _ => v.as_f64().into_iter().collect(),
    }
}

fn countable(side: &Value) -> bool {
    list(&side["values"])
        .iter()
        .all(|v| v.is_number() || v.is_null())
}

fn chart(v: &Value) -> Content {
    let kind = match v["type"].as_str() {
        Some("bar") => ChartKind::Bar,
        Some("line") => ChartKind::Line,
        Some("scatter") => ChartKind::Scatter,
        Some("stacked_bar") => ChartKind::StackedBar,
        Some("interval") => ChartKind::Interval,
        other => return Content::Other(other.unwrap_or("?").to_string()),
    };
    // Die Seite mit Zahlen sind die Werte, die andere beschriftet die Zeilen. Beim einfachen
    // Balken stehen die Werte meist auf y, bei anno-wgs wie bei den übrigen Arten auf x.
    let (x, y) = (&v["x"], &v["y"]);
    let (value, row) = match kind {
        ChartKind::Line | ChartKind::Scatter => (y, x),
        ChartKind::Bar if countable(y) => (y, x),
        _ => (x, y),
    };
    let labels = list(&row["values"]);
    let rows = if kind == ChartKind::Interval && !list(&value["values"]).iter().any(Value::is_array)
    {
        vec![Series {
            label: Msg(row["label"].clone()),
            at: None,
            values: numbers(&value["values"]),
        }]
    } else {
        list(&value["values"])
            .iter()
            .enumerate()
            .map(|(i, n)| Series {
                label: Msg(labels.get(i).cloned().unwrap_or(Value::Null)),
                at: labels.get(i).and_then(Value::as_f64),
                values: numbers(n),
            })
            .collect()
    };
    Content::Chart {
        kind,
        value_label: Msg(value["label"].clone()),
        row_label: Msg(row["label"].clone()),
        rows,
    }
}

/// Eine Strecke gleicher Contigs in einem Punktdiagramm: Name, Punkte (Mb, Wert), Beginn und Länge
/// auf der gemeinsamen Achse.
pub struct Stretch<'a> {
    pub name: &'a str,
    pub points: Vec<(f64, f64)>,
    pub start: f64,
    pub len: f64,
}

/// Zerlegt `chr6:12` und reiht die Contigs in der Reihenfolge des Berichts aneinander.
pub fn stretches(rows: &[Series]) -> Vec<Stretch<'_>> {
    let mut out: Vec<Stretch> = Vec::new();
    for r in rows {
        let label = r.label.0.as_str().and_then(|l| l.rsplit_once(':'));
        let Some((name, at)) = label.and_then(|(n, at)| Some((n, at.parse::<f64>().ok()?))) else {
            continue;
        };
        if out.last().is_none_or(|s| s.name != name) {
            let start = out.last().map_or(0.0, |s| s.start + s.len);
            out.push(Stretch {
                name,
                points: Vec::new(),
                start,
                len: 0.0,
            });
        }
        if let Some(s) = out.last_mut() {
            s.len = s.len.max(at + 1.0);
            s.points.extend(r.values.first().map(|v| (at, *v)));
        }
    }
    out
}

fn block(v: &Value) -> Block {
    let content = match v["kind"].as_str() {
        Some("table") => Content::Table {
            columns: list(&v["columns"]).iter().cloned().map(Msg).collect(),
            rows: list(&v["rows"])
                .iter()
                .map(|r| list(r).iter().cloned().map(Msg).collect())
                .collect(),
        },
        Some("chart") => chart(&v["chart"]),
        Some("value") => Content::Value(Msg(v["value"].clone())),
        other => Content::Other(other.unwrap_or("?").to_string()),
    };
    Block {
        id: string(&v["id"]),
        title: Msg(v["title"].clone()),
        content,
    }
}

/// Entfernt Leerraum außerhalb von Zeichenketten: die kompakte Form desselben JSON, ohne Zahlen
/// oder Reihenfolge der Felder anzufassen.
fn compact(json: &str) -> String {
    let mut out = String::with_capacity(json.len());
    let (mut inside, mut escaped) = (false, false);
    for c in json.chars() {
        if inside {
            out.push(c);
            match c {
                _ if escaped => escaped = false,
                '\\' => escaped = true,
                '"' => inside = false,
                _ => {}
            }
        } else if !c.is_whitespace() {
            inside = c == '"';
            out.push(c);
        }
    }
    out
}

fn check(json: &str, checksum: &Value) -> Checksum {
    let Some(expected) = checksum["value"].as_str() else {
        return Checksum::Missing;
    };
    let mut body = compact(json);
    let Some(cut) = body.rfind(",\"checksum\":{") else {
        return Checksum::Missing;
    };
    body.truncate(cut);
    body.push('}');
    let mut crc = flate2::Crc::new();
    crc.update(body.as_bytes());
    if expected.eq_ignore_ascii_case(&format!("{:08x}", crc.sum())) {
        Checksum::Ok
    } else {
        Checksum::Wrong
    }
}

impl Part {
    pub fn load(path: &Path) -> Result<Part, ReportError> {
        let text = std::fs::read_to_string(path).map_err(|e| crate::at(path, e))?;
        Self::parse(path, &text)
    }

    pub fn parse(path: &Path, text: &str) -> Result<Part, ReportError> {
        let v: Value = serde_json::from_str(text).map_err(|source| ReportError::Json {
            path: path.into(),
            source,
        })?;
        if v["schema"] != SCHEMA {
            return Err(ReportError::Schema {
                path: path.into(),
                found: string(&v["schema"]),
            });
        }
        let h = &v["head"];
        let method = &v["method"];
        let paper = &method["paper"];
        // anno-wgs nennt den Stand einer Datei `release`.
        let data = |d: &Value| {
            let version = d["version"].as_str().or(d["release"].as_str());
            (string(&d["name"]), version.unwrap_or_default().to_string())
        };
        Ok(Part {
            path: path.into(),
            tool: string(&h["tool"]),
            version: string(&h["version"]),
            commit: string(&h["commit"]),
            sample: string(&h["sample"]),
            assembly: h["assembly"].as_str().map(str::to_string),
            runtime_s: h["runtime_s"].as_f64(),
            data: match &h["data"] {
                Value::Array(a) => a.iter().map(data).collect(),
                d @ Value::Object(_) => vec![data(d)],
                _ => Vec::new(),
            },
            title: Msg(h["title"].clone()),
            notice: some(&h["notice"]),
            findings: list(&v["findings"])
                .iter()
                .map(|f| {
                    let c = &f["certainty"];
                    Finding {
                        id: string(&f["id"]),
                        text: Msg(f["text"].clone()),
                        certainty: match c["level"].as_str() {
                            Some("certain") => Certainty::Certain,
                            Some("partial") => Certainty::Partial,
                            Some("none") => Certainty::None,
                            _ => Certainty::Unstated,
                        },
                        certainty_text: some(&c["text"]).or_else(|| some(&c["per_copy"])),
                        alternatives: list(&f["alternatives"])
                            .iter()
                            // hla-wgs lässt das nächste Allel leer, wenn es keinen Namen hat.
                            .filter(|a| a["alternative"] != "")
                            .flat_map(texts)
                            .collect(),
                        source: f["source"]["path"]
                            .as_str()
                            .map(|p| (string(&f["source"]["file"]), p.to_string())),
                    }
                })
                .collect(),
            results: list(&v["results"]).iter().map(block).collect(),
            quality_ok: v["quality"]["ok"].as_bool(),
            quality: list(&v["quality"]["items"])
                .iter()
                .map(|q| Quality {
                    label: Msg(q["label"].clone()),
                    value: Msg(q["value"].clone()),
                    requirement: some(&q["requirement"]),
                    ok: q["ok"].as_bool(),
                })
                .collect(),
            meaning: texts(&v["meaning"]),
            method: texts(&method["text"]),
            paper: link(paper).or_else(|| link(method)),
            validation: texts(&v["validation"]),
            limits: list(&v["limits"])
                .iter()
                .map(|l| (Msg(l["text"].clone()), l["sample"] == true))
                .collect(),
            references: list(&v["references"])
                .iter()
                .map(|r| Reference {
                    apa: string(&r["apa"]),
                    url: link(r),
                })
                .collect(),
            checksum: check(text, &v["checksum"]),
            messages: [
                messages(&v["messages"]["en"]),
                messages(&v["messages"]["de"]),
            ],
        })
    }

    /// Setzt einen Text in der gewählten Sprache.
    pub fn text(&self, msg: &Msg, lang: Lang) -> String {
        // „31 %“ bricht nicht zwischen Zahl und Zeichen um.
        self.render(&msg.0, lang).replace(" %", "\u{a0}%")
    }

    fn render(&self, v: &Value, lang: Lang) -> String {
        match v {
            Value::Null => String::new(),
            Value::String(s) => s.clone(),
            Value::Bool(b) => crate::text::text(lang, if *b { "yes" } else { "no" }),
            Value::Array(a) => a
                .iter()
                .map(|x| self.render(x, lang))
                .collect::<Vec<_>>()
                .join(", "),
            Value::Object(o) => {
                let Some(key) = o.get("key").and_then(Value::as_str) else {
                    return v.to_string();
                };
                let map = &self.messages[lang as usize];
                let Some(pattern) = map.get(key).or_else(|| self.messages[0].get(key)) else {
                    return key.to_string();
                };
                self.fill(pattern, o.get("args").unwrap_or(&Value::Null), lang)
            }
            n => n.to_string(),
        }
    }

    /// Ersetzt `{ $name }` in einem Durchgang, damit ein eingesetzter Wert nie selbst als
    /// Platzhalter gelesen wird.
    fn fill(&self, pattern: &str, args: &Value, lang: Lang) -> String {
        let mut out = String::new();
        let mut rest = pattern;
        while let Some(at) = rest.find("{ $") {
            out.push_str(&rest[..at]);
            let tail = &rest[at + 3..];
            let Some(end) = tail.find(" }") else {
                out.push_str(&rest[at..]);
                return out;
            };
            match args.get(&tail[..end]) {
                Some(v) => out.push_str(&self.render(v, lang)),
                None => out.push_str(&rest[at..at + 3 + end + 2]),
            }
            rest = &tail[end + 2..];
        }
        out + rest
    }
}

fn link(v: &Value) -> Option<String> {
    let doi = v["doi"].as_str().filter(|d| !d.is_empty());
    doi.map(|d| {
        format!(
            "https://doi.org/{}",
            d.trim_start_matches("https://doi.org/")
        )
    })
    .or_else(|| v["url"].as_str().map(str::to_string))
    // nur Netzadressen: ein Baustein darf keine lokalen Programme öffnen lassen
    .filter(|u| u.starts_with("https://") || u.starts_with("http://"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_alternative_without_a_name_is_left_out() {
        let text = |name: &str| serde_json::json!({"alternative": name, "text": {"key": "next", "args": {"a": name}}});
        let part = serde_json::json!({
            "schema": SCHEMA,
            "findings": [{"id": "drb1", "text": "x", "alternatives": [text(""), text("DRB1*10:01")]}]
        });
        let part = Part::parse(Path::new("x"), &part.to_string()).unwrap();
        assert_eq!(part.findings[0].alternatives.len(), 1);
    }

    #[test]
    fn statements_of_two_samples() {
        let m = |v: Value| Msg(v);
        let site = |gt: &str, n: u32, snv: &str| {
            m(serde_json::json!({"key":"site","args":{"gt":gt,"n":n,"snv":snv}}))
        };
        let a = site("T/T", 41, "61 253");
        assert_eq!(a.alike(&a), Alike::Same);
        assert_eq!(a.alike(&site("T/T", 36, "9 001")), Alike::Numbers);
        assert_eq!(a.alike(&site("C/T", 41, "61 253")), Alike::Different);
        let none = m(serde_json::json!({"key":"none"}));
        assert_eq!(a.alike(&none), Alike::Different);
        let say = |certainty| Finding {
            id: "x".into(),
            text: a.clone(),
            certainty,
            certainty_text: None,
            alternatives: Vec::new(),
            source: None,
        };
        let sure = say(Certainty::Certain);
        assert_eq!(sure.alike(&sure), Alike::Same);
        assert_eq!(sure.alike(&say(Certainty::None)), Alike::Different);
    }

    #[test]
    fn charts_with_values_on_either_side_and_gaps() {
        let rows = |v: Value| match chart(&v) {
            Content::Chart { kind, rows, .. } => {
                let rows = rows.into_iter().map(|r| (r.label.0, r.at, r.values));
                (kind, rows.collect::<Vec<_>>())
            }
            _ => panic!("kein Diagramm"),
        };
        let words = serde_json::json!(["stop", "missense"]);
        let on_x = serde_json::json!({"type":"bar","x":{"values":[3,4]},"y":{"values":words}});
        let on_y = serde_json::json!({"type":"bar","x":{"values":words},"y":{"values":[3,4]}});
        assert_eq!(rows(on_x.clone()), rows(on_y));
        assert_eq!(rows(on_x).1[1], ("missense".into(), None, vec![4.0]));
        let line =
            serde_json::json!({"type":"line","x":{"values":[1,101]},"y":{"values":[null,7]}});
        let (kind, points) = rows(line);
        assert_eq!(kind, ChartKind::Line);
        assert_eq!(points[0], (1.into(), Some(1.0), vec![]));
        assert_eq!(points[1], (101.into(), Some(101.0), vec![7.0]));
        let places = serde_json::json!(["chr6:0", "chr6:1"]);
        let points =
            serde_json::json!({"type":"scatter","x":{"values":places},"y":{"values":[null,2.5]}});
        let (kind, points) = rows(points);
        assert_eq!(kind, ChartKind::Scatter);
        assert_eq!(points[0], ("chr6:0".into(), None, vec![]));
        assert_eq!(points[1], ("chr6:1".into(), None, vec![2.5]));
    }

    #[test]
    fn contigs_one_after_the_other() {
        let row = |label: &str, values: &[f64]| Series {
            label: Msg(label.into()),
            at: None,
            values: values.to_vec(),
        };
        let rows = [
            row("chr6:0", &[2.0]),
            row("chr6:9", &[]),
            row("ohne Stelle", &[1.0]),
            row("chr13:4", &[3.0]),
        ];
        let all = stretches(&rows);
        let got: Vec<_> = all
            .iter()
            .map(|s| (s.name, s.start, s.len, s.points.clone()))
            .collect();
        let want = [
            ("chr6", 0.0, 10.0, vec![(0.0, 2.0)]),
            ("chr13", 10.0, 5.0, vec![(4.0, 3.0)]),
        ];
        assert_eq!(got, want);
    }

    #[test]
    fn values_are_never_read_as_placeholders() {
        let part = Part::parse(
            Path::new("x"),
            r#"{"schema":"genome.report.v1","messages":{"en":"a = { $x } and { $y }, { $z }","de":""}}"#,
        )
        .unwrap();
        let m = Msg(serde_json::json!({"key":"a","args":{"x":"{ $y }","y":2}}));
        assert_eq!(part.text(&m, Lang::En), "{ $y } and 2, { $z }");
        // fehlt der deutsche Text, erscheint der englische
        assert_eq!(part.text(&m, Lang::De), "{ $y } and 2, { $z }");
        assert_eq!(part.checksum, Checksum::Missing);
    }

    #[test]
    fn only_web_addresses_become_links() {
        assert_eq!(link(&serde_json::json!({"url":"file:///bin/sh"})), None);
        assert_eq!(
            link(&serde_json::json!({"doi":"10.1/x","url":"https://a"})).as_deref(),
            Some("https://doi.org/10.1/x")
        );
    }
}
