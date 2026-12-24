//! Die Seite des Gesamtberichts: eine Datei mit eingebetteter Schrift, Deutsch und Englisch
//! umschaltbar ohne JavaScript, hell und dunkel, Druck auf A4 mit Seitenzahlen.

use serde_json::Value;

use crate::part::resolve;
use crate::{Both, Chapter, Part, Report, chart};

const CSS: &str = include_str!("seite/seite.css");
const FONT400: &[u8] = include_bytes!("seite/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("seite/plex-mono-500.woff2");
/// So viele Kernaussagen je Werkzeug stehen in der Zusammenfassung; alle stehen im Kapitel.
const SUMMARY: usize = 4;
/// Längere Tabellen sind zugeklappt.
const LONG_TABLE: usize = 25;

pub fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let at = |i: usize| u32::from(*c.get(i).unwrap_or(&0));
        let n = at(0) << 16 | at(1) << 8 | at(2);
        for i in 0..4 {
            o.push(if i <= c.len() {
                A[(n >> (18 - 6 * i) & 63) as usize] as char
            } else {
                '='
            });
        }
    }
    o
}

/// Eine Sprache der Seite.
struct Lang {
    de: bool,
}

impl Lang {
    fn t<'a>(&self, en: &'a str, de: &'a str) -> &'a str {
        if self.de { de } else { en }
    }

    fn b<'a>(&self, b: &'a Both) -> &'a str {
        if self.de { &b.1 } else { &b.0 }
    }

    fn state(&self, s: &Value) -> String {
        let id = s.as_str().unwrap_or_default();
        let text = match id {
            "done" => self.t("done", "fertig"),
            "failed" => self.t("failed", "fehlgeschlagen"),
            "skipped" => self.t("not run", "nicht gelaufen"),
            "cancelled" => self.t("cancelled", "abgebrochen"),
            "running" => self.t("running", "läuft"),
            _ => self.t("waiting", "wartet"),
        };
        format!("<span class=\"st {}\">{text}</span>", esc(id))
    }

    fn duration(&self, v: &Value) -> String {
        let Some(s) = v.as_f64() else {
            return "–".into();
        };
        let s = s.round() as u64;
        match s {
            0..60 => format!("{s} s"),
            60..3600 => format!("{} min {:02} s", s / 60, s % 60),
            _ => format!("{} h {:02} min", s / 3600, s % 3600 / 60),
        }
    }
}

fn str_of(v: &Value) -> &str {
    v.as_str().unwrap_or_default()
}

fn items(v: &Value) -> &[Value] {
    v.as_array().map_or(&[], Vec::as_slice)
}

/// Verweis auf eine Datei neben dem Bericht.
fn href(path: &str) -> String {
    let mut o = String::new();
    for b in path.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'/' | b'.' | b'-' | b'_') {
            o.push(b as char);
        } else {
            o.push_str(&format!("%{b:02X}"));
        }
    }
    o
}

fn level(f: &Value) -> &'static str {
    match str_of(&f["certainty"]["level"]) {
        "certain" => "certain",
        "partial" => "partial",
        _ => "none",
    }
}

fn finding(p: &Part, f: &Value, l: &Lang) -> String {
    let lv = level(f);
    let hint = match lv {
        "certain" => l.t("certain", "sicher"),
        "partial" => l.t("partly certain", "teilweise sicher"),
        _ => l.t("not certain", "nicht sicher"),
    };
    // Unsicheres steht auch als Wort da: Ein Punkt allein geht im Druck und beim Überfliegen unter.
    let (label, word) = if lv == "certain" {
        (hint, String::new())
    } else {
        ("", format!(" <span class=\"unsure\">{hint}</span>"))
    };
    let role = if label.is_empty() {
        "aria-hidden=\"true\"".to_string()
    } else {
        format!("role=\"img\" aria-label=\"{label}\" title=\"{label}\"")
    };
    format!(
        "<li><i class=\"lv {lv}\" {role}></i>{}{word}</li>",
        esc(&resolve(p.messages(l.de), &f["text"]))
    )
}

fn cell(p: &Part, v: &Value, l: &Lang) -> String {
    match v {
        Value::Null => "–".into(),
        Value::Bool(b) => if *b {
            l.t("yes", "ja")
        } else {
            l.t("no", "nein")
        }
        .into(),
        Value::Array(a) => a
            .iter()
            .map(|x| cell(p, x, l))
            .collect::<Vec<_>>()
            .join(", "),
        _ => esc(&resolve(p.messages(l.de), v)),
    }
}

fn table(p: &Part, t: &Value, l: &Lang) -> String {
    let columns = items(&t["columns"]);
    let rows = items(&t["rows"]);
    // Eine Spalte steht rechts, wenn alle ihre Werte Zahlen sind.
    let numeric: Vec<bool> = (0..columns.len())
        .map(|i| !rows.is_empty() && rows.iter().all(|r| r[i].is_number() || r[i].is_null()))
        .collect();
    let class = |i: usize| {
        if numeric.get(i) == Some(&true) {
            " class=\"n\""
        } else {
            ""
        }
    };
    let mut o = format!(
        "<div class=\"panel\"><table{}><thead><tr>",
        if columns.len() > 5 {
            " class=\"wide\""
        } else {
            ""
        }
    );
    for (i, c) in columns.iter().enumerate() {
        o.push_str(&format!("<th{}>{}</th>", class(i), cell(p, c, l)));
    }
    o.push_str("</tr></thead><tbody>");
    for r in rows {
        o.push_str("<tr>");
        for (i, v) in items(r).iter().enumerate() {
            let text = cell(p, v, l);
            // Allelnamen und Zahlen bleiben ganz, nur lange Listen und Sätze brechen um.
            if text.chars().count() <= 24 && !text.contains(' ') {
                o.push_str(&format!(
                    "<td{}><span class=\"nw\">{text}</span></td>",
                    class(i)
                ));
            } else if text.split(' ').any(|w| w.chars().count() > 30) {
                // Lange Bezeichnungen (HGVS mit eingefügter Folge) dürfen mitten im Wort umbrechen.
                o.push_str(&format!("<td class=\"lg\">{text}</td>"));
            } else {
                o.push_str(&format!("<td{}>{text}</td>", class(i)));
            }
        }
        o.push_str("</tr>");
    }
    o.push_str("</tbody></table></div>");
    o
}

fn result(p: &Part, x: &Value, l: &Lang) -> String {
    let m = p.messages(l.de);
    let title = esc(&resolve(m, &x["title"]));
    match str_of(&x["kind"]) {
        "table" => {
            let n = items(&x["rows"]).len();
            if n > LONG_TABLE {
                return format!(
                    "<details><summary><b>{title}</b><span class=\"c\">{n} {}</span></summary>{}</details>",
                    l.t("rows", "Zeilen"),
                    table(p, x, l)
                );
            }
            format!("<h3>{title}</h3>{}", table(p, x, l))
        }
        "chart" => {
            // Beschriftungen dürfen Verweise auf Texte sein.
            let mut c = x["chart"].clone();
            for axis in ["x", "y"] {
                for v in c[axis]["values"].as_array_mut().into_iter().flatten() {
                    if v["key"].is_string() {
                        *v = Value::from(resolve(m, v));
                    }
                }
            }
            let c = &c;
            let name = |v: &Value| resolve(m, &v["label"]);
            match chart::svg(c, &name(&c["x"]), &name(&c["y"])) {
                Some(svg) => {
                    format!("<h3>{title}</h3><div class=\"panel fig\">{svg}</div>")
                }
                // Lieber die Daten zeigen als ein Diagramm still weglassen.
                None => format!(
                    "<h3>{title}</h3><p class=\"note\">{}: {}</p>",
                    l.t("data of the chart", "Daten des Diagramms"),
                    esc(&c.to_string())
                ),
            }
        }
        "value" => format!(
            "<h3>{title}</h3><div class=\"panel prose\"><p>{}</p></div>",
            cell(p, &x["value"], l)
        ),
        other => format!(
            "<h3>{title}</h3><p class=\"note\">{} {}</p>",
            l.t(
                "This report cannot show results of the kind",
                "Dieser Bericht kann Ergebnisse dieser Art nicht zeigen:"
            ),
            esc(other)
        ),
    }
}

fn quality(p: &Part, l: &Lang) -> String {
    let m = p.messages(l.de);
    let rows: String = items(&p.value["quality"]["items"])
        .iter()
        .map(|q| {
            let mark = match q["ok"].as_bool() {
                Some(true) => format!("<span class=\"ok\">{}</span>", l.t("met", "erfüllt")),
                Some(false) => {
                    format!("<span class=\"warn\">{}</span>", l.t("not met", "nicht erfüllt"))
                }
                None => String::new(),
            };
            let unit = str_of(&q["unit"]);
            format!(
                "<tr><td>{}</td><td class=\"n\">{}{}</td><td class=\"note\">{}</td><td class=\"nw\">{mark}</td></tr>",
                esc(&resolve(m, &q["label"])),
                cell(p, &q["value"], l),
                esc(unit),
                esc(&resolve(m, &q["requirement"]))
            )
        })
        .collect();
    if rows.is_empty() {
        return String::new();
    }
    format!(
        "<h3>{}</h3><div class=\"panel\"><table><tbody>{rows}</tbody></table></div>",
        l.t("Run quality", "Qualität des Laufs")
    )
}

/// Texte aus einer Liste; die Einträge sind Meldungen oder tragen sie unter `text`.
fn prose(p: &Part, list: &Value, l: &Lang) -> String {
    items(list)
        .iter()
        .map(|x| {
            let t = if x["text"].is_object() { &x["text"] } else { x };
            format!("<li>{}</li>", esc(&resolve(p.messages(l.de), t)))
        })
        .collect()
}

fn warnings_of(r: &Report, id: &str, l: &Lang) -> String {
    r.warnings
        .iter()
        .filter(|w| w.0 == id)
        .map(|w| format!("<div class=\"alert\">{}</div>", esc(l.b(&w.1))))
        .collect()
}

fn anchor(c: &Chapter, l: &Lang) -> String {
    format!("{}-{}", esc(&c.id), if l.de { "de" } else { "en" })
}

fn chapter(r: &Report, c: &Chapter, l: &Lang) -> String {
    let mut o = format!(
        "<section class=\"chap{}\" id=\"{}\"><h2 class=\"t\">{}</h2>",
        if c.part.is_some() { "" } else { " none" },
        anchor(c, l),
        esc(l.b(&c.name))
    );
    let mut info = vec![esc(&format!(
        "{} {}",
        str_of(&c.step["tool"]),
        str_of(&c.step["version"])
    ))];
    if let Some(p) = &c.part {
        for d in items(&p.value["head"]["data"]) {
            let name = resolve(p.messages(l.de), &d["name"]);
            let version = resolve(p.messages(l.de), &d["version"]);
            // Manche Werkzeuge nennen den Namen in der Fassung noch einmal.
            info.push(esc(&if version.starts_with(&name) {
                version
            } else {
                format!("{name} {version}")
            }));
        }
    }
    if let Some(h) = c.step["files"]["html"].as_str() {
        info.push(format!(
            "<a href=\"{}\">{}</a>",
            href(h),
            l.t("full page of the tool", "ganze Seite des Werkzeugs")
        ));
    }
    o.push_str("<p class=\"kv\">");
    for i in info.iter().filter(|i| !i.trim().is_empty()) {
        o.push_str(&format!("<span>{i}</span>"));
    }
    o.push_str("</p>");
    o.push_str(&warnings_of(r, &c.id, l));
    if let Some(p) = &c.part {
        let found: String = items(&p.value["findings"])
            .iter()
            .map(|f| finding(p, f, l))
            .collect();
        if !found.is_empty() {
            o.push_str(&format!(
                "<h3>{}</h3><div class=\"panel\"><ul class=\"find\">{found}</ul></div>",
                l.t("Key findings", "Kernaussagen")
            ));
        }
        let meaning = prose(p, &p.value["meaning"], l);
        if !meaning.is_empty() {
            o.push_str(&format!(
                "<h3>{}</h3><div class=\"panel prose\"><ul>{meaning}</ul></div>",
                l.t("Meaning", "Bedeutung")
            ));
        }
        for x in items(&p.value["results"]) {
            o.push_str(&result(p, x, l));
        }
        o.push_str(&quality(p, l));
        // Grenzen, die nur diese Probe betreffen, stehen offen; der Rest ist zugeklappt.
        let limits = &p.value["limits"];
        let own: Vec<Value> = items(limits)
            .iter()
            .filter(|x| x["sample"] == true)
            .cloned()
            .collect();
        if !own.is_empty() {
            o.push_str(&format!(
                "<h3>{}</h3><div class=\"panel prose\"><ul>{}</ul></div>",
                l.t("Limits of this sample", "Grenzen dieser Probe"),
                prose(p, &Value::Array(own), l)
            ));
        }
        o.push_str(&format!(
            "<h3>{}</h3>",
            l.t(
                "Method, validation, limits",
                "Methode, Validierung, Grenzen"
            )
        ));
        let general: Vec<Value> = items(limits)
            .iter()
            .filter(|x| x["sample"] != true)
            .cloned()
            .collect();
        let method = &p.value["method"];
        let m = p.messages(l.de);
        for (title, body) in [
            (
                l.t("Method", "Methode"),
                [&method["text"], &method["paper"]["text"]]
                    .iter()
                    .filter(|t| t.is_object())
                    .map(|t| format!("<li>{}</li>", esc(&resolve(m, t))))
                    .collect::<String>(),
            ),
            (
                l.t("Validation", "Validierung"),
                prose(p, &p.value["validation"], l),
            ),
            (
                l.t("Limits", "Grenzen"),
                prose(p, &Value::Array(general), l),
            ),
        ] {
            if !body.is_empty() {
                o.push_str(&format!(
                    "<details><summary><b>{title}</b></summary><div class=\"prose\"><ul>{body}</ul></div></details>"
                ));
            }
        }
    }
    o.push_str("</section>");
    o
}

/// Literatur aller Teile ohne Doppelte, nach DOI oder Adresse, sonst nach dem Text.
fn references(r: &Report) -> String {
    let mut seen = std::collections::BTreeMap::new();
    for p in r.chapters.iter().filter_map(|c| c.part.as_ref()) {
        for x in items(&p.value["references"]) {
            let apa = str_of(&x["apa"]);
            let link = match x["doi"].as_str() {
                Some(d) => format!("https://doi.org/{d}"),
                None => str_of(&x["url"]).to_string(),
            };
            let key = if link.is_empty() { apa } else { &link }.to_lowercase();
            seen.entry(key).or_insert_with(|| (apa.to_string(), link));
        }
    }
    let mut list: Vec<_> = seen.into_values().collect();
    list.sort_by_key(|x| x.0.to_lowercase());
    list.iter()
        .map(|(apa, link)| {
            // Nur Webadressen werden verlinkt; alles andere bleibt Text.
            let l = if link.starts_with("https://") || link.starts_with("http://") {
                format!(" <a href=\"{0}\">{0}</a>", esc(link))
            } else {
                String::new()
            };
            format!("<li>{}{l}</li>", esc(apa))
        })
        .collect()
}

fn body(r: &Report, l: &Lang) -> String {
    let run = &r.run;
    let steps = items(&run["steps"]);
    let sample = esc(str_of(&run["sample"]));
    let mut o = format!(
        "<main class=\"l-{0}\" lang=\"{0}\"><div class=\"ruo\">{1}</div><div class=\"eyebrow\">{2}</div><h1>{sample}</h1>",
        if l.de { "de" } else { "en" },
        l.t("Research use only", "Nur für Forschung"),
        l.t("Genome report", "Genombericht"),
    );
    o.push_str(&format!(
        "<p class=\"lede\">{}</p>",
        l.t(
            "This report puts together the results of the single tools and computes nothing itself. It is not a diagnosis; medical decisions need a physician and a laboratory test.",
            "Dieser Bericht stellt die Ergebnisse der einzelnen Werkzeuge zusammen und rechnet selbst nichts. Er ist keine Diagnose; medizinische Entscheidungen brauchen eine Ärztin oder einen Arzt und einen Labortest."
        )
    ));
    let files = items(&run["input"]["files"])
        .iter()
        .map(|f| {
            str_of(&f["path"])
                .rsplit(['/', '\\'])
                .next()
                .unwrap_or_default()
                .to_string()
        })
        .collect::<Vec<_>>()
        .join(", ");
    let day = str_of(&run["started"]).get(..10).unwrap_or_default();
    o.push_str(&format!(
        "<div class=\"head\"><div class=\"w2\"><span>{}</span><b>{}</b></div><div><span>{}</span><b>{}</b></div><div><span>{}</span><b>{}</b></div></div>",
        l.t("Input", "Eingabe"),
        esc(&files),
        l.t("Assembly", "Referenz"),
        esc(run["assembly"].as_str().unwrap_or(l.t("see the tools", "siehe Werkzeuge"))),
        l.t("Date", "Datum"),
        esc(day),
    ));

    if !r.warnings.is_empty() {
        o.push_str(&format!(
            "<h2>{}</h2><div class=\"panel\">",
            l.t("Please note", "Bitte beachten")
        ));
        for (id, t) in &r.warnings {
            let name = r
                .chapters
                .iter()
                .find(|c| c.id == *id)
                .map(|c| {
                    format!(
                        "<b><a href=\"#{}\">{}</a></b>",
                        anchor(c, l),
                        esc(l.b(&c.name))
                    )
                })
                .unwrap_or_default();
            o.push_str(&format!(
                "<div class=\"sum\">{name}<ul><li class=\"warn\">{}</li></ul></div>",
                esc(l.b(t))
            ));
        }
        o.push_str("</div>");
    }

    o.push_str(&format!(
        "<h2>{}</h2><div class=\"panel\">",
        l.t("Summary", "Zusammenfassung")
    ));
    let mut any = false;
    for c in &r.chapters {
        let Some(p) = &c.part else { continue };
        let all = items(&p.value["findings"]);
        if all.is_empty() {
            continue;
        }
        any = true;
        let mut list: String = all.iter().take(SUMMARY).map(|f| finding(p, f, l)).collect();
        if all.len() > SUMMARY {
            let unsure = all[SUMMARY..]
                .iter()
                .filter(|f| level(f) != "certain")
                .count();
            let note = if unsure > 0 {
                format!(
                    " <span class=\"unsure\">{unsure} {}</span>",
                    l.t("of them not fully certain", "davon nicht ganz sicher")
                )
            } else {
                String::new()
            };
            list.push_str(&format!(
                "<li><a href=\"#{}\">{} {}</a>{note}</li>",
                anchor(c, l),
                all.len() - SUMMARY,
                l.t("more in the chapter", "weitere im Kapitel")
            ));
        }
        o.push_str(&format!(
            "<div class=\"sum\"><b><a href=\"#{}\">{}</a></b><ul>{list}</ul></div>",
            anchor(c, l),
            esc(l.b(&c.name))
        ));
    }
    if !any {
        o.push_str(&format!(
            "<p class=\"note\">{}</p>",
            l.t("No results.", "Keine Ergebnisse.")
        ));
    }
    o.push_str("</div>");

    o.push_str(&format!(
        "<h2>{}</h2><div class=\"panel\"><table><thead><tr><th>{}</th><th>{}</th><th>{}</th><th class=\"n\">{}</th></tr></thead><tbody>",
        l.t("Steps and versions", "Schritte und Fassungen"),
        l.t("Step", "Schritt"),
        l.t("Program", "Programm"),
        l.t("State", "Stand"),
        l.t("Time", "Dauer"),
    ));
    for s in steps.iter().filter(|s| s["id"] != "report") {
        let name = esc(if l.de {
            str_of(&s["name"]["de"])
        } else {
            str_of(&s["name"]["en"])
        });
        let name = match s["files"]["html"].as_str() {
            Some(h) => format!("<a href=\"{}\">{name}</a>", href(h)),
            None => name,
        };
        o.push_str(&format!(
            "<tr><td class=\"g\">{name}</td><td>{} {}</td><td>{}</td><td class=\"n\">{}</td></tr>",
            esc(str_of(&s["tool"])),
            esc(str_of(&s["version"])),
            l.state(&s["state"]),
            l.duration(&s["seconds"]),
        ));
    }
    o.push_str("</tbody></table></div>");

    for c in &r.chapters {
        o.push_str(&chapter(r, c, l));
    }
    let refs = references(r);
    if !refs.is_empty() {
        o.push_str(&format!(
            "<section class=\"chap\"><h2 class=\"t\">{}</h2><div class=\"panel prose\"><ul>{refs}</ul></div></section>",
            l.t("References", "Literatur")
        ));
    }
    o.push_str(&format!(
        "<footer><p>Genome {} · PJ Labs · {} {}</p></footer></main>",
        esc(str_of(&run["version"])),
        l.t("run", "Lauf"),
        esc(str_of(&run["run"]))
    ));
    o
}

/// Erste Sprache: `GENOME_LANG`, sonst `LANG`; Englisch, wenn nichts Deutsch sagt.
fn german_first() -> bool {
    ["GENOME_LANG", "LANG"]
        .iter()
        .find_map(|v| std::env::var(v).ok().filter(|s| !s.is_empty()))
        .is_some_and(|s| s.to_ascii_lowercase().starts_with("de"))
}

pub(crate) fn page(r: &Report) -> String {
    page_in(r, german_first())
}

pub(crate) fn page_in(r: &Report, de_first: bool) -> String {
    let css = CSS
        .replace("F400", &b64(FONT400))
        .replace("F500", &b64(FONT500));
    let sample = esc(str_of(&r.run["sample"]));
    let on = |x: bool| if x { " checked" } else { "" };
    format!(
        "<!DOCTYPE html>\n<html lang=\"{}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>Genome · {sample}</title>\n<style>{css}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}>\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> Genome</div><nav class=\"seg lang\"><label for=\"L-en\">English</label><label for=\"L-de\">Deutsch</label></nav></div></header>\n{}\n{}\n</body></html>\n",
        if de_first { "de" } else { "en" },
        on(!de_first),
        on(de_first),
        body(r, &Lang { de: false }),
        body(r, &Lang { de: true }),
    )
}
