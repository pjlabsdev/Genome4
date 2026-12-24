//! Ein Berichtsteil (`genome.report.v1`): lesen, Prüfsumme prüfen, Texte auflösen.

use std::path::Path;

use anyhow::{Context, Result, bail};
use serde_json::Value;

pub const SCHEMA: &str = "genome.report.v1";

pub struct Part {
    pub value: Value,
    /// Prüfsumme im Teil passt zu seinem Inhalt; `None`, wenn keine angegeben ist
    pub intact: Option<bool>,
}

impl Part {
    pub fn load(path: &Path) -> Result<Part> {
        let raw = std::fs::read_to_string(path).with_context(|| path.display().to_string())?;
        Part::parse(&raw).with_context(|| path.display().to_string())
    }

    pub fn parse(raw: &str) -> Result<Part> {
        let value: Value = serde_json::from_str(raw)?;
        if value["schema"] != SCHEMA {
            bail!("kein Berichtsteil {SCHEMA}: schema ist {}", value["schema"]);
        }
        let intact = value["checksum"]["value"]
            .as_str()
            .map(|want| crc32(compact_without(raw, "checksum").as_bytes()) == want);
        Ok(Part { value, intact })
    }

    /// Alle Meldungen einer Sprache; fehlt sie, die andere.
    pub fn messages(&self, de: bool) -> &str {
        let m = &self.value["messages"];
        let (first, second) = if de { ("de", "en") } else { ("en", "de") };
        m[first]
            .as_str()
            .or_else(|| m[second].as_str())
            .unwrap_or("")
    }
}

pub fn crc32(bytes: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(bytes);
    format!("{:08x}", c.sum())
}

/// Der JSON-Text ohne Leerraum und ohne das Feld `key` der obersten Ebene. Bewusst am Text statt
/// am eingelesenen Wert: So bleibt die Reihenfolge der Felder, auf der die Prüfsumme beruht.
fn compact_without(raw: &str, key: &str) -> String {
    let mut out: Vec<u8> = Vec::with_capacity(raw.len());
    let needle = format!("\"{key}\":");
    let (mut depth, mut in_string, mut escaped) = (0usize, false, false);
    // Beginn des laufenden Feldes der obersten Ebene in `out`
    let mut field = 0usize;
    let cut = |out: &mut Vec<u8>, field: usize| {
        let body = if out.get(field) == Some(&b',') {
            field + 1
        } else {
            field
        };
        if out[body..].starts_with(needle.as_bytes()) {
            out.truncate(field);
        }
    };
    for &b in raw.as_bytes() {
        if in_string {
            out.push(b);
            if escaped {
                escaped = false;
            } else if b == b'\\' {
                escaped = true;
            } else if b == b'"' {
                in_string = false;
            }
            continue;
        }
        match b {
            b' ' | b'\n' | b'\r' | b'\t' => continue,
            b'"' => in_string = true,
            b'{' | b'[' => {
                depth += 1;
                if depth == 1 {
                    out.push(b);
                    field = out.len();
                    continue;
                }
            }
            b'}' | b']' => {
                if depth == 1 {
                    cut(&mut out, field);
                }
                depth = depth.saturating_sub(1);
            }
            b',' if depth == 1 => {
                cut(&mut out, field);
                field = out.len();
                if out.last() == Some(&b'{') {
                    // Das entfernte Feld stand vorne: Das nächste beginnt ohne Komma.
                    continue;
                }
            }
            _ => {}
        }
        out.push(b);
    }
    String::from_utf8(out).unwrap_or_default()
}

/// Text zu `{key, args}` aus den Meldungen (Fluent, eine Zeile je Meldung).
pub fn resolve(messages: &str, t: &Value) -> String {
    let Some(key) = t["key"].as_str() else {
        return plain(t);
    };
    let Some(found) = messages
        .lines()
        .find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = ")))
    else {
        return format!("[{key}]");
    };
    let mut s = found.to_string();
    if let Some(args) = t["args"].as_object() {
        for (k, v) in args {
            let v = if v.is_object() {
                resolve(messages, v)
            } else {
                plain(v)
            };
            s = s.replace(&format!("{{ ${k} }}"), &v);
        }
    }
    s
}

fn plain(v: &Value) -> String {
    match v {
        Value::Null => String::new(),
        Value::String(s) => s.clone(),
        // Rohwerte wie 1.0320754716981133 liest niemand; der genaue Wert steht im Berichtsteil.
        Value::Number(n) if n.to_string().split('.').nth(1).is_some_and(|d| d.len() > 4) => {
            let x = n.as_f64().unwrap_or_default();
            if x.abs() >= 0.001 {
                format!("{x:.3}")
            } else {
                format!("{x:.2e}")
            }
        }
        other => other.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checksum_is_read_from_the_text_in_its_own_field_order() {
        let body = r#"{"schema":"genome.report.v1","b":[1,{"checksum":"in , }"}],"a":"x \" , y"}"#;
        let crc = crc32(body.as_bytes());
        let pretty = format!(
            "{{\n  \"schema\": \"genome.report.v1\",\n  \"b\": [ 1, {{ \"checksum\": \"in , }}\" }} ],\n  \"a\": \"x \\\" , y\",\n  \"checksum\": {{ \"algorithm\": \"crc32\", \"value\": \"{crc}\" }}\n}}\n"
        );
        assert_eq!(compact_without(&pretty, "checksum"), body);
        assert_eq!(Part::parse(&pretty).unwrap().intact, Some(true));
        let changed = pretty.replace("[ 1,", "[ 2,");
        assert_eq!(Part::parse(&changed).unwrap().intact, Some(false));
        // Das Feld kann auch vorne oder in der Mitte stehen.
        assert_eq!(
            compact_without(r#"{ "k": 1, "a": 2, "b": 3 }"#, "k"),
            r#"{"a":2,"b":3}"#
        );
    }

    #[test]
    fn texts_take_arguments_and_nested_messages() {
        let m = "a = { $n } of { $what }\nb = reads\n";
        let t = serde_json::json!({"key": "a", "args": {"n": 3, "what": {"key": "b"}}});
        assert_eq!(resolve(m, &t), "3 of reads");
        assert_eq!(resolve(m, &serde_json::json!({"key": "c"})), "[c]");
        assert_eq!(resolve(m, &serde_json::json!(4.5)), "4.5");
    }
}
