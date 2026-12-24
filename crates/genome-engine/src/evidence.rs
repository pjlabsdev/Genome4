//! Messwerte hinter einem Befund: der Abschnitt der Ergebnisdatei, auf den `source` zeigt, so wie
//! das Werkzeug ihn geschrieben hat.

use serde_json::Value;
use std::path::{Component, Path};

/// Mehr Zeilen helfen beim Lesen nicht mehr; der Rest steht in der Datei.
const MOST: usize = 24;

#[derive(Clone, Debug, PartialEq)]
pub enum Measured {
    Text(String),
    Number(f64),
    Flag(bool),
    /// Liste mit so vielen Einträgen.
    Entries(usize),
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Evidence {
    /// Name des Felds und sein Wert; der Name ist leer, wenn die Quelle ein einzelner Wert ist.
    pub values: Vec<(String, Measured)>,
    /// Stelle auf GRCh38, wenn das Werkzeug sie nennt.
    pub pos_grch38: Option<u32>,
}

/// `None`: Datei fehlt, ist kein JSON oder hat die Stelle nicht.
pub fn load(folder: &Path, file: &str, path: &str) -> Option<Evidence> {
    let name = Path::new(file);
    let inside = |c| matches!(c, Component::Normal(_));
    if !name.components().all(inside) {
        return None;
    }
    let bytes = std::fs::read(folder.join(name)).ok()?;
    let all: Value = serde_json::from_slice(&bytes).ok()?;
    let v = find(&all, path)?;
    let values = match v {
        Value::Object(o) => o
            .iter()
            .filter_map(|(k, v)| Some((k.replace('_', " "), measured(v)?)))
            .take(MOST)
            .collect(),
        v => vec![(String::new(), measured(v)?)],
    };
    let pos = v["pos_grch38"].as_u64();
    Some(Evidence {
        values,
        pos_grch38: pos.and_then(|p| u32::try_from(p).ok()),
    })
}

/// Pfade wie `genes[0]` oder `kiv2_alleles.smaller`.
fn find<'a>(all: &'a Value, path: &str) -> Option<&'a Value> {
    path.split(['.', '[', ']'])
        .filter(|k| !k.is_empty())
        .try_fold(all, |v, k| match v {
            Value::Array(a) => a.get(k.parse::<usize>().ok()?),
            v => v.get(k),
        })
}

fn measured(v: &Value) -> Option<Measured> {
    Some(match v {
        Value::Null => return None,
        Value::Bool(b) => Measured::Flag(*b),
        Value::Number(n) => Measured::Number(n.as_f64()?),
        Value::String(s) if s.is_empty() => return None,
        Value::String(s) => Measured::Text(s.clone()),
        Value::Array(a) => {
            let plain = |v: &Value| match v {
                Value::String(s) => Some(s.clone()),
                Value::Number(n) => Some(n.to_string()),
                _ => None,
            };
            match a.iter().map(plain).collect::<Option<Vec<_>>>() {
                Some(list) if (1..=6).contains(&list.len()) => Measured::Text(list.join(", ")),
                _ => Measured::Entries(a.len()),
            }
        }
        // Eine Gruppe ohne ihren Inhalt sagt nichts.
        Value::Object(_) => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_source_of_a_finding_is_read_as_written() {
        let dir = std::env::temp_dir().join(format!("beleg-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = r#"{"kiv2":{"low":34.67},"sites":[{"id":"rs429358","pos_grch38":44908684,"gq":99,
            "pl":[0,123,1701],"note":null,"ok":true,"group":{"a":1},"reads":[{},{}]}]}"#;
        std::fs::write(dir.join("x.json"), text).unwrap();
        let e = load(&dir, "x.json", "sites[0]").unwrap();
        assert_eq!(e.pos_grch38, Some(44_908_684));
        let get = |k: &str| e.values.iter().find(|v| v.0 == k).map(|v| &v.1);
        assert_eq!(get("gq"), Some(&Measured::Number(99.0)));
        assert_eq!(get("pl"), Some(&Measured::Text("0, 123, 1701".into())));
        assert_eq!(get("ok"), Some(&Measured::Flag(true)));
        assert_eq!(get("reads"), Some(&Measured::Entries(2)));
        assert_eq!((get("note"), get("group")), (None, None));
        let one = load(&dir, "x.json", "kiv2.low").unwrap();
        assert_eq!(one.values, [(String::new(), Measured::Number(34.67))]);
        assert_eq!(load(&dir, "x.json", "sites[1]"), None);
        assert_eq!(load(&dir, "../x.json", "kiv2"), None);
        assert_eq!(load(&dir, "fehlt.tsv", "kiv2"), None);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
