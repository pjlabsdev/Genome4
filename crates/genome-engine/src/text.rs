//! Texte der App in Englisch (Grundsprache) und Deutsch, im Format Fluent.

use fluent_bundle::concurrent::FluentBundle;
use fluent_bundle::{FluentArgs, FluentResource, FluentValue};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

const EN: &str = include_str!("../locales/en.ftl");
const DE: &str = include_str!("../locales/de.ftl");

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Lang {
    #[default]
    En,
    De,
}

impl Lang {
    /// Aus einer Sprachangabe des Systems wie `de-AT` oder `de_DE.UTF-8`; sonst Englisch.
    pub fn from_locale(locale: &str) -> Lang {
        let l = locale.to_ascii_lowercase();
        if l == "de" || l.starts_with("de-") || l.starts_with("de_") {
            Lang::De
        } else {
            Lang::En
        }
    }

    pub fn code(self) -> &'static str {
        match self {
            Lang::En => "en",
            Lang::De => "de",
        }
    }
}

type Bundle = FluentBundle<FluentResource>;

fn bundle(lang: Lang) -> &'static Bundle {
    static B: OnceLock<[Bundle; 2]> = OnceLock::new();
    let all = B.get_or_init(|| {
        [(Lang::En, EN), (Lang::De, DE)].map(|(lang, source)| {
            let id = lang.code().parse().expect("Sprachkennung");
            let mut b = FluentBundle::new_concurrent(vec![id]);
            // Keine unsichtbaren Richtungszeichen um eingesetzte Werte.
            b.set_use_isolating(false);
            let r = FluentResource::try_new(source.to_string())
                .unwrap_or_else(|(_, e)| panic!("{}.ftl: {e:?}", lang.code()));
            b.add_resource(r)
                .unwrap_or_else(|e| panic!("{}.ftl: {e:?}", lang.code()));
            b
        })
    });
    &all[lang as usize]
}

/// Text zu einem Schlüssel. Fehlt er, erscheint der Schlüssel selbst (ein Test verhindert das).
pub fn text(lang: Lang, key: &str) -> String {
    text_args(lang, key, &[])
}

pub fn text_args(lang: Lang, key: &str, args: &[(&str, FluentValue<'_>)]) -> String {
    let b = bundle(lang);
    let Some(pattern) = b.get_message(key).and_then(|m| m.value()) else {
        return key.to_string();
    };
    let mut a = FluentArgs::new();
    for (k, v) in args {
        a.set(*k, v.clone());
    }
    b.format_pattern(pattern, Some(&a), &mut Vec::new())
        .into_owned()
}

/// Alle Schlüssel einer Sprache, für Tests.
pub fn keys(lang: Lang) -> Vec<&'static str> {
    let source = match lang {
        Lang::En => EN,
        Lang::De => DE,
    };
    source
        .lines()
        .filter(|l| l.starts_with(|c: char| c.is_ascii_lowercase()))
        .filter_map(|l| l.split_once('=').map(|(k, _)| k.trim()))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    fn variables(source: &str, key: &str) -> BTreeSet<String> {
        let mut on = false;
        let mut out = BTreeSet::new();
        for line in source.lines() {
            if line.starts_with(|c: char| c.is_ascii_lowercase()) {
                on = line.split_once('=').is_some_and(|(k, _)| k.trim() == key);
            }
            if on {
                for part in line.split('$').skip(1) {
                    out.insert(
                        part.chars()
                            .take_while(|c| c.is_ascii_alphanumeric() || *c == '_')
                            .collect(),
                    );
                }
            }
        }
        out
    }

    #[test]
    fn both_languages_have_the_same_messages_and_variables() {
        let en: BTreeSet<_> = keys(Lang::En).into_iter().collect();
        let de: BTreeSet<_> = keys(Lang::De).into_iter().collect();
        assert_eq!(en.len(), keys(Lang::En).len(), "doppelter Schlüssel in en");
        assert_eq!(de.len(), keys(Lang::De).len(), "doppelter Schlüssel in de");
        assert_eq!(en, de);
        for k in en {
            assert_eq!(variables(EN, k), variables(DE, k), "{k}");
        }
    }

    #[test]
    fn no_dashes_in_texts() {
        for s in [EN, DE] {
            assert!(!s.contains(['\u{2013}', '\u{2014}']));
        }
    }

    #[test]
    fn language_of_the_system() {
        assert_eq!(Lang::from_locale("de_AT.UTF-8"), Lang::De);
        assert_eq!(Lang::from_locale("de-DE"), Lang::De);
        assert_eq!(Lang::from_locale("den"), Lang::En);
        assert_eq!(Lang::from_locale("C"), Lang::En);
    }
}
