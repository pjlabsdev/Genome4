//! Werkzeugliste aus `genome tools --json`.

use crate::run::Text;
use serde::Deserialize;
use std::path::Path;

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Missing {
    pub name: Text,
    #[serde(alias = "size")]
    pub bytes: Option<u64>,
    /// Befehl, der das Fehlende lädt oder baut.
    pub command: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize)]
#[serde(default)]
pub struct Tool {
    pub id: String,
    pub name: Text,
    /// Name des Programms, das den Schritt rechnet.
    pub tool: String,
    pub version: Option<String>,
    pub available: bool,
    pub inputs: Vec<String>,
    pub needs: Vec<String>,
    pub missing: Vec<Missing>,
}

impl Tool {
    pub fn accepts(&self, input: &str) -> bool {
        self.inputs.is_empty() || self.inputs.iter().any(|i| i == input)
    }
}

/// Die Ausgabe ist eine Liste oder eine Hülle mit `tools` bzw. `result.tools`.
pub fn parse(json: &[u8]) -> Result<Vec<Tool>, serde_json::Error> {
    let v: serde_json::Value = serde_json::from_slice(json)?;
    let list = [&v["tools"], &v["result"]["tools"], &v["result"], &v]
        .into_iter()
        .find(|x| x.is_array())
        .unwrap_or(&v);
    serde::Deserialize::deserialize(list)
}

#[derive(Debug, thiserror::Error)]
pub enum ToolsError {
    #[error("{0}")]
    Io(#[from] std::io::Error),
    #[error("genome tools --json: {0}")]
    Exit(String),
    #[error("genome tools --json: {0}")]
    Json(#[from] serde_json::Error),
}

/// Fragt das Programm. Dauert kurz; die App ruft es in einem eigenen Faden.
pub fn query(program: &Path, data_dir: Option<&Path>) -> Result<Vec<Tool>, ToolsError> {
    let mut c = crate::launch::quiet_command(program);
    c.args(["tools", "--json"]);
    if let Some(d) = data_dir {
        c.arg("--data-dir").arg(d);
    }
    let out = c.output().map_err(|e| crate::at(program, e))?;
    if !out.status.success() {
        let text = String::from_utf8_lossy(&out.stderr);
        let first = text.lines().find(|l| !l.trim().is_empty());
        return Err(ToolsError::Exit(
            first.unwrap_or(&out.status.to_string()).to_string(),
        ));
    }
    Ok(parse(&out.stdout)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn list_and_envelope() {
        let list = r#"[{"id":"hla","name":{"en":"HLA typing","de":"HLA-Typisierung"},"available":false,
            "inputs":["bam"],"missing":[{"name":"IPD-IMGT/HLA","bytes":45000000,"command":"x"}]}]"#;
        for text in [
            list.to_string(),
            format!(r#"{{"schema":"genome.tools.v1","tools":{list}}}"#),
            format!(r#"{{"schema":"genome.tools.v1","result":{{"tools":{list}}}}}"#),
        ] {
            let t = parse(text.as_bytes()).unwrap();
            assert_eq!(t[0].id, "hla");
            assert!(t[0].accepts("bam") && !t[0].accepts("cram"));
            assert_eq!(t[0].missing[0].bytes, Some(45_000_000));
        }
        assert!(parse(b"{}").is_err());
    }
}
