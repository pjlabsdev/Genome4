//! `genome run` starten und abbrechen.
//!
//! Der Lauf ist ein eigener Prozess und überlebt das Schließen der App. Wiedergefunden wird er
//! über die Sperre `run.lock` ([`crate::run::is_alive`]), nicht über eine Prozessnummer, die das
//! System nach einem Neustart anders vergeben kann.

use crate::input::Input;
use std::ffi::OsString;
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};

/// Ausgabe des Programms auf stdout und stderr; hier steht der Grund, wenn schon der Start scheitert.
pub const OUTPUT: &str = "run.output.txt";
/// Legt die App diese Datei an, bricht `genome run` ab und löscht sie.
pub const CANCEL: &str = "run.cancel";

#[derive(Clone, Debug)]
pub struct Launch {
    pub program: PathBuf,
    pub sample: String,
    pub dir: PathBuf,
    pub input: Input,
    pub reference: Option<PathBuf>,
    pub data_dir: Option<PathBuf>,
    pub threads: Option<usize>,
    /// Leer: alle verfügbaren Werkzeuge.
    pub tools: Vec<String>,
}

impl Launch {
    pub fn args(&self) -> Vec<OsString> {
        let mut a: Vec<OsString> = vec!["run".into()];
        let mut add = |k: &str, v: OsString| a.extend([k.into(), v]);
        add("--sample", self.sample.clone().into());
        add("--out", self.dir.clone().into());
        match &self.input {
            Input::Fastq { r1, r2 } => {
                add("--fastq1", r1.into());
                add("--fastq2", r2.into());
            }
            Input::Bam { path } => add("--bam", path.into()),
            Input::Cram { path } => add("--cram", path.into()),
        }
        if let Some(r) = &self.reference {
            add("--ref", r.into());
        }
        if let Some(d) = &self.data_dir {
            add("--data-dir", d.into());
        }
        if let Some(n) = self.threads {
            add("--threads", n.to_string().into());
        }
        if !self.tools.is_empty() {
            add("--tools", self.tools.join(",").into());
        }
        a
    }

    /// Startet den Lauf losgelöst von der App. Ein laufender Lauf im selben Ordner ist ein Fehler.
    pub fn start(&self) -> io::Result<Child> {
        if crate::run::is_alive(&self.dir) {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("{}: a run is already active", self.dir.display()),
            ));
        }
        std::fs::create_dir_all(&self.dir).map_err(|e| crate::at(&self.dir, e))?;
        // Ein alter Abbruchwunsch darf den neuen Lauf nicht treffen.
        match std::fs::remove_file(self.dir.join(CANCEL)) {
            Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(e),
            _ => {}
        }
        let out = File::create(self.dir.join(OUTPUT))?;
        let mut c = quiet_command(&self.program);
        c.args(self.args())
            .stdin(Stdio::null())
            .stdout(out.try_clone()?)
            .stderr(out);
        #[cfg(unix)]
        {
            // Eigene Prozessgruppe: Strg+C im Terminal der App trifft den Lauf nicht.
            use std::os::unix::process::CommandExt;
            c.process_group(0);
        }
        c.spawn().map_err(|e| crate::at(&self.program, e))
    }
}

/// Bittet den Lauf in diesem Ordner, sauber aufzuhören.
pub fn cancel(dir: &Path) -> io::Result<()> {
    std::fs::write(dir.join(CANCEL), b"")
}

pub fn cancel_requested(dir: &Path) -> bool {
    dir.join(CANCEL).exists()
}

/// Ein Befehl, der unter Windows kein Konsolenfenster öffnet.
pub(crate) fn quiet_command(program: &Path) -> Command {
    #[allow(unused_mut)]
    let mut c = Command::new(program);
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NEW_PROCESS_GROUP: u32 = 0x0000_0200;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        c.creation_flags(CREATE_NEW_PROCESS_GROUP | CREATE_NO_WINDOW);
    }
    c
}

/// Sucht das Programm `genome`: Einstellung, dann neben der App, dann im Suchpfad.
pub fn find_program(setting: Option<&Path>) -> Option<PathBuf> {
    if let Some(p) = setting {
        return p.is_file().then(|| p.to_path_buf());
    }
    let name = format!("genome{}", std::env::consts::EXE_SUFFIX);
    let beside = std::env::current_exe()
        .ok()
        .and_then(|e| Some(e.parent()?.join(&name)));
    let path = std::env::var_os("PATH").unwrap_or_default();
    beside
        .into_iter()
        .chain(
            std::env::split_paths(&path)
                .filter(|d| d.is_absolute())
                .map(|d| d.join(&name)),
        )
        .find(|p| p.is_file())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arguments_as_agreed_with_genome_run() {
        let l = Launch {
            program: "genome".into(),
            sample: "HG002".into(),
            dir: "aus gabe".into(),
            input: Input::Fastq {
                r1: "a 1.fq".into(),
                r2: "a 2.fq".into(),
            },
            reference: None,
            data_dir: Some("daten".into()),
            threads: Some(8),
            tools: vec!["fq2bam".into(), "hla".into()],
        };
        let a: Vec<String> = l
            .args()
            .into_iter()
            .map(|s| s.into_string().unwrap())
            .collect();
        assert_eq!(
            a,
            [
                "run",
                "--sample",
                "HG002",
                "--out",
                "aus gabe",
                "--fastq1",
                "a 1.fq",
                "--fastq2",
                "a 2.fq",
                "--data-dir",
                "daten",
                "--threads",
                "8",
                "--tools",
                "fq2bam,hla"
            ]
        );
    }

    #[test]
    fn a_missing_program_names_its_path() {
        let dir = std::env::temp_dir().join(format!("start-{}", std::process::id()));
        let l = Launch {
            program: dir.join("gibt-es-nicht"),
            sample: "x".into(),
            dir: dir.clone(),
            input: Input::Bam {
                path: "x.bam".into(),
            },
            reference: None,
            data_dir: None,
            threads: None,
            tools: vec![],
        };
        let e = l.start().unwrap_err();
        assert!(e.to_string().contains("gibt-es-nicht"), "{e}");
        std::fs::remove_dir_all(dir).unwrap();
    }
}
