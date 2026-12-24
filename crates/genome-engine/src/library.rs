//! Proben und Einstellungen.
//!
//! Eine Probe ist ein Ordner mit `sample.json`; Läufe schreiben in denselben Ordner. Es gibt keine
//! Datenbank daneben: wer den Ordner kopiert, hat alles.

use crate::input::Input;
use crate::run::{self, Run, RunError};
use crate::text::Lang;
use serde::{Deserialize, Serialize};
use std::io;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

pub const SAMPLE_SCHEMA: &str = "genome.sample.v1";
pub const SAMPLE_FILE: &str = "sample.json";
const SETTINGS_FILE: &str = "settings.json";

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Theme {
    #[default]
    System,
    Light,
    Dark,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    /// `None`: Sprache des Systems.
    pub lang: Option<Lang>,
    pub theme: Theme,
    /// Größe von Schrift und Bedienelementen in Prozent; `None`: 100.
    pub size: Option<u16>,
    /// Ordner für neue Proben; `None`: im Datenordner der App.
    pub samples_dir: Option<PathBuf>,
    /// Ordner mit Referenz, Index und Datenbanken; `None`: Vorgabe von `genome`.
    pub data_dir: Option<PathBuf>,
    /// Programm `genome`; `None`: suchen.
    pub program: Option<PathBuf>,
    pub reference: Option<PathBuf>,
    pub threads: Option<usize>,
    /// Menüband eingeklappt.
    pub ribbon_closed: bool,
    /// Seitenleiste „Eigenschaften“ geschlossen.
    pub panel_closed: bool,
    /// Einzeln geöffnete Probenordner außerhalb von `samples_dir`.
    pub extra: Vec<PathBuf>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SampleFile {
    pub schema: String,
    pub name: String,
    /// Sekunden seit 1970 (UTC).
    pub created: u64,
    pub input: Input,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<PathBuf>,
    /// Zuletzt gewählte Werkzeuge; leer: alle.
    #[serde(default)]
    pub tools: Vec<String>,
}

/// Eine Probe, wie die Übersicht sie zeigt.
#[derive(Clone, Debug, PartialEq)]
pub struct Sample {
    pub dir: PathBuf,
    pub name: String,
    /// Fehlt bei einem Lauf, der ohne die App auf der Befehlszeile entstand.
    pub file: Option<SampleFile>,
    pub run: Option<Run>,
    /// `genome run` arbeitet gerade in diesem Ordner.
    pub alive: bool,
    /// Datei vorhanden, aber nicht lesbar.
    pub problem: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NameProblem {
    Empty,
    /// Nur Buchstaben ohne Umlaute, Ziffern, Punkt, Binde- und Unterstrich.
    Characters,
    TooLong,
    /// Unter Windows gesperrter Name wie `CON`.
    Reserved,
    Exists,
}

impl NameProblem {
    pub fn key(self) -> &'static str {
        match self {
            NameProblem::Empty => "name-empty",
            NameProblem::Characters => "name-characters",
            NameProblem::TooLong => "name-too-long",
            NameProblem::Reserved => "name-reserved",
            NameProblem::Exists => "name-exists",
        }
    }
}

/// Zieht den Ordner der App einmal von `old` nach `new` um und gibt den gültigen zurück. Es bleibt
/// beim alten, solange darin eine Analyse läuft oder wenn der Umzug misslingt.
pub fn move_home(old: &Path, new: PathBuf) -> PathBuf {
    if new.exists() || !old.is_dir() {
        return new;
    }
    let samples = std::fs::read_dir(old.join("samples"));
    let busy = samples
        .into_iter()
        .flatten()
        .flatten()
        .any(|e| run::is_alive(&e.path()));
    let parent = new.parent().map_or(Ok(()), std::fs::create_dir_all);
    if busy || parent.is_err() || std::fs::rename(old, &new).is_err() {
        return old.to_path_buf();
    }
    new
}

/// Der Name wird Ordner- und Dateiname, auf allen drei Systemen.
pub fn check_name(name: &str, parent: &Path) -> Result<(), NameProblem> {
    if name.is_empty() {
        return Err(NameProblem::Empty);
    }
    let ok = |c: char| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.');
    if !name.chars().all(ok) || name.starts_with(['.', '-']) || name.ends_with('.') {
        return Err(NameProblem::Characters);
    }
    if name.len() > 64 {
        return Err(NameProblem::TooLong);
    }
    let base = name.split('.').next().unwrap_or("").to_ascii_uppercase();
    let port = |p: &str| {
        base.strip_prefix(p)
            .is_some_and(|n| n.len() == 1 && n != "0" && n.as_bytes()[0].is_ascii_digit())
    };
    if ["CON", "PRN", "AUX", "NUL"].contains(&base.as_str()) || port("COM") || port("LPT") {
        return Err(NameProblem::Reserved);
    }
    if parent.join(name).exists() {
        return Err(NameProblem::Exists);
    }
    Ok(())
}

impl Sample {
    /// Liest einen Ordner. `None`: weder Probe noch Lauf.
    pub fn open(dir: &Path) -> Option<Sample> {
        let mut problem = None;
        // Vor und nach dem Lesen gefragt: beginnt oder endet ein Lauf dazwischen, sähe er sonst für
        // einen Augenblick wie abgestürzt aus.
        let alive = run::is_alive(dir);
        let file = match read_json::<SampleFile>(&dir.join(SAMPLE_FILE)) {
            Ok(f) => f,
            Err(e) => {
                problem = Some(e.to_string());
                None
            }
        };
        let run = match Run::load(dir) {
            Ok(r) => r,
            Err(e @ (RunError::Io(_) | RunError::Json { .. } | RunError::Schema { .. })) => {
                problem.get_or_insert(e.to_string());
                None
            }
        };
        if file.is_none() && run.is_none() && problem.is_none() {
            return None;
        }
        let name = file
            .as_ref()
            .map(|f| f.name.clone())
            .or_else(|| run.as_ref().map(|r| r.sample.clone()))
            .filter(|n| !n.is_empty())
            .or_else(|| dir.file_name().map(|n| n.to_string_lossy().into_owned()))
            .unwrap_or_default();
        Some(Sample {
            alive: alive || run::is_alive(dir),
            dir: dir.to_path_buf(),
            name,
            file,
            run,
            problem,
        })
    }

    /// Die BAM der Probe: die des Laufs, sonst die mitgebrachte.
    pub fn bam(&self) -> Option<PathBuf> {
        let made = self.run.as_ref().and_then(|r| {
            r.steps
                .iter()
                .filter(|s| s.state == run::State::Done)
                .find_map(|s| run::resolve(&self.dir, s.files.bam.as_ref()?))
                .filter(|p| p.is_file())
        });
        made.or_else(|| match self.file.as_ref().map(|f| &f.input) {
            Some(Input::Bam { path }) => Some(path.clone()),
            _ => None,
        })
    }

    /// Der Lauf steht auf „läuft“, aber kein Prozess hält die Sperre: Absturz, Strom oder Platte weg.
    pub fn interrupted(&self) -> bool {
        !self.alive
            && self
                .run
                .as_ref()
                .is_some_and(|r| r.state == run::State::Running)
    }
}

fn read_json<T: serde::de::DeserializeOwned>(path: &Path) -> io::Result<Option<T>> {
    match std::fs::read(path) {
        Ok(b) => serde_json::from_slice(&b)
            .map(Some)
            .map_err(|e| crate::at(path, io::Error::new(io::ErrorKind::InvalidData, e))),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(crate::at(path, e)),
    }
}

pub struct Library {
    /// Ordner der App mit `settings.json`.
    pub home: PathBuf,
    pub settings: Settings,
    /// Warum statt der Einstellungen die Vorgaben gelten.
    pub problem: Option<String>,
}

impl Library {
    /// Öffnet den Datenordner. Unlesbare Einstellungen werden beiseitegelegt, nicht überschrieben.
    pub fn open(home: PathBuf) -> Library {
        let path = home.join(SETTINGS_FILE);
        let (settings, problem) = match read_json(&path) {
            Ok(s) => (s.unwrap_or_default(), None),
            Err(e) => {
                // Gelingt das nicht, meldet es das nächste Sichern.
                let _ = std::fs::rename(&path, home.join("settings.broken.json"));
                (Settings::default(), Some(e.to_string()))
            }
        };
        Library {
            home,
            settings,
            problem,
        }
    }

    pub fn save(&self) -> io::Result<()> {
        std::fs::create_dir_all(&self.home).map_err(|e| crate::at(&self.home, e))?;
        let json = serde_json::to_vec_pretty(&self.settings)?;
        crate::write_atomic(&self.home.join(SETTINGS_FILE), &json)
    }

    pub fn samples_dir(&self) -> PathBuf {
        self.settings
            .samples_dir
            .clone()
            .unwrap_or_else(|| self.home.join("samples"))
    }

    /// Alle Proben, laufende zuerst, dann nach Name.
    pub fn samples(&self) -> Vec<Sample> {
        let mut dirs: Vec<PathBuf> = std::fs::read_dir(self.samples_dir())
            .map(|d| {
                d.flatten()
                    .map(|e| e.path())
                    .filter(|p| p.is_dir())
                    .collect()
            })
            .unwrap_or_default();
        for e in &self.settings.extra {
            if !dirs.contains(e) {
                dirs.push(e.clone());
            }
        }
        let mut out: Vec<Sample> = dirs.iter().filter_map(|d| Sample::open(d)).collect();
        out.sort_by_key(|s| (!s.alive, s.name.to_lowercase(), s.dir.clone()));
        out
    }

    /// Ordner aus den Einstellungen, die gerade nicht da sind, etwa auf einer abgezogenen Platte.
    pub fn missing(&self) -> Vec<PathBuf> {
        let set = self.settings.samples_dir.iter().chain(&self.settings.extra);
        set.filter(|d| !d.is_dir()).cloned().collect()
    }

    /// Nimmt einen einzeln geöffneten Ordner aus der Liste; auf der Platte ändert sich nichts.
    pub fn forget(&mut self, dir: &Path) {
        self.settings.extra.retain(|e| e != dir);
    }

    pub fn create(
        &self,
        name: &str,
        input: Input,
        reference: Option<PathBuf>,
        tools: Vec<String>,
    ) -> io::Result<Sample> {
        let dir = self.samples_dir().join(name);
        // Ist die gewählte Platte nicht da, entstünde der Ordner sonst auf der internen.
        if let Some(d) = self.settings.samples_dir.as_ref().filter(|d| !d.is_dir()) {
            return Err(crate::at(d, io::ErrorKind::NotFound.into()));
        }
        std::fs::create_dir_all(self.samples_dir()).map_err(|e| crate::at(&dir, e))?;
        // `create_dir`: ein vorhandener Ordner wird nie übernommen.
        std::fs::create_dir(&dir).map_err(|e| crate::at(&dir, e))?;
        let file = SampleFile {
            schema: SAMPLE_SCHEMA.into(),
            name: name.into(),
            created: SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map_or(0, |d| d.as_secs()),
            input,
            reference,
            tools,
        };
        if let Err(e) = save_sample(&dir, &file) {
            // Etwa eine volle Platte: der leere Ordner hielte sonst den Namen besetzt.
            let _ = std::fs::remove_file(dir.join(SAMPLE_FILE));
            let _ = std::fs::remove_dir(&dir);
            return Err(e);
        }
        Ok(Sample {
            dir,
            name: name.into(),
            file: Some(file),
            run: None,
            alive: false,
            problem: None,
        })
    }

    /// Nimmt einen vorhandenen Ordner auf. `false`: dort liegt keine Probe.
    pub fn add_folder(&mut self, dir: &Path) -> io::Result<bool> {
        if Sample::open(dir).is_none() {
            return Ok(false);
        }
        let known = dir.parent() == Some(&self.samples_dir())
            || self.settings.extra.iter().any(|e| e == dir);
        if !known {
            self.settings.extra.push(dir.to_path_buf());
            self.save()?;
        }
        Ok(true)
    }
}

pub fn save_sample(dir: &Path, file: &SampleFile) -> io::Result<()> {
    crate::write_atomic(&dir.join(SAMPLE_FILE), &serde_json::to_vec_pretty(file)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Home(PathBuf);
    impl Home {
        fn new(name: &str) -> Home {
            let d = std::env::temp_dir().join(format!("proben {name} {}", std::process::id()));
            let _ = std::fs::remove_dir_all(&d);
            std::fs::create_dir_all(&d).unwrap();
            Home(d)
        }
    }
    impl Drop for Home {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn create_list_and_refuse_a_second_with_the_same_name() {
        let h = Home::new("anlegen");
        let mut lib = Library::open(h.0.clone());
        assert!(lib.samples().is_empty());
        let input = Input::Bam {
            path: h.0.join("a.bam"),
        };
        let s = lib
            .create("HG002", input.clone(), None, vec!["hla".into()])
            .unwrap();
        assert!(!s.alive && !s.interrupted());
        assert!(lib.create("HG002", input.clone(), None, vec![]).is_err());
        assert_eq!(
            check_name("HG002", &lib.samples_dir()),
            Err(NameProblem::Exists)
        );
        let all = lib.samples();
        assert_eq!(all.len(), 1);
        assert_eq!(all[0].file.as_ref().unwrap().tools, ["hla"]);
        assert_eq!(all[0].bam(), Some(h.0.join("a.bam")));
        // außerhalb des Probenordners
        let far = h.0.join("woanders");
        std::fs::create_dir(&far).unwrap();
        assert!(!lib.add_folder(&far).unwrap());
        std::fs::write(
            far.join("run.json"),
            r#"{"schema":"genome.run.v1","sample":"CLI","state":"running"}"#,
        )
        .unwrap();
        assert!(lib.add_folder(&far).unwrap() && lib.add_folder(&far).unwrap());
        let again = Library::open(h.0.clone());
        assert_eq!(again.settings.extra.len(), 1);
        let cli = again
            .samples()
            .into_iter()
            .find(|s| s.name == "CLI")
            .unwrap();
        assert!(cli.interrupted());
    }

    #[test]
    fn a_held_lock_means_the_run_is_alive() {
        let h = Home::new("sperre");
        std::fs::write(
            h.0.join("run.json"),
            r#"{"schema":"genome.run.v1","sample":"A","state":"running"}"#,
        )
        .unwrap();
        let lock = std::fs::File::create(h.0.join(run::LOCK)).unwrap();
        lock.lock().unwrap();
        assert!(Sample::open(&h.0).unwrap().alive);
        lock.unlock().unwrap();
        drop(lock); // Windows verschiebt keinen Ordner mit offener Datei
        let s = Sample::open(&h.0).unwrap();
        assert!(!s.alive && s.interrupted());
    }

    #[test]
    fn broken_files_are_reported_and_settings_kept_aside() {
        let h = Home::new("kaputt");
        std::fs::write(h.0.join("settings.json"), "{").unwrap();
        let lib = Library::open(h.0.clone());
        assert_eq!(lib.settings, Settings::default());
        assert!(h.0.join("settings.broken.json").exists());
        std::fs::write(h.0.join("run.json"), "{").unwrap();
        assert!(
            Sample::open(&h.0)
                .unwrap()
                .problem
                .unwrap()
                .contains("run.json")
        );
    }

    #[test]
    fn names_that_work_on_every_system() {
        let p = Path::new("gibt-es-nicht");
        for ok in ["HG002", "pj_2026-12", "a.b", "COM10", "console"] {
            assert_eq!(check_name(ok, p), Ok(()), "{ok}");
        }
        for bad in ["a b", "ä", "a/b", "..", "-x", "x.", "a\\b", ".x"] {
            assert_eq!(check_name(bad, p), Err(NameProblem::Characters), "{bad}");
        }
        for bad in ["con", "NUL.txt", "lpt1"] {
            assert_eq!(check_name(bad, p), Err(NameProblem::Reserved), "{bad}");
        }
        assert_eq!(check_name("", p), Err(NameProblem::Empty));
        assert_eq!(check_name(&"x".repeat(65), p), Err(NameProblem::TooLong));
    }

    #[test]
    fn the_former_folder_moves_once_and_not_during_a_run() {
        let h = Home::new("umzug");
        let (old, new) = (h.0.join("Genome 4"), h.0.join("Genome4").join("app"));
        assert_eq!(move_home(&old, new.clone()), new, "nichts umzuziehen");
        let sample = old.join("samples").join("HG002");
        std::fs::create_dir_all(&sample).unwrap();
        let lock = std::fs::File::create(sample.join(run::LOCK)).unwrap();
        lock.lock().unwrap();
        assert_eq!(move_home(&old, new.clone()), old);
        lock.unlock().unwrap();
        drop(lock); // Windows verschiebt keinen Ordner mit offener Datei
        assert_eq!(move_home(&old, new.clone()), new);
        assert!(new.join("samples").join("HG002").is_dir() && !old.exists());
        // Steht der neue schon, bleibt ein alter unberührt liegen.
        std::fs::create_dir_all(&old).unwrap();
        assert_eq!(move_home(&old, new.clone()), new);
        assert!(old.is_dir());
    }

    #[test]
    fn folders_that_are_not_there() {
        let h = Home::new("abgezogen");
        let mut lib = Library::open(h.0.clone());
        assert!(lib.missing().is_empty());
        let (far, drive) = (h.0.join("weg"), h.0.join("platte"));
        lib.settings.extra.push(far.clone());
        lib.settings.samples_dir = Some(drive.clone());
        assert_eq!(lib.missing(), [drive.clone(), far.clone()]);
        let input = Input::Bam {
            path: h.0.join("a.bam"),
        };
        assert!(lib.create("HG002", input, None, vec![]).is_err());
        assert!(!drive.exists());
        lib.forget(&far);
        assert_eq!(lib.missing(), [drive]);
    }

    #[test]
    fn settings_that_cannot_be_read_do_not_stop_the_app() {
        let h = Home::new("ordner");
        std::fs::create_dir(h.0.join("settings.json")).unwrap();
        let lib = Library::open(h.0.clone());
        assert!(lib.problem.is_some());
        lib.save().unwrap();
        assert!(Library::open(h.0.clone()).problem.is_none());
    }
}
