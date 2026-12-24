//! `gc-run`: der Ablauf von FASTQ oder BAM bis zum Gesamtbericht.
//!
//! `genome run` startet jedes Werkzeug als eigenes Programm, übersetzt dessen Protokoll in einen
//! gemeinsamen Ereignisstrom und hält den Stand in `run.json` (Schema `genome.run.v1`) fest. Ein
//! Absturz eines Werkzeugs reißt den Lauf nicht mit; ein zweiter Aufruf übernimmt fertige Schritte.

pub mod engine;
pub mod history;
pub mod layout;
pub mod logs;
pub mod model;
pub mod steps;
pub mod tools;

pub use engine::{Options, Outcome, run};
pub use layout::DataDir;
pub use model::{Input, Progress, Run, RunError, State, Step, Text};
