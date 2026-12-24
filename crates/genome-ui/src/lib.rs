//! Oberfläche von Genome 4 (Programm `genome-app`).
//!
//! Die Crate zeichnet und nimmt Eingaben an. Proben, Läufe und Berichte liest `genome-engine`;
//! gerechnet wird nur im Programm `genome`, das als eigener Prozess läuft.

mod actions;
mod app;
mod command;
mod compare;
mod data;
mod file;
mod format;
mod icons;
mod map;
mod new_sample;
mod panel;
mod report;
mod ribbon;
mod sample;
mod settings;
mod summary;
mod theme;
mod variants;
mod widgets;
mod window;
pub mod work;

pub use app::App;
pub use window::viewport;
