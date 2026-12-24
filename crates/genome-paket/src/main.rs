//! genome-paket: baut Genome 4 mit allen festgelegten Werkzeugen zu einem Paket für das
//! System, auf dem es läuft, und prüft das fertige Archiv. Siehe `docs/handbuch/pakete.md`.

mod archive;
mod build;
mod calls;
mod check;
mod layout;
mod licenses;
mod lock;
mod package;
mod pins;
mod system;

use anyhow::Result;
use clap::{Parser, Subcommand};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "genome-paket",
    version,
    about = "Installationspakete von Genome 4"
)]
struct Cli {
    #[command(subcommand)]
    command: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Alles bauen und packen; der Pfad des Archivs kommt auf die Standardausgabe
    Bauen {
        /// Ordner des Arbeitsbereichs mit tools.json
        #[arg(long, default_value = ".")]
        quelle: PathBuf,
        #[arg(long, default_value = "target/paket")]
        ausgabe: PathBuf,
        /// Fertige Werkzeuge je Commit, für den nächsten Bau
        #[arg(long, default_value = "target/paket-speicher")]
        speicher: PathBuf,
        /// So viele Werkzeuge zugleich bauen
        #[arg(long, default_value_t = 2)]
        zugleich: usize,
        /// Danach alles aus dem Speicher löschen, was dieses Paket nicht braucht (für die CI)
        #[arg(long)]
        aufraeumen: bool,
    },
    /// Fertiges Archiv auspacken, Prüfsummen vergleichen und jedes Programm starten
    Pruefen { archiv: PathBuf },
}

fn main() -> Result<()> {
    match Cli::parse().command {
        Cmd::Bauen {
            quelle,
            ausgabe,
            speicher,
            zugleich,
            aufraeumen,
        } => {
            let archive = package::make(&package::Options {
                root: quelle,
                out: ausgabe,
                cache: speicher,
                parallel: zugleich,
                prune: aufraeumen,
            })?;
            println!("{}", archive.display());
        }
        Cmd::Pruefen { archiv } => check::archive_file(&archiv, &std::env::temp_dir())?,
    }
    Ok(())
}
