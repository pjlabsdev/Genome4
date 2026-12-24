//! BAM-Datensätze verarbeiten: sortieren, Duplikate markieren, Index bauen.

pub mod header;
pub mod index;
pub mod markdup;
pub mod sort;

pub use header::{sorted_header, with_coordinate_order, with_program_line};
pub use index::{Bai, BaiBuilder};
pub use markdup::{DupMarker, DupOptions, DupStats, OpticalRule};
// Zählen der Probenqualität: dieselbe Crate wie das Werkzeug qc-wgs, damit beide gleich zählen.
pub use qc_wgs::{
    BamQc, ContigQc, Counts, FlagStats, HistSummary, ReadCounter, ReadQc, fingerprint, qc, readqc,
};
pub use sort::{SortOptions, SortStats, Sorter, sort_key};
