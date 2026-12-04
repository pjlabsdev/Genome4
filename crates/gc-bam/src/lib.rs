//! BAM-Datensätze verarbeiten: sortieren, Duplikate markieren, Index bauen.

pub mod fingerprint;
pub mod flagstat;
pub mod header;
pub mod index;
pub mod markdup;
pub mod qc;
pub mod readqc;
pub mod sort;

pub use flagstat::{Counts, FlagStats};
pub use header::{sorted_header, with_coordinate_order, with_program_line};
pub use index::{Bai, BaiBuilder};
pub use markdup::{DupMarker, DupOptions, DupStats, OpticalRule};
pub use qc::{BamQc, ContigQc, HistSummary};
pub use readqc::ReadQc;
pub use sort::{SortOptions, SortStats, Sorter, sort_key};
