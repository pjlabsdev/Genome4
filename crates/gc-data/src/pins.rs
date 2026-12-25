//! Feste Stände: jede Quelle mit Adresse, Größe und SHA-256. Eine neue Fassung kommt nur über
//! eine Änderung hier ins Programm, nie von selbst.

use crate::reference::Spec;

/// Eine Datei, die unverändert geladen wird.
pub struct FilePin {
    pub name: &'static str,
    pub url: &'static str,
    pub bytes: u64,
    pub sha256: &'static str,
}

/// Eine Quelle der Referenz. Die Prüfung läuft über den Inhalt ([`REFERENCE`]), nicht über die
/// geladene Datei, deshalb ist die Größe hier nur zum Fortsetzen und für den Fortschritt da.
pub struct RefSource {
    pub url: &'static str,
    pub bytes: Option<u64>,
}

pub const REF_VERSION: &str = "GCA_000001405.15 GRCh38 no_alt plus hs38d1";
pub const REFERENCE: Spec = Spec {
    contigs: include_str!("../data/grch38-hs38d1.contigs.tsv"),
    bytes: 3_157_546_955,
    sha256: "1a8ef26f6ec9effdec3cf48275b93249ea29d5f69c61196b02f0371078a38b9c",
};
pub const REF_SOURCES: &[RefSource] = &[
    RefSource {
        url: "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz",
        bytes: Some(874_637_925),
    },
    // enthält dieselben Contigs und dazu ALT und HLA, unkomprimiert
    RefSource {
        url: "https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa",
        bytes: Some(3_263_683_042),
    },
];
/// Größte Quelle, für die Platzprüfung.
pub const REF_SOURCE_BYTES: u64 = 3_263_683_042;

/// Indexformat 2, Variante `standard`. Der Bau ist auf jedem System byte-gleich.
pub const INDEX_VERSION: &str = "gcfm 2 standard";
pub const INDEX_BYTES: u64 = 7_764_429_866;
pub const INDEX_SHA256: &str = "dca37bc908b9bd4754980b6f10ad0669c7b3134e3d4e18173fc07db16f9591cf";

pub const HLA_VERSION: &str = "IPD-IMGT/HLA 3.66.0";
/// ANHIG/IMGTHLA, Zweig 3660
macro_rules! imgt {
    ($file:literal) => {
        concat!(
            "https://raw.githubusercontent.com/ANHIG/IMGTHLA/b2055ea33ef464781b9e8ecab20b275b6704f878/",
            $file
        )
    };
}
/// pjlabsdev/hla-wgs, derselbe Stand wie in `tools.json`
macro_rules! hla_wgs {
    ($file:literal) => {
        concat!(
            "https://raw.githubusercontent.com/pjlabsdev/hla-wgs/0c1f500fbb095e2ca87320f8cbe9303a6f159a6e/data/",
            $file
        )
    };
}
pub const HLA_DAT_ZIP: FilePin = FilePin {
    name: "hla.dat.zip",
    url: imgt!("hla.dat.zip"),
    bytes: 45_493_793,
    sha256: "509dd60b30666e70b217ec499f10d27a575427c5015da601e0ac5269182840fd",
};
pub const HLA_FREQ: FilePin = FilePin {
    name: "freq_1000g_2field.json",
    url: hla_wgs!("freq_1000g_2field.json"),
    bytes: 12_821,
    sha256: "6ef0bca282f7ad893233736b878f7c21c6d20059456f3572b98c376c612d6deb",
};
/// Dateien, die unverändert neben die gebaute Datenbank gehören. Die Maske schreibt hla-wgs ab Format 3
/// selbst; eine beigelegte alte würde sie überschreiben.
pub const HLA_BESIDE: &[FilePin] = &[
    FilePin {
        name: "hla_nom_g.txt",
        url: imgt!("wmda/hla_nom_g.txt"),
        bytes: 528_207,
        sha256: "20c6a57f7701cfa4563894f4a46cca9806fe1e1c3145a2604b4b9993b6ce66a7",
    },
    FilePin {
        name: "hla_nom_p.txt",
        url: imgt!("wmda/hla_nom_p.txt"),
        bytes: 474_818,
        sha256: "e6a5c77385ed52522875f65daa0841f1a092be2adf14230cfca3db48be7af5b0",
    },
    FilePin {
        name: "rel_dna_ser.txt",
        url: imgt!("wmda/rel_dna_ser.txt"),
        bytes: 1_049_951,
        sha256: "4708ae3e6f74720a422d8e49682546e2612194e501c4671ad67e0b07deee3b57",
    },
    FilePin {
        name: "rel_ser_ser.txt",
        url: imgt!("wmda/rel_ser_ser.txt"),
        bytes: 1_997,
        sha256: "4c821ce7fc6900dc4c6d9be6cb6dd343224c66f7e8d4a9a405a23c1c9040bde4",
    },
];

pub const KIR_VERSION: &str = "IPD-KIR 2.16.0";
/// Stand, in dem kir-wgs seine Datenbank baut; kir-wgs nennt ihn nicht selbst. 2: 31 Einträge, die
/// vor dem Ende aufhören, sind ergänzt (kir-wgs b8007fd). Erhöhen, wenn sich der Bau ändert.
pub const KIR_FORMAT: &str = "kir-wgs Datenbank 2";
/// ANHIG/IPDKIR, Zweig 2160
pub const KIR_DAT: FilePin = FilePin {
    name: "kir.dat",
    url: "https://raw.githubusercontent.com/ANHIG/IPDKIR/43c57a645507fcc1381e314593934937a707e11e/kir.dat",
    bytes: 37_689_863,
    sha256: "8dbea0bb96298c5641e71def584b7f57c02b5d439eced20ea6b2272b8e8ef134",
};
