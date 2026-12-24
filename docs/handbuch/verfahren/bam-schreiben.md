# BAM lesen und schreiben

Stand: gebaut und geprüft (`gc-io`, `bam.rs`; [Messung](../../bench/M1-bam-rundreise.md);
Ausgabe des Aligners: `gc-align`, `sam.rs`, [Messung](../../bench/M3-kerne-bam.md)).

## Grundlage
BGZF, BAM und CRAM liest und schreibt das eigene Crate
[gc-io](https://github.com/pjlabsdev/gc-io) (reines Rust, eingebunden als `gcio` mit fester
Revision), mit eigenem Deflate-Entpacker und `zlib-rs` zum Packen. BGZF-Blöcke werden über alle
Kerne gepackt und entpackt. Den Kopf als Struktur (`sam::Header`) liefert weiter `noodles`.

Jeder volle Block trägt 65.495 Bytes, Stufe 6: genau wie zuvor mit noodles-bgzf 0.52. So sind
BAMs von `fq2bam`, `sort` und `markdup` byte-gleich zu früheren Läufen; der Test
`same_bytes_as_noodles_writer` vergleicht das für jede Stufe 0 bis 9 mit noodles. Gemessen am
24.12.2026 (Cloud, 4 Kerne, Median aus zwei Läufen):

| Befehl | Eingabe | vorher (noodles) | nachher (gc-io) | Ausgabe |
|---|---|---|---|---|
| `fq2bam` | 248.000 Paare, 10 Mb chr20 | 5,7 bis 6,9 s | 5,2 bis 5,6 s | BAM und BAI byte-gleich |
| `sort` | 1000G chr20, 2,9 Mio Sätze | 4,76 s | 3,65 s | byte-gleich |
| `flagstat` | dieselbe | 0,81 s | 0,46 s | gleich |
| `bam-index` | dieselbe | 0,86 s | 0,48 s | byte-gleich |
| `bam-roundtrip` | dieselbe, 1 Kern | 14,1 s | 11,3 s | Inhalt jetzt gleich samtools |

## Kopf unverändert durchreichen
Beim Neuschreiben einer BAM baut noodles den Kopf aus seinen geparsten Feldern neu auf und ordnet
dabei die Zeilen nach Art (die `@PG`-Kette landet hinter `@SQ`). Die Datensätze bleiben gleich,
die Datei nicht. Für Reproduzierbarkeit und für den Vergleich mit samtools muss der Kopf Byte für
Byte erhalten bleiben. Deshalb gibt es zwei Wege:

- `open` / `create`: geparster Kopf, für Dateien, die Genome selbst neu erzeugt.
- `open_raw` / `create_raw`: der rohe Kopftext wird mitgelesen und unverändert geschrieben
  (Kennung, Textlänge, Text, Referenzliste von Hand nach der SAM-Spezifikation).

Der Test `roundtrip_keeps_header_line_order` hält das fest.

## Zeilen des Aligners direkt als BAM
`genome index sam --bam` schreibt die Zeilen des Aligners ohne Umweg über SAM-Text. Jede Zeile
wird in `gc-align` (`Line::write_bam`) nach Abschnitt 4.2 der SAM-Spezifikation kodiert und als
fertiger Satz an den BGZF-Schreiber gegeben (`write_encoded`). Der Kopf ist derselbe Text wie
bei der SAM-Ausgabe (`create_from_text`).

| Feld | Kodierung |
|---|---|
| Position, Partnerposition | 0-basiert; -1 ohne Ort |
| Behälter (`bin`) | aus Position und Länge auf der Referenz (Abschnitt 5.3); ohne Ort 4680 wie bei samtools |
| CIGAR | je Schritt 32 Bit: Länge und Art (M, I, D, S, H) |
| Basen | 4 Bit je Base (A=1, C=2, G=4, T=8, N=15) |
| Qualitäten | Phred-Wert (ASCII minus 33); ohne Qualitäten 0xFF |
| Zusatzangaben | Text als `Z`; ganze Zahlen im kleinsten passenden Typ, wie samtools |

Ein Read-Name über 254 Zeichen passt nicht in das Längenfeld; der Lauf endet dann mit einer
Meldung statt einer beschädigten Datei.

Geprüft wird die Kodierung von außen: samtools liest die BAM zurück, und das Ergebnis ist Zeile
für Zeile die SAM-Ausgabe desselben Laufs ([Messung](../../bench/M3-kerne-bam.md)). Im CI
macht dasselbe ein Test mit noodles als Leser (`crates/genome/tests/ausrichten.rs`).

## Abschluss
`finish` schreibt die letzten Blöcke und die BGZF-Endmarke. Ohne sie gilt eine BAM als abgeschnitten.

## Kompressionsstufe
Jeder BGZF-Block wird mit Deflate komprimiert, auf allen Kernen zugleich. Die Stufe ist
`DEFAULT_LEVEL` = 6 wie bei samtools; `create_raw_level` und `create_from_text_level` nehmen eine
andere (0 bis 9). `fq2bam` schreibt mit Stufe 3 (`--bam-stufe`, 6 gibt die bisherige Datei). Die Stufe ändert nur die Bytes der Datei, gelesen
ergeben sich dieselben Sätze in derselben Reihenfolge; der Test `level_changes_bytes_not_records`
prüft das und dass Stufe 6 dieselbe Datei ergibt wie die Vorgabe. Im Zusammenführen von `fq2bam`
ist das Komprimieren der größte Teil der Zeit. Gemessen (Simulation über GRCh38, 300.000 Paare,
4 Kerne, 6 Sortierteile):

| Stufe | Zusammenführen | Größe |
|---|---|---|
| 6 | 1,17 s | 47,3 MB |
| 3 | 0,94 s | 48,9 MB (+3,3 %) |
| 1 | 0,63 s | 66,3 MB (+40 %) |

## CRAM als Eingabe
`open_raw` erkennt eine CRAM (3.0 und 3.1, alle Codecs) an ihrer Kennung und liefert ihre Sätze
als fertige BAM-Sätze, wie bei einer BAM. Braucht die CRAM Referenzbasen, nimmt `open_raw_ref`
die FASTA (mit `.fai`), gegen die sie geschrieben wurde; ohne sie endet das Lesen mit
„CRAM braucht die Referenz-FASTA“. Die virtuelle Position ist bei einer CRAM immer 0. Der Test
`cram_input_gives_the_same_records_as_samtools` liest eine kleine CRAM 3.1 und vergleicht die
Sätze mit samtools 1.19.

## Grenzen
CRAM nur lesen, nicht schreiben.

## Literatur
Li et al. 2009; SAM-Spezifikation. Siehe [Literatur](../literatur.md).
