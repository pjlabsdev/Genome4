# Daten der Genom-Karte

Stand: gebaut (`genome-engine`, Module `genes` und `reads`).

Die Karte zeigt nur, was in Dateien steht. Sie rechnet keine Befunde.

## Gene und Chromosomen

`bench/karte/build_genes.py` baut aus zwei öffentlichen Quellen zwei gepackte Tabellen, die im
Programm stecken:

- Gene aus GENCODE v49 (GRCh38): 19.419 Einträge. Je Gen ein Transkript, MANE Select, sonst
  Ensembl canonical. Aufgenommen sind proteinkodierende Gene, HLA- und KIR-Gene auch als Pseudogen
  und die Gene des Mitochondriums.
- Zytobanden der UCSC (GRCh38): 863 Banden.

Für GRCh37 gibt es noch keine Karte. Eine BAM mit anderen Contig-Längen als GRCh38 wird mit einem
Hinweis abgelehnt, statt an falschen Stellen gezeigt.

## Suche

Gesucht wird nach Genname (genauer Treffer, dann Anfang, dann Teil des Namens) und nach Orten wie
`chr19:44,905,781-44,909,393`, `19:44905796` oder `chr6`.

## Abdeckung und Lesungen

| Zoomstufe | Quelle | Was gezeigt wird |
|---|---|---|
| ganzes Chromosom | Index `.bai` | gepackte Datenmenge je 16.384 Basen; das ist ein Anhalt, keine Abdeckung, und so beschriftet |
| bis 500.000 Basen | BAM | Abdeckung je Stelle |
| bis 60.000 Basen | BAM | zusätzlich einzelne Lesungen, höchstens 50.000 |

In die Abdeckung zählen Lesungen ohne die Flags nicht ausgerichtet, sekundär, Qualitätsprüfung nicht
bestanden und Duplikat, und nur Basen aus `M`, `=` und `X`. Abweichungen von der Referenz stammen aus
dem Feld `MD` der Lesung; fehlt es, sagt die Karte das.

## Nachweis

`crates/genome-engine/tests/echte_daten.rs` liest einen Ausschnitt von GIAB HG002 um *APOE* (60x).
Abdeckung, Basenzahlen je Stelle und Abweichungen sind dort gleich denen von htslib (pysam). Die
Solldaten und ihre Herkunft stehen in `crates/genome-engine/tests/daten/README.md`.
