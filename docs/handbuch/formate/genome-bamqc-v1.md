# Überblick über eine BAM `genome.bamqc.v1`

Stand: gebaut (`genome bam-bericht`, `genome fq2bam`).

Eine JSON-Datei `<name>.bamqc.json` neben der BAM. Aus ihr wird die HTML-Seite gesetzt; jede Zahl
der Seite steht hier. Sie hat die gemeinsame [Hülle](ergebnis-huelle.md) aller Ausgaben:
`schema` (`genome.bamqc.v1`), `tool` (`genome`), `version` und `result`. Die Felder unten liegen
unter `result`. Verteilungen stehen dünn besetzt als `[[wert, anzahl], ...]`.

| Feld | Inhalt |
|---|---|
| `datei` | `bam`, `bytes`, `bai`, `bai_bytes` |
| `kopf` | `hd` (Felder der `@HD`-Zeile), `contigs`, `laenge` (Basen aller `@SQ`), `gruppen` (je Art: `gruppe`, `contigs`, `laenge`), `lesegruppen` und `programme` (Felder der `@RG`- und `@PG`-Zeilen), `kommentare` |
| `saetze` | `gesamt`; `bestanden` und `nicht_bestanden` mit den Feldern von [flagstat](../werkzeuge/flagstat.md); `hauptzeilen_ohne_ort` |
| `tags` | je Zusatzfeld `tag` und `saetze` (Datensätze, die es tragen), absteigend |
| `mapq` | `verteilung`, `reads`, `anteil_ab_20`, `anteil_0`, `anteil_60` (genau MAPQ 60; Hauptzeilen mit Ort ohne Duplikate) |
| `insertgroesse` | `kennzahlen` (`n`, `mittel`, `streuung`, `median`, `p05`, `p95` bis `max`), `ueber_max`, `max` (2.000), `verteilung` |
| `read_laenge` | `kennzahlen`, `verteilung` (Hauptzeilen; jede Länge einzeln bis 16 Mb) |
| `qualitaet` | `basen`, `mittel`, `anteil_q30` (Hauptzeilen) |
| `fehler` | `ausgerichtete_basen` (M, =, X), `fehlpaarungen` (NM minus I und D), `rate`, `nm_summe`, `rate_wie_samtools` (NM je M+I über alle Sätze mit Ort außer Nebenzeilen, Duplikate und ergänzende Alignments eingeschlossen, wie `samtools stats`), `saetze_mit_nm`, `insertierte_basen`, `deletierte_basen`, `soft_clip_basen` |
| `abdeckung.autosomen` | `laenge`, `mittel`, `median`, `p05`, `p95`, `anteil_ab` (`1`, `10`, `20`, `30`), `verteilung` (Stellen je Abdeckung bis `max` = 1.000) |
| `abdeckung` | `fach_basen` (100.000), `schwellen`, `geschlecht` (`x_zu_autosomen`, `y_zu_autosomen` (Mittel), `x_ueblich`, `y_ueblich` (übliche Abdeckung, daraus die Deutung; `null`, wenn nicht bestimmbar), `deutung`: `XY`, `XX`, `unklar`, `unbekannt`; ohne Abdeckung der Autosomen keine Verhältnisse und `unbekannt`), `gekuerzte_stuecke` |
| `abdeckung.contigs[]` | `name`, `gruppe`, `laenge`, `reads` (Hauptzeilen mit Ort), `duplikate`, `basen`, `mittel`, `stellen_ab` (Stellen mit ≥ 1, 10, 20, 30x), `mapq_mittel`; für Chromosomen 1 bis 22, X, Y, M zusätzlich je Fach von 100.000 Basen `faecher` (Summe der Abdeckung), `faecher_reads` (Hauptzeilen mit Ort nach ihrem Anfang), `faecher_duplikate`, `faecher_mapq0` (Hauptzeilen ohne Duplikate mit MAPQ 0) und `verteilung` (Stellen je Abdeckung bis 1.000) |
| `lesequalitaet` | nicht mit `GC_LESEQUALITAET=0` und nicht mit `--ohne-bericht`, siehe [Lesequalität](../verfahren/lesequalitaet.md): `quelle`; `reads[]` je erstem und zweitem Read mit `reads`, `basen`, `zyklen`, `je_zyklus[]` (`basen`, `q_mittel`, `q_p10`, `q_p25`, `q_median`, `q_p75`, `q_p90`, Anteile `a`, `c`, `g`, `t`, `n`), `mittlere_qualitaet` (Verteilung), `gc_prozent` (Verteilung), `adapter[]` (`name`, `anfang`, `reads`, `anteil_bis_zyklus[]`), `telomer_wiederholungen` (Verteilung), `telomerisch_ab_k`, `gc_48_52`; `telomer` mit `verfahren`, `k`, `laenge_kb` |
| `fingerabdruck` | nicht mit `GC_FINGERABDRUCK=0` und nicht mit `--ohne-bericht`, siehe [Fingerabdruck](../verfahren/fingerabdruck.md): `verfahren`, `quelle`, `stellen`, `mindesttiefe`, `mediantiefe` (Stellen mit Reads), `genotypen` (je Stelle `0`, `1`, `2` oder `.`, in der Reihenfolge der Stellenliste), `autosomen` und `x` mit `bestimmt`, `gemischt_anteil`; `herkunft[]` (`population`, `anteil`); `verunreinigung` mit `anteil`, `an_herkunft_angepasst` und `mit_gesamtfrequenz` (je `anteil`, `log_likelihood_abstand`, `stellen`), `lesefehler`, `hoechsttiefe` |
| `lauf` | nur mit Protokoll von `fq2bam`, sonst `null`: `version`, `lauf`, `beginn`, `ende`, `befehl`, `parameter`, `system`, `ergebnis` (das ganze Ergebnis von `FQ2BAM.FERTIG`), `adapter`, `polyg`, `speicherplan`, `ausrichten` |

Arten der Contigs (`gruppe`): `autosom`, `geschlecht`, `mito`, `decoy` (Name endet auf
`_decoy`), `alt` (`_alt`), `hla` (`HLA-…`), `ebv`, `unplatziert` (`chrUn…`, `…_random`),
`andere`.

Neue Felder können hinzukommen; vorhandene ändern ihre Bedeutung nicht.
