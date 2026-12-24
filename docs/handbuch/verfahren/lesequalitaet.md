# Lesequalität und Telomere

Stand: gebaut in `fq2bam` und `bam-bericht` (2026-12-04), Teil des späteren Werkzeugs qc-wgs.
Gegen FastQC 0.12.1 geprüft (siehe Messung); Vergleich mit TelSeq 0.0.2 offen.

## Zweck
Wie gut die Reads selbst sind, bevor sie ausgerichtet werden: die Teile von FastQC, die für
Genome zählen, und eine Schätzung der Telomerlänge wie TelSeq. Beides kommt ohne Referenz aus
und läuft im selben Durchgang wie das Ausrichten, damit kein eigener Lauf über die FASTQ nötig
ist.

## Verfahren
In `fq2bam` zählt ein eigener Faden jeden Block von Reads, nachdem er ausgerichtet ist, und
zwar während schon der nächste Block ausgerichtet wird. Bis b78b935 zählte er während desselben
Blocks, und der Block wartete am Ende auf ihn; am Mac kostete das bei gleicher Rechenzeit
etwa 12 % Wanduhr (10 Mio. HG002-Paare, je 5 Läufe in beiden Reihenfolgen, Median Ausrichten
320 s ohne und 362 s mit Zählen). `GC_QC_JE_BLOCK=1` stellt das alte Verhalten her; die
Ausgabe ist in beiden Fällen gleich. Gezählt werden die Reads so, wie sie zum Ausrichten gehen; mit `--trimmen` also nach dem
Trimmen. `bam-bericht` zählt dieselben Reads aus den Hauptzeilen der BAM (jeder Read hat genau
eine), Reads auf dem Gegenstrang werden dafür zurück umgedreht. Beide Wege ergeben dieselbe
Datei; ein Test prüft das.
Erste und zweite Reads eines Paars werden getrennt gezählt. Teilstände werden addiert, das
Ergebnis hängt nicht von der Zahl der Kerne ab. Quelltext: `src/readqc.rs` der Crate
[qc-wgs](https://github.com/pjlabsdev/qc-wgs).

| Teil | wie FastQC-Modul | gezählt |
|---|---|---|
| Qualität je Zyklus | Per base sequence quality | Verteilung der Phred-Werte je Zyklus; daraus Mittel, 10., 25., 50., 75., 90. Perzentil (kleinster Wert, bei dem der Anteil erreicht ist) |
| Basen je Zyklus | Per base sequence content, Per base N content | Anteile A, C, G, T, N je Zyklus |
| Qualität je Read | Per sequence quality scores | mittlere Qualität je Read, abgerundet wie FastQC |
| GC je Read | Per sequence GC content | Reads je ganzem Prozent GC. Ein Read mit g von n Basen G oder C steht für den Bereich (g ± 0,5) / n und wird anteilig auf die Prozente verteilt, die der Bereich überdeckt. Ohne das entsteht bei fester Read-Länge ein Kamm (bei 148 Basen bekommen manche Prozente zwei mögliche Werte, andere einen). FastQC glättet aus demselben Grund, mit anderen Gewichten |
| Adapter | Adapter Content | erste Fundstelle der ersten 12 Basen jedes Adapters aus der FastQC-Liste (Illumina Universal, Small RNA 3' und 5', Nextera, PolyA, PolyG), dazu der Anfang des MGI/DNBSEQ-Adapters; als Anteil der Reads bis zu jedem Zyklus |

Zyklen über 500 zählen im letzten Fach. Nicht übernommen sind die FastQC-Module zu
Duplikaten (das leistet [Duplikate markieren](duplikate-markieren.md) genauer an der Ausrichtung),
überrepräsentierten Sequenzen und k-meren; sie folgen, wenn eine Messung sie braucht.

### Telomere
Wie TelSeq (Ding et al. 2014): je Read die Zahl nicht überlappender Vorkommen von `TTAGGG`
und von `CCCTAA`, das größere zählt. Ein Read mit mindestens k = 7 Wiederholungen gilt als
telomerisch. Die Länge in kb ist

`telomerische Reads / Reads mit 48 bis 52 % GC × 332.720.800 / 46 / 1000`.

332.720.800 sind die Basen des Genoms mit diesem GC-Anteil, 46 die Chromosomenenden (beides
Konstanten aus TelSeq). TelSeq ist für Reads von 100 Basen geeicht; bei 150 Basen ist die
Schätzung als relativ zu lesen, bis die Messung gegen Proben mit bekannter Telomerlänge
vorliegt.

## Schalter
`GC_LESEQUALITAET=0` zählt nichts, in `fq2bam` und in `bam-bericht`; die Datei `.bamqc.json`
ist dann byte-gleich zum Stand davor. Mit `--ohne-bericht` wird ebenfalls nicht gezählt.

## Ausgabe
Feld `lesequalitaet` in [`genome.bamqc.v1`](../formate/genome-bamqc-v1.md).

## Messung
Cloud, 2026-12-04, 476.406 echte HG002-Paare (250 Zufallsfenster aus GIAB HG002 60x), FastQC
0.12.1 mit `--nogroup` auf denselben FASTQ:

| Teil | Abweichung zu FastQC |
|---|---|
| Qualität je Zyklus (Mittel, Median, 10., 25., 75., 90. Perzentil) | keine, beide Reads, alle 150 Zyklen |
| Basen und N je Zyklus | keine |
| Qualität je Read | keine (0 von 476.406 Reads anders einsortiert) |
| Adapter (alle sechs FastQC-Adapter) | keine |
| GC je Read | 3,7 % der Reads anders auf die Prozente verteilt (andere Glättung, siehe oben); mittlerer GC-Anteil 40,6 % gegen 40,9 % bei FastQC |

Rechenzeit: Die Zählschleife braucht 7,6 ns je Base auf einem Kern der Cloud, also rund 15
Minuten Rechenzeit für 30x, auf einem eigenen Faden neben dem Ausrichten. fq2bam auf dem
Messsatz mit 4 Kernen, abwechselnd zweimal je Einstellung: Rechenzeit 96,1 und 99,9 s an,
95,9 und 98,9 s aus (+0,6 %, im Rauschen). Offen: Messung am Mac bei 30x und Vergleich der
Telomerlänge mit TelSeq an ganzen Genomen (der Messsatz enthält keine Telomere).
