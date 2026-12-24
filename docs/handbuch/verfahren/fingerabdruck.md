# Fingerabdruck, Herkunft und fremde DNA

Stand: gebaut in `fq2bam` und `bam-bericht` (2026-12-04), Teil des späteren Werkzeugs qc-wgs.
Geprüft an Mischungen echter GIAB-Reads mit bekanntem Anteil (siehe Messung).

## Zweck
Drei Fragen an jede Probe, ohne eigenen Lauf über die BAM:
- Ist das die Probe, die es sein soll? Ein Genotyp-Fingerabdruck an festen Stellen, wie
  Somalier, zum Vergleich mit anderen Läufen derselben Person.
- Ist fremde DNA beigemischt? Anteil wie VerifyBamID (FREEMIX), ohne Chip-Genotypen.
- Welche Herkunft passt zu den Allelfrequenzen? Nötig, damit die Schätzung der fremden DNA
  mit passenden Frequenzen rechnet.

## Stellen
Feste Liste in der Crate [qc-wgs](https://github.com/pjlabsdev/qc-wgs) (`data/sites_gnomad41.tsv`), gebaut mit
`bench/m20/fingerabdruck_panel.py` aus gnomAD v4.1 Genome (CC0):
- je Fenster von 10 kb alle 500 kb (ab 1 Mb) bis zu 3 SNVs, mindestens 1 kb auseinander
- nur PASS, biallelisch, Allelfrequenz gesamt 0,25 bis 0,75 und in jeder der fünf Gruppen
  (afr, amr, eas, nfe, sas) 0,1 bis 0,9
- nicht in Wiederholungen (`lcr`) oder Segmentduplikationen (`segdup`), kein häufiges Indel
  (über 1 %) innerhalb von 20 Basen
- chr1 bis chr22 und chrX außerhalb der PAR

Die Stellen sind so gewählt, dass jede Probe an fast jeder Stelle etwas aussagt, egal welcher
Herkunft. Spalten: Contig, Position (1-basiert), Ref, Alt, Frequenz gesamt, Frequenz je Gruppe.

## Verfahren
Beim Schreiben des Index (`fq2bam`) oder beim Lesen (`bam-bericht`) läuft jede Zeile an einem
Zeiger je Contig vorbei. Gezählt werden Basen mit Ausrichtungsqualität ab 20 und Basenqualität
ab 20, ohne Duplikate, Neben-, Zusatz- und QC-Fehlzeilen. Stellen in einer Deletion zählen
nicht. Quelltext: `src/fingerprint.rs` in qc-wgs.

| Teil | wie | Regel |
|---|---|---|
| Genotyp | Somalier | ab 10 Reads: Alt-Anteil unter 0,15 homozygot Ref, 0,2 bis 0,8 gemischt, über 0,85 homozygot Alt, sonst unbekannt |
| Gemischterbig auf X | Somalier | Anteil gemischter Genotypen auf chrX; bei Männern fast 0 |
| Herkunft | ADMIXTURE überwacht | EM über Gewichte der fünf Gruppen mit festen Frequenzen, aus den Genotypen der Autosomen, 200 Runden |
| Fremde DNA | VerifyBamID ohne Chip (FREEMIX) | größte Likelihood über den Anteil α in [0, 0,5] (Goldener Schnitt); Probe und fremde Person je mit Hardy-Weinberg-Genotyp; Lesefehler 0,005; Frequenz je Stelle aus den Herkunftsgewichten gemischt; Stellen über der doppelten Mediantiefe fallen weg |

Der Wert `verunreinigung.anteil` ist die an die Herkunft angepasste Schätzung; die mit der
Gesamtfrequenz steht zum Vergleich daneben.

## Schalter
`GC_FINGERABDRUCK=0` zählt nichts, in `fq2bam` und in `bam-bericht`; die Datei `.bamqc.json`
ist dann byte-gleich zum Stand davor. Mit `--ohne-bericht` wird ebenfalls nicht gezählt.

## Ausgabe
Feld `fingerabdruck` in [`genome.bamqc.v1`](../formate/genome-bamqc-v1.md), im Überblick der
Abschnitt „Probe: fremde DNA und Herkunft“.

## Messung
Cloud, 2026-12-04. Echte GIAB-Reads an allen 3.921 Stellen von chr1 bis chr4: HG002 (60x,
auf 30x verdünnt) gemischt mit HG001 (300x, verdünnt auf den Anteil), Auswahl je Readname,
Skripte in `bench/m20/`. Der wahre Anteil ist der Anteil der HG001-Basen, die an den Stellen
durch die Filter kommen (gezählt mit pysam), nicht der Sollwert der Mischung. Die Wahrheit hängt
damit nicht von VerifyBamID ab.

| Anteil HG001 wahr | geschätzt | mit Gesamtfrequenz | erste Fassung (Lesefehler fest 0,005) |
|---|---|---|---|
| 0 % | 0,00 % | 0,00 % | 0,00 % |
| 0,47 % | 0,37 % | 0,35 % | 0,00 % |
| 0,95 % | 0,85 % | 0,81 % | 0,00 % |
| 1,84 % | 1,74 % | 1,65 % | 0,83 % |
| 4,59 % | 4,39 % | 4,19 % | 3,55 % |
| 9,20 % | 9,13 % | 8,79 % | 8,59 % |
| 18,57 % | 19,16 % | 18,88 % | 19,28 % |

- Abweichung höchstens 0,6 Prozentpunkte, unter 2 % höchstens 0,1 Punkte; die reine Probe
  ergibt 0.
- Die Anpassung an die Herkunft bringt bis 0,4 Punkte näher an die Wahrheit.
- Lesefehler aus den Daten: 0,00061 bis 0,00065 je Base.
- Herkunft HG002 (aschkenasisch, keine eigene Gruppe in den fünf): nfe 0,65, sas 0,18,
  amr 0,17. Gemischterbig auf den Autosomen 45,4 %.
- Offen: Lauf auf einer ganzen 30x-Probe am Mac (Rechenzeit in `fq2bam`), Vergleich mit
  VerifyBamID2 auf denselben Mischungen und der Vergleich zweier Läufe derselben Person.
