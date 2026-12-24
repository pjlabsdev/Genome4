# Varianten in der App

Die Ansicht „Varianten“ liest die annotierte VCF des Schritts Annotation (anno-wgs, Feld
`INFO/CSQ` wie bei VEP). Sie rechnet nichts neu und stuft nichts ein. Code:
`crates/genome-engine/src/variants.rs`.

## Was in der Liste steht

Ein Genom hat 4 bis 5 Millionen Varianten. Aufgeführt wird ein Allel, wenn

- der Filter `PASS` oder leer ist und das Allel im Genotyp der Probe vorkommt, und
- es an einem Transkript wirkt (`IMPACT` hoch, mittel oder gering) oder in ClinVar steht.

Die übrigen werden gezählt; die Gesamtzahl steht über der Liste.

## Welches Transkript gezeigt wird

1. MANE Select oder MANE Plus Clinical, 2. das kanonische, 3. andere proteincodierende,
4. alle übrigen. Bei mehreren gleichen Rangs (benachbarte Gene) gilt die schwerste Folge nach der
Reihenfolge von Ensembl. Trifft ein anderes proteincodierendes Transkript stärker, steht das in den
Einzelheiten.

## Auswahl

| Auswahl | Bedingung |
|---|---|
| ClinVar: pathogen | ClinVar führt „pathogenic“ oder „likely pathogenic“, ohne „conflicting“ |
| Starke Wirkung | `IMPACT` hoch am gezeigten Transkript |
| Ändert das Protein | `IMPACT` hoch oder mittel (Voreinstellung) |
| Alle | jede Zeile der Liste |
| Nur seltene | `gnomAD_AF` höchstens 1 % oder nicht verzeichnet (Voreinstellung an) |

Auch eine Variante, die ClinVar pathogen nennt, kann häufig und harmlos sein. Prüfstand, Erkrankung
und Häufigkeit stehen deshalb immer dabei. Der Wortlaut von ClinVar bleibt unübersetzt.

## Ablage

Das Ergebnis liegt als `app.variants.json` im Ordner der Probe und gilt, solange Größe und
Änderungszeit der VCF gleich bleiben. Ist der Ordner schreibgeschützt, wird jedes Mal neu gelesen.

## Nachweis

HG002, GIAB v4.2.1, ganzes Genom, mit anno-wgs 62e9210 annotiert (935 MB): 4.095.610 Allele, 65.443
in der Liste. Einträge aus ClinVar: 40.784, gleich viele meldet anno-wgs. Auf chr22 mit einem
unabhängigen Skript verglichen: alle 1.398 Allele mit Wirkung an einem proteincodierenden Transkript
oder ClinVar-Eintrag sind enthalten, die Wirkung am MANE-Transkript stimmt bei 1.381 von 1.381.
Lesen auf 4 Kernen (Cloud) 7,4 s, aus der Ablage 0,1 s; je eine Messung.
