# Varianten in der App

Die Ansicht „Varianten“ liest die annotierte VCF des Schritts Annotation (anno-wgs, Feld
`INFO/CSQ` wie bei VEP). Sie rechnet nichts neu und stuft nichts ein. Code:
`crates/genome-engine/src/variants.rs`.

## Was in der Liste steht

Ein Genom hat 4 bis 5 Millionen Varianten. Aufgeführt wird ein Allel, wenn

- der Filter `PASS` oder leer ist und das Allel im Genotyp der Probe vorkommt, und
- es an einem Transkript wirkt (`IMPACT` hoch, mittel oder gering) oder in ClinVar steht.

Die übrigen werden gezählt; die Gesamtzahl steht über der Liste. Allele, die den Filter der
Variantensuche nicht bestanden, stehen dort eigens gezählt.

## Unsichere Genotypen

Ein gestrichelter Ring vor dem Genotyp heißt: unsicher. Es gilt das Urteil der Variantensuche.
call-wgs schreibt zu jedem Fund, wie wahrscheinlich es die Variante gibt (`PV`) und der Genotyp stimmt
(`PG`), und setzt darunter das Kennzeichen `UNSURE`. Die Seitenleiste zeigt beide Zahlen.
Spricht in den Reads etwas gegen den Genotyp, nennt sie den Grund (`DOUBT`):

| `DOUBT` | Bedeutung |
|---|---|
| `SHARE` | Der Anteil der Reads mit der Variante passt nicht zu einer von zwei Kopien. |
| `FEW` | Zu wenige Reads, um ein zweites Allel auszuschließen. |
| `LENGTH` | Viele Reads zeigen eine andere Länge als der Genotyp. |
| `NEAR` | Der Fund liegt direkt neben einer unsicheren Insertion oder Deletion. |
| `OVERLAP` | Der Austausch einer Base liegt unter einer möglichen Deletion. |
| `COPIES` | Zwei Allele, wo die Probe eine Kopie hat, oder ein Fund, wo sie keine hat. |
| `GQ` | Die Reads allein geben eine Genotypqualität unter 20. |
| `DEPTH` | Die Lesetiefe liegt weit über dem Mittel der Probe. |
| `MISFIT` | Mindestens ein Viertel der Reads zeigt nahebei weitere Abweichungen, die keine Variante erklärt. |

Einen Grund, den die App noch nicht kennt, zeigt sie im Wortlaut der VCF.

Sagt die VCF dazu nichts, gelten feste Grenzen. Unsicher ist dann ein Genotyp bei

- weniger als 10 Reads (`DP`),
- einer Genotypqualität (`GQ`) unter 20, oder
- der Variante in weniger als 20 % der Reads (`AD`).

Ein teils offener Genotyp wie `./1` ist immer unsicher.

Die Grenzen sind dieselben wie im Bericht von anno-wgs. Auf der Karte ist so eine Variante ein Ring
statt eines Punkts. Nennt die VCF Tiefe oder Qualität nicht, steht in der Seitenleiste „Keine Angabe
zur Sicherheit“.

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

## Vergleich zweier Proben

Zwei Varianten sind dieselbe, wenn Stelle, Referenz-Allel und anderes Allel gleich sind. Ein
Unterschied ist eine Variante, die nur eine Probe hat, oder die die eine auf beiden und die andere
auf einer Kopie trägt. Auswahl und Suche gelten für beide Proben zugleich; die Angaben zu Wirkung
und ClinVar kommen aus der zuerst geöffneten Probe, wenn beide die Variante haben.

Verglichen werden nur gefundene Varianten. „Nicht gefunden“ heißt nicht „wie die Referenz“: es
können auch zu wenige Reads oder ein Filter der Grund sein. Sind die Proben mit verschiedenen
Versionen von anno-wgs annotiert, steht das darüber, weil dann auch die Liste selbst abweichen kann.

Geprüft am 24.12.2026 mit HG002 und HG003 (GIAB v4.2.1, ganze Genome): Unter den seltenen
Varianten, die das Protein ändern, zählt die App 361 in beiden, 317 nur in HG002 und 346 nur in
HG003. Ein getrenntes Skript, das die beiden VCF selbst liest, kommt auf dieselben drei Zahlen.

## Vergleich mit einem früheren Ergebnis
Für zwei Stände derselben Probe gelten dieselben Regeln, mit einem Zusatz: Eine Variante zählt auch
dann als geändert, wenn ihre Einstufung in ClinVar oder die Stärke ihrer Wirkung anders ist. Zwischen
zwei Proben zählt das nicht, weil es dort nur die Annotation betrifft. Die Spalte „Vorher“ nennt, was
anders war. Die Auswahl nimmt eine Variante auf, wenn sie jetzt oder vorher dazu passt; so bleibt
sichtbar, was nicht mehr als pathogen gilt.

Varianten ohne Wirkung stehen nur mit einem Eintrag in ClinVar in der Liste. Kommt so ein Eintrag
hinzu, war die Variante meist schon vorher da. Sie zählt deshalb nicht als neu, sondern eigens unter
„nur vorher oder nur jetzt in ClinVar“.

Geprüft am 24.12.2026 mit HG002 (GIAB v4.2.1, ganzes Genom), dieselbe VCF mit ClinVar vom 04.05.2025
und vom 21.12.2026 annotiert (anno-wgs 65eeefc). Von 678 seltenen Varianten, die das Protein ändern,
sind 23 anders eingestuft. Unter allen seltenen mit Wirkung oder in ClinVar sind es 37 von 1.590, dazu
28 nur in einem der beiden Stände in ClinVar. Als pathogen kam keine hinzu und fiel keine weg. Ein
getrenntes Skript, das beide VCF Zeile für Zeile liest, zählt dieselben 678, 23, 37 und 28.

Varianten gibt es nur zum jüngsten Ergebnis, dessen Annotation ersetzt wurde. Die annotierte VCF eines
ganzen Genoms hat fast 1 GB, deshalb hebt `genome run` nur eine auf.

## Kind und beide Eltern

Unter „Familie“ ist die offene Probe das Kind; die zweite und eine dritte Probe sind die Eltern.
Wer Mutter und wer Vater ist, wird nicht gefragt und spielt für die Regeln keine Rolle.

| Auswahl | Regel |
|---|---|
| Bei keinem Elternteil | das Allel steht in keiner der beiden Listen |
| Nur von einem Elternteil | das Allel steht nur in dessen Liste |
| Beide Kopien betroffen | dasselbe Allel auf beiden Kopien und bei beiden Eltern gefunden, oder zwei Varianten im selben Gen auf je einer Kopie, von denen eine nur beim einen und eine nur beim anderen Elternteil steht. Gezählt werden nur Varianten, die auch die übrige Auswahl zeigt, etwa nur seltene |
| Passt nicht zur Vererbung | beide Kopien beim Kind, aber nur ein Elternteil hat das Allel; oder eine Kopie beim Kind, obwohl beide Eltern es auf beiden Kopien haben. Nur Chromosom 1 bis 22 |

Eine Variante bei keinem Elternteil ist selten wirklich neu entstanden. Meist fehlt sie bei den
Eltern, weil dort zu wenige Reads liegen oder ein Filter griff.

Geprüft am 24.12.2026 mit HG002 und den Eltern HG003 und HG004 (GIAB v4.2.1, ganze Genome), seltene
Varianten, die das Protein ändern: von 678 stehen 288 nur bei HG003, 266 nur bei HG004, 73 bei
beiden und 51 bei keinem; 2 passen nicht zur Vererbung. Ein getrenntes Skript, das die drei VCF
selbst liest, kommt auf dieselben Zahlen.

Stehen mehr als 6 % aller aufgeführten Varianten bei keinem Elternteil, warnt die Ansicht vor
vertauschten Proben. Gemessen: 1,5 % bei der richtigen Familie, 12,9 und 13,3 %, wenn HG001 (nicht
verwandt) ein Elternteil ersetzt, 14,9 %, wenn ein Elternteil als Kind gewählt ist. Die Schwelle
beruht auf dieser einen Familie und auf geprüften Varianten; bei eigenen Läufen kann der Anteil auch
bei richtigen Proben höher liegen.

## Varianten auf der Karte

Die Karte zeigt dieselbe Liste als Punkte unter den Genen: rot, was ClinVar als pathogen einstuft,
in der Farbe der Gene mit starker Wirkung, gelb bei widersprüchlicher Einstufung, alle übrigen
grau. Liegen Punkte näher als 9 Bildpunkte beieinander, steht dort der schwerste, und der Zeiger
nennt, wie viele es noch sind. Ab 8 Mb Breite sind nur die pathogenen zu sehen. Die gewählte
Variante zieht sich als Linie durch Abdeckung und Reads, ihre Einzelheiten stehen rechts.
