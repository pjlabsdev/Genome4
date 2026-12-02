# Strobemer-Weg

Stand: Vorgabe seit 2026-11-28 (`fq2bam --strobeweg auto`: an ab 14 GiB Arbeitsspeicher; pjs
Entscheidung nach dem GIAB-Vergleich). Die Ausgabe ist nicht bwa-gleich und wird gegen die Wahrheit
geprüft, nicht gegen bwa; `--strobeweg aus` gibt den bwa-gleichen Weg.

## Aufgabe
Der volle Weg (Seed-Suche mit Nachsuche, Ketten, Verlängern) kostet bei Reads, die der
[Schnellweg](schnellweg.md) nicht nimmt, den größten Teil der Rechenzeit. Viele dieser Reads
passen trotzdem eindeutig an eine Stelle, nur mit zwei bis fünf Abweichungen, einer kleinen Lücke
oder einer Abweichung am Ende. Der Strobemer-Weg findet diese Stelle direkt und gibt den Read nur
dann weiter, wenn die Stelle eindeutig ist.

## Randstrobes
Wie bei strobealign (Sahlin 2022). Aus dem Vorwärtsstrang werden offene Syncmere gewählt
(k = 20, s = 16: das kleinste der fünf s-mere eines k-mers steht an Stelle 2, rund jedes fünfte
k-mer). Jedes Syncmer wird mit einem der 2. bis 9. folgenden verbunden, dem mit der kleinsten
Bitdifferenz der Hashes. Ein Randstrobe überspannt 25 bis etwa 70 Basen und bleibt erhalten, wenn
eine Abweichung zwischen den beiden Strobes liegt.

Der Index (`gc_index::StrobeIndex`) hält je Ort 6 Bytes: 16 Bit des Hashes und die Position.
Die obersten 24 Bit des Hashes wählen das Fach, zusammen unterscheiden 40 Bit. Randstrobes mit
mehr als 1000 Orten werden nicht gespeichert, nur ihr Hash in einer Sperrliste (Test mit einer
Wiederholung aus 1200 Kopien). Gebaut wird beim Start aus der Referenz des FM-Index, in Stücken
von 4 Mb mit 10 kb Überhang auf allen Kernen; die Fächer werden in vier Durchgängen gefüllt,
sortiert und verdichtet, so braucht der Bau neben dem fertigen Index nur ein Viertel der Einträge
zusätzlich. Das Ergebnis hängt nicht von der Zahl der Kerne ab (Test). N-Strecken liefern keine
Syncmere. GRCh38: 576,7 Mio. Orte, 5.049 gesperrte Randstrobes, 3,5 GB (vorher mit 8 Bytes je
Ort und allen Orten 4,8 GB), rund 90 s auf 4 Kernen.

Mit `--strobe-datei PFAD` wird der Index einmal gebaut und gespeichert (Kennung `GCSTRB01`,
Fingerabdruck der Referenz und der Einstellungen, dann die vier Felder in Little-Endian), danach
nur geladen. Gehört die Datei zu einer anderen Referenz, wird neu gebaut und ersetzt; eine
gekürzte oder beschädigte Datei bricht ab (Test). Geschrieben wird erst in `PFAD.teil`, dann
umbenannt, damit ein abgebrochener Lauf keine halbe Datei hinterlässt. GRCh38 in der Cloud auf 4
Kernen: bauen 117 s, laden 6,1 s; die BAM ist in beiden Fällen dieselbe.

## Ablauf je Read
1. Randstrobes des Reads und seines reversen Komplements nachschlagen. Ein Randstrobe mit mehr als
   1000 Orten gilt als gesperrt. Sind mehr als 25 % gesperrt, geht der Read den vollen Weg
   (`GC_STROBE_GESPERRT` setzt den Anteil): Sonst könnte ein gleich guter Ort in der Wiederholung
   verborgen sein. Bei höchstens 25 % findet der übrige Read jede nahe Kopie mit.
   Die Randstrobes beider Stränge werden zuerst alle berechnet, dann ihre Fächer in zwei Stufen
   vorab in den Cache geholt (erst der Fachanfang, dann Schlüssel und Positionen). Die Abfragen
   hängen nicht voneinander ab, der Prozessor wartet so auf viele Speicherzeilen gleichzeitig.
   Dieselben Treffer, auf 400.000 leichten Simulationspaaren 5,7 % weniger Ausrichtezeit
   (Cloud, zwei Läufe je Fassung, Sätze gleich); am Mac (10 Mio. HG002-Paare, je zwei Läufe)
   mit 397 und 465 s gegen ohne 441 und 467 s, im Mittel −5 %, aber die Läufe streuen dort
   stärker als der Unterschied (Auslagerung wächst von Lauf zu Lauf). Ebenso werden die Referenzfenster der Kandidaten vorab geholt,
   bevor der erste ausgerichtet wird (Cloud weitere rund 5 %). Schalter zurück für beides:
   `GC_STROBE_VORAB=0`.
2. Treffer nach Diagonale gruppieren (±10), die 16 größten Gruppen nehmen.
3. Je Gruppe zuerst ohne Lücke entlang der Diagonale vergleichen (bester Abschnitt, Kadane).
   Liegt er höchstens 30 unter dem vollen Score, lassen sich beide Enden außerhalb ohne Lücke für
   höchstens den Abschneide-Abzug anhängen und erreicht die 5-mer-Schranke nicht mehr als dieser
   Score (oder er ist ohnehin der neue Beste), entfällt die lokale Ausrichtung. Schalter zurück:
   `GC_STROBE_HAMMING=0`. Sonst das Fenster mit 12 Basen Rand lokal ausrichten (Smith-Waterman
   mit Lücken). Eine
   Gruppe, deren beweisbare 5-mer-Schranke ([Schnellweg](schnellweg.md#kopien-ohne-ausrichtung-ausschließen))
   höchstens den besten Score minus 15 erreicht, wird nicht ausgerichtet; ihre Schranke zählt als
   Zweitbester (vorsichtig: die MAPQ wird dadurch höchstens kleiner).
   Vor jeder Annahme ohne Lücke (ganzer Read beim Vergleich entlang der Diagonale, Enden beim
   Verlängern in Schritt 4) wird geprüft, ob eine einzelne Lücke von 1 bis 3 Basen besser passt
   (Vor- und Nachsummen auf den Nachbardiagonalen, Kosten wie beim vollen Weg). Dann richtet die
   lokale Ausrichtung den Read aus, oder beim Verlängern geht er den vollen Weg. Ohne diese
   Prüfung wurden Indels nahe am Read-Ende (`144M1D6M`) als `150M` mit Abweichungen geschrieben:
   GIAB HG002 chr20 Indel F1 0,7347 statt 0,7357. Simulation: Reads, deren Indel ohne Strobemer-Weg
   erkannt wird und mit ihm nicht, 62 vor, 2 nach der Prüfung; Ausrichten rund 8 % langsamer.
   Schalter zurück: `GC_STROBE_LUECKENPRUEFUNG=0`.
   Seit 1 bis 15 Basen geprüft werden, gehen auch 4 bis 7 Basen lange Indels in Wiederholungen
   (GIAB: `137M4D14M` als `151M`, 167 Reads auf chr20 mit 1 bis 3 Basen) nicht mehr verloren.
   Geprüft werden nur Längen `d`, mit denen eine Lücke überhaupt mehr Punkte als ohne Lücke
   erreichen kann (Deletion höchstens alle Basen minus `o_del + d·e_del`, Insertion `d` Basen
   weniger minus `o_ins + d·e_ins`); ein Read mit höchstens einer Abweichung braucht gar keine
   Prüfung. Die Antwort bleibt dieselbe, die Arbeit schrumpft. Reicht das Fenster (Rand 12) für die
   nötige Länge nicht, richtet die lokale Ausrichtung aus. Simulation (600.000 Reads): Hauptdatensätze
   gleich wie mit 3 Basen, Zeit im Rauschen. Schalter zurück: `GC_STROBE_LUECKE_BIS=3`.
   Ist der Zweitbeste schon weniger als 15 unter dem Besten, bricht der Read ab und geht den
   vollen Weg, ohne die übrigen Gruppen auszurichten (Schalter zurück: `GC_STROBE_FRUEH=0`).
4. Abgeschnittene Enden ohne Lücke bis zum Read-Ende verlängern, wenn das je Seite höchstens den
   Abzug fürs Abschneiden kostet (5, wie bwa `-L 5,5`). Sonst geht der Read den vollen Weg.
5. Genommen wird der Read, wenn der Score höchstens 30 unter dem vollen liegt und der
   Zweitbeste mindestens 15 schlechter ist (`GC_STROBE_ABSTAND`). Er bekommt genau einen Bereich
   mit dem Zweitbesten als `sub`; Partnersuche, Paarbewertung, MAPQ und Zeilen laufen danach
   unverändert.

## Messung
Simulation über das ganze GRCh38 (chr1 bis 22, X, Y), 300.000 Paare, 0,4 % Abweichungen und
0,04 % Lücken je Base, Wahrheit im Namen; 4 Kerne, `--schnellweg an`:

| | Ausrichten | falsch bei MAPQ ≥ 20 | MAPQ 60 (falsch) |
|---|---|---|---|
| `--strobeweg aus` | 30,6 s | 10 | 566.678 (0) |
| `--strobeweg an` | 23,1 s | 10 | 567.233 (0) |

Der Weg nimmt 249.000 der 292.000 Reads, die der Schnellweg nicht nimmt (85 %). Zu nahe Zweitorte
zuzulassen (Abstand 5 statt 15) spart weitere 2 s, erhöht aber die falschen Reads bei MAPQ ≥ 20
auf 37; verworfen. Gesperrte Randstrobes bis 50 % zuzulassen ergab 16 falsche; verworfen.

Vergleich ohne Lücke zuerst (gleiche Simulation, 4 Kerne in der Cloud): Ausrichten 22,4 s statt
25,3 s, lokale Ausrichtungen 247.991 statt 570.132. Zähler und Treffergenauigkeit gleich (falsch
bei MAPQ ≥ 20: 10, MAPQ 60: 567.233 ohne Fehler), 32 von 600.000 Sätzen anders (gleich gute
Stellen, Anfang aus der Diagonale). Früher Abbruch bei zu nahem Zweiten dazu: Ausrichten 20,4 s, lokale Ausrichtungen 102.272,
genommen 248.450 statt 248.972, falsch bei MAPQ ≥ 20 weiter 10, MAPQ 60 ohne Fehler.
Auf echten HG002-Reads kostete die lokale Ausrichtung samt
Rückwärtslauf drei Viertel der Zeit des Strobemer-Wegs (Profil am Mac).

Zähler im Protokoll (`ALIGN.FERTIG`, Feld `strobeweg`): `versucht`, `genommen`, `gesperrt`,
`ohne_treffer`, `abgeschnitten`, `zu_schwach`, `zweiter_zu_nah`, `ohne_luecke` (Kandidaten ohne
lokale Ausrichtung), `lokal` (Kandidaten mit lokaler Ausrichtung).

## Offen
- Vergleich gegen GIAB HG002 (Varianten), getrennt nach schwierigen Regionen.
- Speicher: am Mac (16 GB) passte die erste Fassung (4,8 GB) neben FM-Index und Sortierpuffer nicht ohne Auslagern; mit 3,5 GB und `--sa-ausduennen 8` neu zu prüfen.

## Literatur
Sahlin K. Strobealign: flexible seed size enables ultra-fast and accurate read alignment.
Genome Biology 23, 260 (2022).

## Versuch: Wiederholungs-Reads ohne vollen Weg (2026-11-28, Vorgabe aus)
Reads mit zu nahem Zweitem gehen heute den vollen Weg. Der Versuch `GC_STROBE_NAH_NEHMEN=2`
gibt stattdessen alle fast gleich guten Strobe-Orte (bis `pen_unpaired` unter dem besten) an
die Paarung. `GC_STROBE_NAH_VORSICHT` legt fest, wann doch der volle Weg geht (`gesperrt`,
`gruppen`, `0`, sonst beides). `GC_STROBE_NAH_GESPERRT_NULL=1` nimmt Reads mit gesperrten
Randstrobes trotzdem, aber mit MAPQ 0, und ein Partner auf so einem Ort stützt das Paar nicht.
`GC_STROBE_NAH_NEHMEN=1` (ein Ort, `GC_STROBE_NAH_CSUB=voll`) ist die erste, verworfene Form.
Simulation über GRCh38, 2 Mio. Paare, 4 Kerne:

| Variante | Ausrichten | falsch mit MAPQ ≥ 20 | MAPQ 0 |
|---|---|---|---|
| Vorgabe (voller Weg) | 200 s | 74 | 94.708 |
| `NAH_NEHMEN=1` | 114 s | 10.928 | 99.054 |
| `NAH_NEHMEN=2`, `VORSICHT=0` | 140 s | 557 | 93.534 |
| `NAH_NEHMEN=2` (Vorsicht beides) | 205 s | 79 | 94.596 |
| `NAH_NEHMEN=2`, `VORSICHT=gesperrt` | 182 s | 149 | 94.210 |
| dazu `GESPERRT_NULL=1` | 130 s | 189 | 158.377 |
| `VORSICHT=gruppen`, `GESPERRT_NULL=1` | 150 s | 139 | 158.602 |

Die Zeit steckt fast ganz in Reads aus sehr häufigen Wiederholungen (gesperrte Randstrobes);
dort fehlen dem Strobeweg Kopien. Ob die MAPQ-0-Variante Varianten kostet, klärt GIAB.

## Versuch: Strobe-Saat (2026-11-28, Vorgabe aus)
`GC_STROBE_SAAT=1`: Reads mit zu nahem Zweitem und ohne gesperrte Randstrobes bekommen ihre
Seeds aus den Strobe-Treffern (je Diagonale die Strecken gleicher Basen ab `min_seed_len`)
statt aus der SMEM-Suche; Ketten und Verlängern laufen wie beim vollen Weg. Simulation wie
oben: 199 s statt 245 s Ausrichten (der Vergleichslauf war gestört), 93 statt 74 falsch mit
MAPQ ≥ 20. Nicht weiter verfolgt.

## Versuch: Strobe-Paarweg (2026-11-28, Vorgabe aus)
`GC_STROBE_PAARWEG=1` (Quelltext `gc-align/src/paarweg.rs`). Erst Schnell- und Strobeweg je
Read wie bisher. Bleibt bei einem Paar ein Read ohne Bereich, werden beide Reads gemeinsam aus
ihren Strobe-Ankern verortet:

1. Treffer je Read nach Diagonale bündeln (Anker, mit Zahl der Treffer).
2. Ankerpaare: ein Anker vorwärts, der des Partners auf dem Gegenstrang dahinter, Abstand bis
   `GC_STROBE_PAAR_MAX` (1500). Geordnet nach der Summe der Treffer.
3. Alle Ankerpaare ab der Hälfte der besten Trefferzahl ausrichten, dazu je Read die drei
   besten Einzelanker (`GC_STROBE_PAAR_EINZELN`). Sind es mehr als `GC_STROBE_PAAR_TOP` (16)
   Ankerpaare, geht das Paar den bisherigen Weg.
4. Ausrichten ohne Lücke bei höchstens `GC_STROBE_PAAR_FEHLER` (2) Fehlpaarungen, sonst lokal;
   abgeschnittene Enden ohne Lücke anhängen wie beim Strobeweg. Fast deckungsgleiche Orte
   (95 % des kürzeren, wie bwa) zählen einmal; Orte, die sich nur verschoben überlappen
   (kurze Tandemwiederholungen), bleiben getrennt.
5. Jeder fast beste Ort (bis `pen_unpaired` unter dem besten) eines Reads braucht einen
   Partnerort in Paarlage. Fehlt er, könnte dort ein gleich gutes Paar liegen, das nur die
   Partnersuche fände: bisheriger Weg. Ausnahme: Ist der Partner für sich eindeutig
   (Strobeweg genommen), entfällt die Prüfung für den anderen Read
   (`GC_STROBE_PAAR_EINDEUTIG=0` schaltet das ab).
6. Wiederholungsanteil wie bwa `frac_rep`: Anteil gesperrter Randstrobes
   (`GC_STROBE_PAAR_WDH=0` setzt ihn auf 0).
7. Genommene Paare laufen durch die übliche Paarbewertung, aber ohne Partnersuche. Ein schon
   verorteter Read behält seinen Bereich und bekommt die Orte seiner Anker dazu
   (`GC_STROBE_PAAR_DAZU=0`).

Weitere Schalter für Versuche: `GC_STROBE_PAAR_UNSICHER=N` nimmt Paare aus Schritt 3 und 5
selbst, mit MAPQ höchstens N; dazu `GC_STROBE_PAAR_UNSICHER_VOLL=1`: voller Weg ohne
Partnersuche. `GC_STROBE_PAAR_SUCHE=1`: Partnersuche statt vollem Weg (nur ohne gesperrte
Randstrobes, `GC_STROBE_PAAR_SUCHE_SAUBER=0` immer).

Simulation über GRCh38, 2 Mio. Paare, 4 Kerne, Vergleich 214 s Ausrichten, 74 falsch mit
MAPQ ≥ 20, 3.891.169 richtig mit MAPQ ≥ 20:

| Fassung | Ausrichten | falsch, MAPQ ≥ 20 | richtig, MAPQ ≥ 20 |
|---|---|---|---|
| erste Fassung (ohne Schritt 3 bis 6) | 75 s | 7.673 | |
| Schritt 3 und 4 | 153 s | 2.694 | |
| dazu Schritt 5 (ohne Ausnahme) | 195 s | 286 | |
| dazu Schritt 6 | 207 s | 202 | 3.892.221 |
| dazu Ausnahme in Schritt 5 (Vorgabe des Versuchs) | 195 s | 222 | 3.892.218 |
| `UNSICHER=0` | 80 s | 179 | 3.821.565 |
| `UNSICHER=0`, `UNSICHER_VOLL=1` | 177 s | 987 | |
| `SUCHE=1` (ohne Schritt 6) | 155 s | 2.076 | |

Ergebnis: Die Zeit steckt in den etwa 3 % der Paare, bei denen beide Reads in Wiederholungen
liegen. Sie kosten im vollen Weg rund 0,8 ms je Read (ein Strobe-Read etwa 0,02 ms) und
brauchen den vollen Weg samt Partnersuche, sonst steigen die Fehler oder es gehen richtige
sichere Orte verloren.

## Zeitmessung je Paarart (`GC_ZEITEN=1`)

Für die Arbeit am Tempo misst `GC_ZEITEN=1` die Rechenzeit je Teil und je Paarart und schreibt sie
unter `zeiten` in `ALIGN.FERTIG`: schneller Versuch je Read, voller Weg je Read, Partnersuche und
Zeilen je Paarart (0 = beide Reads über den Strobeweg, 1 = einer über den vollen Weg, 2 = beide).
Ohne Schalter misst sie nichts; die Sätze bleiben in jedem Fall gleich. Cloud, 2 Mio.
Simulationspaare (Rechenzeit aller Kerne):

| Teil | Reads oder Paare | Zeit | je Stück |
|---|---|---|---|
| Strobeweg-Versuch | 4.000.000 Reads | 115 s | 29 µs |
| Voller Weg | 278.372 Reads (7 %) | 415 s | 1,49 ms |
| Partnersuche, Art 2 | 108.743 Paare | 40 s | 371 µs |
| Partnersuche, Art 1 | 60.886 Paare | 7,8 s | 127 µs |
| Zeilen, Art 0 | 1.830.371 Paare | 5,3 s | 2,9 µs |
| Zeilen, Art 2 | 108.743 Paare | 16,4 s | 151 µs |

Der volle Weg für 7 % der Reads kostet zwei Drittel der Zeit.

## Versuch Strobe-Vollweg: mehr Kandidaten, billig geprüft (2026-11-28, Vorgabe aus)

Im Versuch `GC_STROBE_NAH_NEHMEN=2` fehlte bei mehr als 16 gleich guten Kopien (Segment-
Duplikationen, etwa chr1 q21) oft die richtige Kopie in der Kandidatenliste: Die Gruppen sind
nach Trefferzahl und dann nach Ort geordnet, bei Gleichstand gewinnen die vorderen Orte. Dann
legt die Paarung das ganze Paar auf eine falsche Kopie, und weil das gleich gute zweite Paar
fehlt, ist die MAPQ zu hoch. `GC_STROBE_KANDIDATEN=N` setzt die Zahl der Kandidaten (Vorgabe 16).
`GC_STROBE_BILLIG_AB=N` prüft Kandidaten ab dem N-ten nur ohne Lücke (ohne Lückenprüfung und
ohne lokale Ausrichtung); passt einer so nicht, zählt nur seine 5-mer-Schranke als Zweiter.
Auf echten Daten (Mac, 10 Mio. HG002-Paare) war ohne diese Begrenzung die lokale Ausrichtung
dreimal so häufig (15,0 statt 4,7 Mio.), und das Ausrichten wurde langsamer (432 s statt 380 s)
bei gleicher Qualität (MAPQ ≥ 20: 93,96 % statt 93,93 %, richtig gepaart 98,61 %).

Simulation über GRCh38, 2 Mio. Paare, 4 Kerne, alle mit `NAH_NEHMEN=2`, `NAH_VORSICHT=0`:

| Fassung | Ausrichten | falsch, MAPQ ≥ 20 | Reads im vollen Weg |
|---|---|---|---|
| Vorgabe (ohne Versuch) | 155 s | 74 | 278.372 |
| 16 Kandidaten | 88 s | 557 | 58.458 |
| 64 Kandidaten | 112 s | 247 | |
| 256 Kandidaten | 170 s | 101 | 57.783 |
| 256 Kandidaten, billig ab 1 | 102 s | 105 | 57.785 |
| 64 Kandidaten, billig ab 4 | 92 s | 252 | 57.977 |

Echte Reads (HG002, 421.564 Paare aus chr20 gegen das ganze Genom, Cloud) verhalten sich anders
als die Simulation: Sie haben viele kleine Gruppen aus Zufallstreffern. Mit 256 Kandidaten stieg
die Zeit des Strobewegs dort von 11,1 auf 18,7 s, am Mac brach der Speicherwächter den Lauf ab.
Deshalb gilt über die ersten 16 Kandidaten hinaus: nur Gruppen mit mindestens halb so vielen
Treffern wie die größte (12,2 s; Simulation 91 s, 152 falsch mit MAPQ ≥ 20). Die Vorgabe (16
Kandidaten) ändert das nicht.

## Versuch: Partner zuerst (2026-11-28, Vorgabe aus)

`GC_PARTNER_ZUERST=N`. Hat in einem Paar genau ein Read einen eindeutigen Ort aus dem Strobeweg
und der andere fiel wegen Fehlern im Read heraus (kein Treffer, zu schwach, abgeschnitten), wird
der andere zuerst im Fenster neben dem Partner lokal ausgerichtet, wie in der Partnersuche. Die
Insertgröße kommt dafür aus den Paaren des Blocks, die beide im Strobeweg lagen. Genommen wird
der Ort, wenn der Score höchstens N unter dem vollen liegt und an beiden Enden weniger als die
kürzeste Seed-Länge (19) frei bleibt; sonst könnte der volle Weg dort einen zweiten Teil des
Reads finden (Zusatzzeile). Dann entfällt für diesen Read der volle Weg. Reads, die wegen
Wiederholungen herausfielen, nur mit `GC_PARTNER_ZUERST_WDH=1` (Simulation: 60.000 Reads fallen
dann auf MAPQ 0, 27 falsche mit MAPQ 60; verworfen).

Echte Reads (wie oben, 843.128 Reads, Vergleich mit der Vorgabe):

| N | genommen von 22.583 | Ausrichten | Zeilen gleich | Zusatzzeilen |
|---|---|---|---|---|
| Vorgabe | | 15,8 s | | 1.480 |
| 60 | 10.871 | 14,2 s | 99,47 % | 1.468 |
| 100 | 12.945 | 13,7 s | 99,35 % | 1.468 |

Die abweichenden Zeilen haben fast alle weiter MAPQ ≥ 20 (anderer Anfang oder CIGAR am
abgeschnittenen Ende). Ob das Varianten kostet, klärt GIAB.

## Befund: Was der volle Weg je Read kostet (2026-11-28)

`GC_ZEITEN=1` trennt im vollen Weg die Reads, die wegen Fehlern aus dem Strobeweg fielen
(`voll_fehler_*`), von denen aus Wiederholungen (`voll_*`). Echte Reads (HG002, 843.128 Reads
aus chr20, Cloud): 26.688 Fehler-Reads kosten je 0,90 ms, 9.656 Wiederholungs-Reads je 1,54 ms,
ein Read im Strobeweg 13 µs. Ein Fehler-Read hat im Mittel 25 Seeds mit 78 zu ortenden
Fundstellen; die Seed-Suche ist nur 13 % seiner Zeit. Im Stichprobenprofil liegt in der Cloud
77 % des vollen Wegs im Orten (`locate_many`, Schritte durch die BWT bis zur nächsten Probe des
Suffix-Arrays), am Mac mit dichterem Index etwa 40 %. Das Orten ist damit der größte einzelne
Posten des vollen Wegs. Die Messung der Ausdünnung am Mac vom selben Tag (4 und 2 langsamer als
8) lief direkt nach einem Lauf mit 4 GB Ortsspeicher und ausgelagertem Speicher; die Läufe
desselben Standes streuten an diesem Tag zwischen 380 und 467 s. Sie ist zu wiederholen
(abwechselnd, mit Pausen, je zweimal).

## Versuch: Häufige Treffer nur auf bekannten Diagonalen (2026-11-28, Vorgabe aus)

Folgt aus dem Befund oben: Im vollen Weg ist das Orten der Fundstellen der größte Posten, und
die meisten georteten Zeilen stammen von Treffern mit vielen Fundstellen.

`GC_ORT_DIAGONAL=N` ortet im vollen Weg nur Treffer mit höchstens N Fundstellen. Dazu kommen
alle Treffer ab `GC_ORT_DIAGONAL_LANG` Basen (Vorgabe 30), gleich wie viele Fundstellen sie
haben. Die übrigen Treffer werden nicht geortet. Für sie wird nur an den Orten nachgesehen, die
die georteten Treffer vorgeben (gleiche Diagonale), durch Vergleich des Reads mit dem Text. Hat
ein Read keinen seltenen oder langen Treffer, wird alles geortet wie ohne Schalter.

Die Längenregel ist nötig. Ohne sie fehlen die Fundstellen an fast gleichen Kopien, und der
Read bekommt eine zu hohe MAPQ: In der Simulation (2 Mio. Paare) 1.867 statt 74 falsch gesetzte
Reads mit MAPQ ab 20. Mit der Regel bleiben es 74.

Gemessen in der Cloud mit N = 4:

| Messung | Vorgabe | `GC_ORT_DIAGONAL=4` |
|---|---|---|
| Simulation, Ausrichten | 155 s | 146 s |
| Simulation, falsch mit MAPQ ab 20 | 74 | 74 |
| Echte HG002-Reads (421.564 Paare), Ausrichten | 15,8 s | 13,6 s |
| Echte Reads, gleiche Zeilen | | 842.746 von 843.128 |
| Echte Reads, Zusatzzeilen | 1.480 | 1.442 |
| Echte Reads, Zusatzzeilen mit MAPQ ab 20 | 498 | 503 (466 gemeinsam) |

Die verlorenen Zusatzzeilen sind fast alle kurze Stücke (35 bis 50 Basen) mit MAPQ 0 in
Wiederholungen. Eine Rettungsregel (häufige Treffer doch orten, wenn sie sonst ungedeckte
Basen tragen) brachte sie nicht zurück und ist nicht im Code. Mit `GC_ORT_DIAGONAL_LANG=24`
verschwindet der Zeitgewinn auf echten Reads.

Stand: nicht byte-gleich, deshalb Vorgabe aus. Offen sind die Messung am Mac (dort hat das
Orten einen kleineren Anteil) und GIAB chr20 gegen die Vorgabe.

## Befund: Woher die Fehler bei Wiederholungs-Reads kommen (2026-11-28)

`GC_STROBE_NAH_NEHMEN=2` mit `GC_STROBE_NAH_VORSICHT=0` und billiger Prüfung ab dem zweiten
Kandidaten setzt in der Simulation 575 statt 74 Reads falsch mit MAPQ ab 20. Fast alle (565)
gehören zu Paaren, bei denen beide Reads falsch und richtig gepaart liegen: Beide Reads liegen
in Wiederholungen, der Strobeweg kennt nicht alle Kopien, und die Paarbildung vergibt eine zu
hohe MAPQ, weil das gleich gute zweite Paar in den Listen fehlt.

Zwei Gegenmittel wurden gemessen und verworfen (nicht im Code):

- Solche Reads doch den vollen Weg schicken, wenn der Partner sie nicht eindeutig hält: 86
  Fehler, aber 157 s statt 155 s. Der Zeitgewinn der Abkürzung stammt also gerade von diesen
  Paaren.
- Die Schranke der nicht ausgerichteten Kandidaten als Zweiten zählen: 143 Fehler bei 89 s,
  aber 36.000 Reads verlieren die MAPQ 60.

Was hält: `GC_STROBE_NAH_VORSICHT=gesperrt` (Reads mit gesperrten Randstrobes gehen den vollen
Weg) mit 256 Kandidaten und billiger Prüfung ab dem zweiten. Simulation 127 s, 86 Fehler, die
Verteilung der MAPQ bleibt wie in der Vorgabe (MAPQ 60: 3.775.887 statt 3.775.152 Reads).

## Versuch: Sehr häufige Treffer an weniger Stichproben orten (2026-11-28, Vorgabe aus)

Treffer mit mehr als 500 Fundstellen (`max_occ`) werden nie vollständig geortet, sondern an 500
gleichmäßig verteilten Stichproben (wie bwa mit `-c 500`). Die richtige Kopie ist dann nur mit
Glück dabei, die 500 Fundstellen kosten aber Orten, Verketten und Verlängern.
`GC_ORT_HAEUFIG=N` ortet solche Treffer nur an N Stichproben. Treffer mit bis zu 500
Fundstellen bleiben vollständig.

Simulation über GRCh38, 2 Mio. Paare, 4 Kerne:

| Fassung | Ausrichten | falsch, MAPQ ≥ 20 | falsch, MAPQ 1 bis 19 | Reads mit MAPQ 60 |
|---|---|---|---|---|
| Vorgabe | 155 s | 74 | 495 | 3.775.152 |
| N = 100 | 132 s | 84 | 607 | 3.775.180 |
| N = 32 | 123 s | 87 | 662 | 3.775.178 |
| N = 8 | 117 s | 116 | 715 | 3.775.251 |
| N = 32 und Wiederholungs-Reads im Strobeweg (siehe oben, Vorsicht `gesperrt`) | 101 s | 94 | 689 | 3.775.905 |

Auf den echten HG002-Reads aus chr20 (Cloud) ändert N = 32 nichts an der Zeit und nur 205 von
843.128 Zeilen: Dieser Satz enthält kaum Reads aus sehr häufigen Wiederholungen. Alle Versuche
zusammen (N = 32, Wiederholungs-Reads im Strobeweg, `GC_ORT_DIAGONAL=4`,
`GC_PARTNER_ZUERST=60`) brauchen dort 11,5 s statt 15,7 s.

Stand: nicht byte-gleich, deshalb Vorgabe aus. Offen: Tempo am Mac auf den 10 Mio. Paaren aus
dem ganzen Genom (dort liegen zwei Drittel der teuren Reads in Wiederholungen) und GIAB chr20.

## Versuch: Strobe-Saat mit Nachsuche (2026-11-28, Vorgabe aus)

Die Stufenmessung (`GC_ZEITEN=1`, Felder `voll_orten_ns`, `voll_ketten_ns`,
`voll_verlaengern_ns`) zeigt auf echten Reads aus dem ganzen Genom: 68 % der Zeit des vollen
Wegs gehen ins Orten der Fundstellen (rund 7 µs je Fundstelle, weil jede im Mittel acht
Schritte durch die BWT braucht), 16 % ins Verlängern, 3 % ins Verketten.

`GC_STROBE_SAAT=2` erweitert die Strobe-Saat von oben. Sie gilt jetzt für alle Reads, die den
Strobeweg ohne gesperrte Randstrobes verlassen: wegen zu nahem Zweitem, abgeschnittener Enden
oder zu schwachem Score. Der Ablauf:

1. Seeds aus den Strobe-Treffern (je Diagonale die Strecken gleicher Basen), verketten und
   verlängern wie im vollen Weg. Kein Orten.
2. Deckt der beste Bereich den Read bis auf `GC_STROBE_SAAT_FREI` Basen je Ende (Vorgabe 10),
   ist der Read fertig.
3. Sonst die Nachsuche: Die SMEM-Suche läuft nur über die freien Enden, mit
   `GC_STROBE_SAAT_RAND` Basen Rand in den gedeckten Teil hinein (Vorgabe 40). Ein Treffer
   zählt, wenn er mindestens `GC_STROBE_SAAT_ENDE` Basen ins freie Ende reicht (Vorgabe 8).
   Diese Treffer werden geortet und mit den Strobe-Seeds zusammen verkettet und verlängert.

Die Nachsuche ist nötig: Ohne sie gehen Zusatzzeilen verloren, weil ein kurzes Stück, das
woanders liegt, keinen ganzen Randstrobe enthält (2.186 auf 1.939 Zusatzzeilen). Der Rand ist
nötig, weil der Treffer eines solchen Stücks oft in den gedeckten Teil hineinreicht und erst in
voller Länge selten ist (ohne Rand 568 von 651 Zusatzzeilen mit MAPQ ab 20 gleich, mit Rand 610
bis 617). `GC_STROBE_SAAT=1` ist der alte Versuch, jetzt mit der Prüfung aus Schritt 2 (Reads
mit freien Enden gehen den vollen Weg).

Messsatz: 476.406 echte HG002-Paare aus 250 zufälligen Stellen (je 10.000 Basen) des ganzen
Genoms, gemischt. 91 % der Reads nimmt der Strobeweg, wie am Mac. Cloud, 4 Kerne:

| Fassung | Ausrichten | gleiche Zeilen | Zusatzzeilen | davon MAPQ ≥ 20 |
|---|---|---|---|---|
| Vorgabe | 35,0 s | | 2.186 | 651 |
| `GC_STROBE_SAAT=2` | 29,9 bis 31,1 s | 99,75 % | 2.140 | 651 |
| `GC_ORT_HAEUFIG=32`, Wiederholungs-Reads im Strobeweg, `GC_ORT_DIAGONAL=4`, `GC_PARTNER_ZUERST=60` | 25,1 s | 99,03 % | 2.087 | |

Simulation (2 Mio. Paare): `GC_STROBE_SAAT=2` 126 s statt 155 s, 93 statt 74 falsch mit MAPQ ab
20, Verteilung der MAPQ unverändert. Mit `GC_ORT_HAEUFIG=32` dazu 102 s und 104 falsch.

Was der neue Weg je Read kostet (`saat_0` bis `saat_3` im Protokoll: Seeds aus Strobes, erste
Bereiche, Nachsuche, zweite Bereiche): 0,03 ms, 0,13 ms, 0,62 ms (nur ein Viertel der Reads),
0,36 ms. Die Nachsuche ist teuer, weil die SMEM-Suche hier Read für Read läuft statt
verschränkt in Gruppen. Offen: Nachsuche in Gruppen, Mac-Messung, GIAB chr20.

Übrig im vollen Weg bleiben Reads mit gesperrten Randstrobes (1,7 ms je Read) und Reads ganz
ohne Strobe-Treffer (1,2 ms je Read).

`GC_STROBE_SAAT=3` macht die Nachsuche in Gruppen: Die Reads mit freien Enden werden
vorgemerkt, ihre SMEM-Suchen laufen zu sechzehn verschränkt. Die Ausgabe ist dieselbe wie mit
`GC_STROBE_SAAT=2`. Die Suche selbst sinkt dadurch auf 0,1 ms je Read; es bleibt das Orten
(`saat_4`: SMEM-Suche, `saat_5`: Orten im Protokoll).

## Berichtigung: Abstand der Suffix-Array-Stichproben in den Cloud-Messungen (2026-11-29)

Die Cloud-Messungen vom 28.11. in diesem Kapitel (ab „Versuch: Partner zuerst“) liefen mit
`--sa-ausduennen 8` auf dem Index `kompakt`, der nur jede 32. Zeile des Suffix-Arrays speichert:
Abstand 256, eine Fundstelle braucht im Mittel 256 Schritte durch die BWT. Am Mac liegt der
Index `standard` (jede 8. Zeile), dort ergibt `--sa-ausduennen 8` den Abstand 64. Die Cloud war
also viermal schlechter gestellt als der Mac. Das Orten erschien dadurch zu teuer (68 % des
vollen Wegs statt 37 %), und Versuche, die am Orten sparen, erschienen zu groß. Die Zeiten oben
gelten für Abstand 256; Fehlerzahlen und Zeilenvergleiche hängen nicht vom Abstand ab.

Ganzgenom-Messsatz (476.406 echte HG002-Paare), Cloud, 4 Kerne, Vorgabe, alle byte-gleich:

| Abstand der Stichproben | Cloud (`kompakt`) | Mac (`standard`) | Ausrichten | Orten im vollen Weg |
|---|---|---|---|---|
| 256 | `--sa-ausduennen 8` | | 35,0 s | 62,5 s Rechenzeit |
| 128 | 4 | | 27,1 s | 32,3 s |
| 64 | 2 | 8 (so laufen die Mac-Messungen) | 22,5 s | 16,9 s |
| 32 | 1 | 4 (0,5 GB mehr) | 21,5 s | 9,3 s |

Die Versuche neu gemessen bei Abstand 64, dem Stand des Macs:

| Fassung | Ausrichten | Rechenzeit | gleiche Zeilen |
|---|---|---|---|
| Vorgabe | 22,5 s | 85,6 s | |
| `GC_STROBE_SAAT=3` | 22,2 s | 77,3 s | 99,75 % |
| `GC_ORT_HAEUFIG=32`, `GC_PARTNER_ZUERST=60` | 21,4 s | 79,8 s | 99,38 % |
| beides zusammen | 20,0 s | 68,5 s | 99,52 % |
| `GC_ORT_HAEUFIG=32`, Wiederholungs-Reads im Strobeweg (Vorsicht `gesperrt`, 256 Kandidaten, billig ab 1), `GC_ORT_DIAGONAL=4`, `GC_PARTNER_ZUERST=60` | 18,0 s | 66,0 s | 99,03 % |

Bei Abstand 64 verteilt sich die Rechenzeit der Vorgabe so: Strobeweg 28 %, Orten 20 %,
Verlängern 17 %, Partnersuche 14 %, SMEM-Suche rund 11 %, Zeilen 5 %, Verketten 3 %.

Lehre für die Messungen: Index-Variante und Schalter der Cloud zuerst mit dem Mac abgleichen.
Die Cloud-Skripte nutzen seit dem 29.11. `--sa-ausduennen 2`.

## Der Strobeweg in Stufen (2026-11-29)

`GC_ZEITEN=1` misst auch die Stufen des Strobewegs (`strobe_stufe_0_ns` bis `_4_ns`:
Randstrobes mit Vorabladen, Abfragen, Gruppen, Kandidaten, Abschluss) und zählt die Treffer
(`treffer_0`: alle; `treffer_1` bis `_4`: Reads mit bis 64, bis 512, bis 4.096 und mehr
Treffern; `treffer_5` bis `_8`: deren Treffer; `treffer_9`: Abfragen).

Auf dem Ganzgenom-Messsatz (952.812 Reads) erzeugen 10 % der Reads 90 % der 298 Mio. Treffer:
797.382 Reads haben bis 64 Treffer (im Mittel 20), 93.728 Reads mehr als 512 (im Mittel 2.900).
Zwei Änderungen daraus, beide byte-gleich und in der Vorgabe an:

- Von den Gruppen werden nur die größten in ihrer Reihenfolge gebraucht (so viele wie
  Kandidaten) und die erste danach. Statt alle Gruppen zu sortieren, werden diese ausgewählt
  und nur sie sortiert (Schalter zurück: `GC_STROBE_AUSWAHL=0`). Stufe Gruppen: 3,6 s statt
  5,8 s Rechenzeit.
- Vor der Sperrliste des Strobe-Index steht ein Bitfilter (131.072 Bit, aus der Liste
  gerechnet, nicht gespeichert). Fast jede Abfrage spart sich so die Suche in der Liste.
  Stufe Abfragen: 6,7 s statt 8,0 s.

Der Strobeweg braucht damit 24,4 s statt 26,9 s Rechenzeit. Sortieren der Treffer nach Ziffern
statt durch Vergleichen brachte nichts und ist nicht im Code.

## Orten im Verbund (2026-11-29)

Beim Orten geht jede gefragte Zeile des Suffix-Arrays so lange rückwärts
durch die BWT, bis sie auf eine Stichprobe trifft. Werden mehrere Zeilen
zugleich gefragt, kann der Rückweg einer Zeile auf eine andere gefragte
Zeile führen. Dann hört er dort auf und übernimmt am Ende deren Ort plus
die bis dahin gegangenen Schritte (`locate_many_joined` in
`crates/gc-index/src/fm.rs`). Ein kleiner Bitfilter hält die Prüfung je
Schritt billig.

Die Ausgabe ist byte-gleich auf allen drei Messsätzen (Ganzgenom-Messsatz,
chr20-Messsatz, Simulation). Der Gewinn ist klein: auf dem
Ganzgenom-Messsatz sinkt die Rechenzeit des Ortens von 17,1 s auf 16,2 s
(zwei Läufe je Stellung, Stichprobenabstand 64 wie am Mac), die
Ausrichtzeit von 22,8 s auf 22,4 s. Auf dem chr20-Messsatz und der
Simulation liegt der Unterschied in der Streuung.

Zurückschalten: `GC_ORT_VERBUND=0`.

## Verworfen: Kettengrenze im vollen Weg (2026-11-29)

Im vollen Weg kosten wenige Reads sehr viel: Auf dem Ganzgenom-Messsatz
gehen 81.520 Reads (8,5 %) durch den vollen Weg, und die 9.800 Reads mit 64
oder mehr Ketten brauchen dort rund zwei Drittel der Zeit für das
Verlängern. Der Versuch, nur die N schwersten Ketten zu verlängern (in bwa
`max_chain_extend`, dort ohne Grenze), war deshalb naheliegend.

| Grenze | Ausrichten | Zeilen gleich | falsch mit MAPQ ≥ 20 (Simulation) |
|---|---|---|---|
| ohne | 22,4 s | 100 % | 74 |
| 64 | 21,1 s | 99,77 % | 212 |
| 16 | 19,0 s | 99,42 % | 323 |
| 64, Gewicht der ersten gestrichenen Kette als Rivale | 21,7 s | 99,72 % | 143 |
| 16, ebenso | 19,3 s | 99,35 % | 216 |

Ohne die gestrichenen Ketten fehlen Kopien, die MAPQ steigt zu Unrecht, und
es gehen Zusatzzeilen verloren (2.186 auf 2.042 bei Grenze 64). Auch die
vorsichtige Fassung verdoppelt die Fehler für 3 bis 5 % Zeit. Der Versuch
ist nicht im Quelltext geblieben.

## Mac-Messung: Stichprobenabstand im Index (2026-11-29)

MacBook Air M5, 16 GB, 10 Mio. HG002-Paare, `hs38d1.gcfm` (Abstand 8 in der
Datei), Stand 33c63f2. `--sa-ausduennen N` ergibt den Abstand 8·N.

| `--sa-ausduennen` | Abstand | Ausrichten | Speicherspitze | Ergebnis |
|---|---|---|---|---|
| 8 (Vorgabe) | 64 | 450 s, 459 s | 9,5 GB | Bezug |
| 4 | 32 | 451 s | 9,5 GB | byte-gleich |
| 2 | 16 | 504 s | 10,0 GB | byte-gleich |
| 1 | 8 | zweimal abgebrochen (unter 20 % Speicher frei) | – | – |

Ein dichteres Suffix-Array bringt am Mac nichts: Stufe 4 ist gleich schnell
wie die Vorgabe, Stufe 2 ist durch Speicherdruck 11 % langsamer (Systemzeit
294 s statt 51 bis 87 s), Stufe 1 passt nicht in 16 GB. Die Vorgabe 8 bleibt.

## Mac-Messung: Hebel zusammen, Tempo und GIAB (2026-11-29)

MacBook Air M5, Stand 4e0ab0f. Einstellung B = `GC_ORT_HAEUFIG=32
GC_STROBE_NAH_NEHMEN=2 GC_STROBE_NAH_VORSICHT=gesperrt
GC_STROBE_KANDIDATEN=256 GC_STROBE_BILLIG_AB=1 GC_ORT_DIAGONAL=4
GC_PARTNER_ZUERST=60`, Einstellung C = `GC_ORT_HAEUFIG=32
GC_PARTNER_ZUERST=60`.

Tempo, 10 Mio. HG002-Paare: Vorgabe 480 s und 459 s, B 337 s und 342 s
(−27 %), C 411 s (−12 %). `GC_ORT_VERBUND=0` 469 s, also am Mac kein
messbarer Unterschied.

GIAB chr20, 60 Mio. HG002-Paare (rund 6-fache Abdeckung, nur zum Vergleich):

| | Ausrichten | SNV F1 | Indel Recall | Indel F1 |
|---|---|---|---|---|
| Vorgabe | 3.142 s | 0,8955 | 0,6877 | 0,8092 |
| B | 2.447 s | 0,8939 | 0,6601 | 0,7902 |

B findet 330 echte Indels weniger und meldet 210 falsche SNVs mehr, auch in
den einfachen Bereichen. B wird nicht Vorgabe.

Ursache (Cloud, Ganzgenom-Messsatz, Reads mit MAPQ ≥ 20, 25.855 davon mit
Lücke in der Ausrichtung): Jeder Hebel einzeln gegen die Vorgabe.

| Hebel | Lücke verloren | stärker abgeschnitten |
|---|---|---|
| `GC_PARTNER_ZUERST=60` | 1.866 | 5.087 |
| `GC_ORT_DIAGONAL=4` | 22 | 94 |
| `GC_STROBE_NAH_NEHMEN=2` mit `VORSICHT=gesperrt` | 3 | 170 |
| `GC_ORT_HAEUFIG=32` | 1 | 9 |
| `GC_STROBE_KANDIDATEN=256`, `GC_STROBE_BILLIG_AB=1` | 0 | 0 |
| B ohne `GC_PARTNER_ZUERST` | 29 (23 neu) | 284 |

"Partner zuerst" nimmt den Partner aus der Partnersuche, bevor der volle Weg
eine Ausrichtung mit Lücke findet. Die Simulation zeigt das nicht, weil sie
nur den Ort prüft. Seither gehört der Vergleich der Lücken zu jeder Prüfung
eines nicht byte-gleichen Hebels.

Nachversuch: "Partner zuerst" nur gelten zu lassen, wenn der ganze Read ohne
abgeschnittene Enden passt, verliert zwar fast keine Lücken mehr (20 statt
1.866), nimmt aber nur noch 3.731 statt der meisten der 28.597 versuchten
Reads und bringt damit kein messbares Tempo. Der Gewinn des Hebels kam also
gerade aus den abgeschnittenen Ausrichtungen. Er bleibt aus, der Nachversuch
ist nicht im Quelltext geblieben.

Mac-Prüfung der Einstellung E (B ohne `GC_PARTNER_ZUERST`), gleiche
Messsätze wie oben:

| | A (Vorgabe) | E |
|---|---|---|
| Ausrichten, 10 Mio. Paare | 459 bis 480 s | 346 s |
| Rechenzeit, 60 Mio. Paare | 26.292 s | 20.016 s |
| SNV Recall / Precision / F1 | 0,8303 / 0,9718 / 0,8955 | 0,8302 / 0,9712 / 0,8952 |
| SNV richtig / falsch | 59.271 / 1.723 | 59.268 / 1.757 |
| Indel Recall / Precision / F1 | 0,6877 / 0,9829 / 0,8092 | 0,6876 / 0,9829 / 0,8092 |
| Indel richtig | 8.208 | 8.207 |
| SNV-Precision in Segmentduplikationen | 0,8622 | 0,8377 |

Der Indel-Verlust ist weg. Es bleiben 34 falsche SNVs mehr, fast alle in
Segmentduplikationen (B: 0,8123, C ohne Strobe-Hebel: 0,8596). E wird damit
noch nicht Vorgabe. Die Wiederholungsläufe des Tempos waren durch fremde
Last am Gerät gestört; es zählt der erste Lauf und die Rechenzeit.

Zerlegung am Mac (gleiche Messsätze, GIAB chr20, Abweichung gegen A):

| Einstellung | Hebel | Rechenzeit 60 Mio. Paare | SNV richtig / falsch | Indel richtig | SNV-Precision Segmentduplikationen |
|---|---|---|---|---|---|
| A | Vorgabe | 26.292 s | 59.271 / 1.723 | 8.208 | 0,8622 |
| F | `GC_ORT_HAEUFIG=32`, `GC_ORT_DIAGONAL=4` | 21.896 s | −1 / ±0 | −2 | 0,8628 |
| G | F und `GC_STROBE_KANDIDATEN=256`, `GC_STROBE_BILLIG_AB=1` | 21.433 s | −1 / ±0 | −2 | 0,8628 |
| E | G und `GC_STROBE_NAH_NEHMEN=2`, `GC_STROBE_NAH_VORSICHT=gesperrt` | 20.016 s | −3 / +34 | −1 | 0,8377 |

Das Ausrichten der 60 Mio. Paare dauerte mit F 2.712 s gegen 3.142 s
(−14 %), auf 10 Mio. Paaren 343 und 408 s gegen 387 s. Die Wandzeit streut
an diesem Gerät stark, die Rechenzeit ist der verlässlichere Wert.

Befund: Die beiden Ortungshebel sind qualitätsneutral und bringen rund 17 %
Rechenzeit. Die Kandidatenregel ist neutral, bringt aber kein messbares
Tempo dazu. Die falschen SNVs in Segmentduplikationen stammen allein aus
dem nahen Nehmen; es bleibt aus. Die Prüfung lief mit rund 6-facher
Abdeckung; ein Beleg bei 30x steht aus. Die Vorgabe ist unverändert.

## Mac-Messung: weniger Bereiche in der Partnersuche (2026-11-29)

Profil mit F (10 Mio. Paare, Rechenzeit 2.815 s): voller Weg 36 %
(Verlängern 462 s, Orten 398 s), Partnersuche 31 %, Strobeweg 25 %. Größter
Einzelposten ist die Partnersuche bei Paaren, deren beide Reads den vollen
Weg gehen: 1,01 Mio. von 10 Mio. Paaren, 11,6 Mio. Fenster, 770 s.

Einstellung H = F mit `--partnersuche-bereiche 10` (damals Vorgabe 20):

| | A (Vorgabe) | F | H |
|---|---|---|---|
| Ausrichten, 60 Mio. Paare | 3.142 s | 2.712 s | 2.140 s |
| Rechenzeit | 26.292 s | 21.896 s | 17.418 s |
| SNV richtig / falsch | 59.271 / 1.723 | 59.270 / 1.723 | 59.284 / 1.724 |
| Indel richtig / falsch | 8.208 / 143 | 8.206 / 143 | 8.206 / 143 |
| SNV-Recall schwer kartierbar | 0,6376 | 0,6376 | 0,6427 |
| SNV-Precision Segmentduplikationen | 0,8622 | 0,8628 | 0,8628 |

Auf 10 Mio. Paaren: H 269 und 356 s (Rechenzeit 2.454 und 2.840 s) gegen F
391 s (3.188 s); die Fenster der Partnersuche sinken von 11,6 auf 6,8 Mio.
H ist bei rund 6-facher Abdeckung qualitätsneutral. Ein Beleg bei 30x steht
aus; die Vorgabe ist unverändert.

Ein erster GIAB-Lauf mit H blieb stehen. Ursache war kein Programmfehler:
Unter Speicherdruck verwarf das System Programmseiten und konnte sie vom
externen Datenträger nicht nachladen (alle Rechenfäden in
`KERN_MEMORY_ERROR`, fast nur Systemzeit). Die Stelle lief im Kleinen und in
der Wiederholung durch. Lange Läufe starten das Programm seither von der
internen Platte und haben einen Wächter gegen Stillstand.

## Vorgabe H (2026-11-30)

Seit dem 2026-11-30 ist H die Vorgabe von `fq2bam` (pjs Entscheidung):
`--ort-haeufig 32`, `--ort-diagonal 4` und `--partnersuche-bereiche 10`.
Die Bibliothek bleibt ohne diese Hebel (`SeedOptions` mit `None`, 50
Bereiche); nur `fq2bam` setzt sie. Zurück zur früheren Vorgabe:
`--ort-haeufig 0 --ort-diagonal 0 --partnersuche-bereiche 20`.

Beleg: zwei Ganzgenom-Läufe HG002 30x (NovaSeq, 703 Mio. Zeilen) auf dem
MacBook Air M5, GIAB chr20 gegen die frühere Vorgabe vom 2026-11-28:

| | Vorgabe (28.11.) | H, Temp auf USB 2 (n3) | H, Temp intern (n4) |
|---|---|---|---|
| Ausrichten | 18.019 s | 13.727 s | 13.447 s |
| Zusammenführen | 2.337 s | 5.230 s | 435 s |
| BAM-Index | 161 s | 1.118 s | 130 s |
| gesamt | 5 h 42 min | 5 h 35 min | 3 h 54 min |
| Rechenzeit | 154.503 s | 113.098 s | 113.096 s |
| SNV F1 | 0,9926 | 0,9927 | 0,9927 |
| Indel F1 | 0,9825 | 0,9826 | 0,9826 |
| SNV richtig / falsch | 70.982 / 659 | 70.994 / 657 | 70.994 / 657 |
| Indel richtig / falsch | 11.618 / 98 | 11.620 / 96 | 11.620 / 96 |
| SNV F1 schwer kartierbar | 0,8911 | 0,8935 | 0,8935 |
| Indel F1 schwer kartierbar | 0,8433 | 0,8550 | 0,8550 |

n4 lief mit der Schranke der Partnersuche (d808996), die Ausgabe ist gleich
n3. Die Rechenzeit der Schranke ist auf 30x nicht messbar (113.096 gegen
113.098 s). Der Unterschied im Zusammenführen kommt allein von der Platte:
Die ExtremeSSD war bei n3 nur mit USB 2 verbunden (38 MB/s). Temp und
Ausgabe gehören auf eine schnelle Platte.

## Versuch: Nachsuche erst bei längeren Treffern (2026-11-30)

bwa setzt Treffer ab 1,5 mal `min_seed_len` (28 Basen) in der Mitte neu an,
um weitere Orte in Wiederholungen zu finden (`-r`). Das kostet im vollen
Weg viel Zeit. `GC_NACHSUCHE_AB=F` setzt die Schwelle auf F mal
`min_seed_len`. Messung (Cloud, 4 Kerne, H):

| F | Simulation 2 Mio. Paare: Ausrichten | falsch mit MAPQ ≥ 20 | Ganzgenom-Messsatz: Ausrichten | Zeilen gleich | Zusatzzeilen |
|---|---|---|---|---|---|
| 1,5 (Vorgabe) | 99,1 s | 190 | 25,6 bis 27,4 s | 100 % | 2.107 |
| 2 | 94,6 s | 190 | | | |
| 3 | 92,0 s | 188 | | | |
| 4 | 85,1 s | 190 | 21,8 s | 99,79 % | 2.028 |
| 5 | 85,2 s | 195 | | | |
| ohne Nachsuche | 72,6 s | 462 | 18,9 s | 99,16 % | 2.036 |

Ohne Nachsuche steigen die sicher falsch platzierten Reads auf das 2,4-Fache;
das ist verworfen. Mit F = 4 bleiben sie gleich, 1.417 Reads bekommen eine
höhere MAPQ und 4 % der Zusatzzeilen (Chimären) fehlen.

Mac (MacBook Air M5, 7a58845, Vorgabe H, intern): 10 Mio. HG002-Paare je
zweimal, Rechenzeit H 2.253 und 2.555 s, F = 4 2.060 und 2.339 s (−8,5 %).
60 Mio. Paare mit GIAB chr20:

| | H | F = 4 |
|---|---|---|
| Ausrichten | 2.140 s | 1.847 s |
| Rechenzeit | 17.418 s | 15.965 s |
| SNV richtig / falsch / fehlend | 59.284 / 1.724 / 12.103 | 59.289 / 1.728 / 12.098 |
| Indel richtig / falsch / fehlend | 8.206 / 143 / 3.729 | 8.204 / 143 / 3.731 |
| SNV schwer kartierbar richtig / falsch | 1.752 / 153 | 1.757 / 159 |
| SNV Segmentduplikationen richtig / falsch | 1.151 / 183 | 1.151 / 183 |

Qualitätsneutral bei rund 6-facher Abdeckung. Ein Beleg bei 30x steht aus;
die Vorgabe ist unverändert.

## Versuch: Strobe-Saat nur für eindeutige Reads (2026-12-01)

Kreuztabelle (Cloud, Ganzgenom-Messsatz, H): Von den Reads, die den
Strobeweg verlassen, enden die abgeschnittenen zu 87 % und die zu schwachen
zu 95 % eindeutig (MAPQ 60); die mit zu nahem Zweitem zu 67 % mit MAPQ unter
60. `GC_STROBE_SAAT=2 GC_STROBE_SAAT_EINDEUTIG=1` nimmt die Strobe-Saat
(siehe oben) nur für abgeschnittene und zu schwache Reads ohne gesperrte
Randstrobes, deren Zweiter mindestens `min_gap` Punkte schlechter ist. Reads
mit nahem Zweitem gehen weiter den vollen Weg.

| Cloud, 4 Kerne, H | Vorgabe | eindeutige Strobe-Saat | Strobe-Saat für alle |
|---|---|---|---|
| Simulation 2 Mio. Paare, Ausrichten | 103,0 s | 93,8 s | 75,7 s |
| falsch mit MAPQ ≥ 20 | 190 | 191 | 216 |
| Ganzgenom-Messsatz, Ausrichten (je 3 bis 4 Läufe) | 25,0 bis 31,8 s | 22,9 bis 26,3 s | |
| Zeilen gleich | | 99,94 % | 99,73 % |
| Zusatzzeilen | 2.107 | 2.114 | 2.103 |

Rund 8 % weniger Ausrichtzeit bei gleicher Trefferquote in der Simulation.

Mac (MacBook Air M5, intern, Index aus ~/genome4-intern/ref): verworfen.

| Mac | H | eindeutige Strobe-Saat |
|---|---|---|
| 10 Mio. Paare, Rechenzeit (2 Läufe im Wechsel) | 2.210 / 2.609 s | 2.318 / 2.699 s |
| 60 Mio. Paare, Ausrichten | 2.140 s | 2.237 s |
| GIAB chr20 SNV richtig / falsch | 59.284 / 1.724 | 59.285 / 1.733 |
| GIAB chr20 Indel richtig / falsch | 8.206 / 143 | 8.189 / 142 |
| Segmentduplikationen SNV-Precision | 0,8628 | 0,8583 |

Am Mac rund 4 % mehr Rechenzeit statt 8 % weniger (die 60-Mio.-Zeit ist
durch einen gleichzeitigen Build belastet), dazu 17 richtige Indels weniger
und 9 falsche SNVs mehr. Der Schalter bleibt für Versuche, die Vorgabe ist
unverändert.

## Nachsuche ab 4 bei 30x und verworfene gezielte Nachsuche (2026-12-01)

30x HG002 (MacBook Air M5, intern, n5 gegen n4): Ausrichten 10.833 gegen
13.447 s, Rechenzeit 94.605 gegen 113.096 s. GIAB chr20: richtige SNVs und
Indels gleich (70.994 / 11.620), falsche SNVs 664 gegen 657, falsche Indels
97 gegen 96; schwer kartierbar SNV-Precision 0,9080 gegen 0,9121. Ursache:
Ohne Nachsuche fehlt bei Reads aus Paralogen der gleichwertige Zweitort,
ihre MAPQ steigt (chr20:22.992.966: 6 Reads mit MAPQ 0 in n4, keiner in n5).
Die Vorgabe bleibt H (pjs Wahl: nur als Option).

Versuch gezielte Nachsuche: späte Nachsuche nur für Reads, bei denen der
Strobeweg keine gesperrten Randstrobes und nur eine Kandidatengruppe sah.
Cloud, Ganzgenom-Messsatz: 98 Zeilen anders statt 2.027, aber kein Tempo
(19,8 bis 21,5 s gegen 20,3 bis 20,8 s; Nachsuche ab 4 für alle 17,5 und
17,9 s). Die Zeit der Nachsuche steckt genau in den Reads mit Hinweisen auf
weitere Orte, und dort bestimmt sie die MAPQ. Nicht im Code.

## Verworfen: abgeschnittene Enden im Strobeweg (2026-11-30)

Versuch: Kostet ein Ende ohne Lücke mehr als den Abzug fürs Abschneiden,
wird es bis zum besten Punkt verlängert und der Rest abgeschnitten (bis N
Basen), statt den Read in den vollen Weg zu geben. Messung (Cloud,
Ganzgenom-Messsatz, H): Von 16.305 abgeschnittenen Reads blieben mit N = 20
nur 1.977 im Strobeweg, mit N = 1000 2.180; die übrigen verlieren mehr als
`max_loss` und gehen weiter den vollen Weg. Ausrichten 27,4 gegen 27,1 und
26,6 s (Streuung), dazu 36 bis 39 Zeilen anders, davon 6 bis 7 mit anderem
Ort bei MAPQ ab 20, und 10 bis 26 Zusatzzeilen weniger. Abgeschnittene
Reads sind überwiegend stark abgeschnitten (Chimären, Adapter) und brauchen
den vollen Weg. Nicht im Code.

## Identische Verlängerung ohne Rechnung (2026-11-29)

Stimmt die Referenz auf der ganzen Länge des zu verlängernden Read-Stücks
Base für Base mit ihm überein, steht das Ergebnis der Verlängerung fest:
Maximum und Read-Ende liegen in der letzten Zeile auf der Diagonale, jeder
andere Weg braucht eine Lücke und liegt echt darunter. `extend` prüft das
vor der Rechnung und gibt das Ergebnis direkt zurück. Ein Test vergleicht
4.000 zufällige Fälle (Bandbreiten 0 bis 200, mit und ohne Z-Drop) mit
beiden Rechenwegen.

Messung (Cloud, Ganzgenom-Messsatz, je zwei Läufe): Ausgabe byte-gleich,
Zeit im Verlängern 16,65 auf 16,10 s Rechenzeit (rund 3 %). Der Gewinn ist
klein, weil gleiche Verlängerungen eines Reads schon gemerkt werden und die
teuren Reads in Wiederholungen meist abweichende Kopien haben.

Zurückschalten: `GC_VERLAENGERN_GLEICH=0`.

## Versuch: Paralog-Karte (2026-12-01)

Einstellung B (`GC_STROBE_NAH_NEHMEN=2` und weitere, siehe oben) war am Mac 27 % schneller,
verlor aber Qualität, weil dem Strobeweg bei vielen Kopien die richtige fehlt. Ein Selbstvergleich
der Referenz (Paare aus 150er-Stücken alle 300 Basen, 19,5 Mio. Reads, Cloud 374 s) ergibt:
93,1 % eindeutig, 3,75 % nahe Kopie mit 1 bis 5 gelisteten Kopien, 2,6 % mehr als 5 Kopien,
0,5 % nahe Kopie ohne Liste.

Von den 882 zusätzlichen Fehlern (Simulation, `NAH_NEHMEN=2`, `NAH_VORSICHT=0`) liegen 868 in
Bereichen mit mehr als 5 Kopien. `GC_PARALOG_KARTE=Datei` (je Zeile `contig`, `anfang`, `ende`)
markiert solche Bereiche; ein Read mit nahem Zweitem darin geht wieder den vollen Weg.
Die Karte für GRCh38 liegt unter `experimente/paralog-karte/`.

| Simulation 2 Mio. Paare | falsch mit MAPQ ≥ 20 | Reads mit nahem Zweitem im vollen Weg |
|---|---|---|
| Vorgabe H | 190 | 220.773 |
| `NAH_NEHMEN=2`, `NAH_VORSICHT=0` | 1.030 | 0 |
| dazu `GC_PARALOG_KARTE` | 223 | 91.249 |

Die Cloud-Zeiten streuen an diesem Tag zu stark (H 80 bis 113 s).

Mac (MacBook Air M5, intern), H gegen `NAH_NEHMEN=2`, `NAH_VORSICHT=0` mit Karte:

| Mac | H | mit Karte |
|---|---|---|
| 10 Mio. Paare, Rechenzeit (2 Läufe im Wechsel) | 2.165 / 2.538 s | 2.439 / 2.800 s |
| Reads mit nahem Zweitem im vollen Weg | 1,81 Mio. | 0,67 Mio. |
| 60 Mio. Paare, Ausrichten / Rechenzeit | 2.140 / 17.418 s | 2.312 / 18.731 s |
| GIAB chr20 SNV richtig / falsch | 59.284 / 1.724 | 59.284 / 1.720 |
| GIAB chr20 Indel richtig / falsch | 8.206 / 143 | 8.205 / 144 |
| Segmentduplikationen SNV-Precision | 0,8628 | 0,8654 |

Qualität gleich, aber rund 8 bis 11 % mehr Rechenzeit: Die lokalen Ausrichtungen gegen alle
Kandidaten-Kopien im Strobeweg kosten am Mac mehr als der volle Weg. Verworfen; der Schalter
bleibt für Versuche. Ohne `GC_PARALOG_KARTE` ändert sich nichts.

## Versuch: Nachsuche ab 4 nur außerhalb naher Kopien (2026-12-02)

`GC_NACHSUCHE_AB=4` sparte bei 30x 16 % Rechenzeit, kostete aber 7 falsche SNVs: Bei Reads aus
Paralogen fehlt ohne Nachsuche der Zweitort. `GC_NACHSUCHE_KARTE=Datei` (Format wie oben,
`experimente/paralog-karte/grch38_nahe_kopien.tsv`, 205 Mb) lässt die Nachsuche wie bwa
(`-r 1.5`) bei Treffern, deren erste Fundstelle in einem Bereich mit naher Kopie liegt.

| Cloud | Vorgabe H | ab 4 | ab 4 mit Karte |
|---|---|---|---|
| Simulation, falsch mit MAPQ ≥ 20 | 190 | 190 | 188 |
| Ganzgenom-Messsatz, Ausrichten (je 1 Lauf) | 23,0 s | 18,0 s | 19,9 s |
| Reads mit höherer MAPQ als H | | 1.555 | 975 |
| davon von unter 20 auf 20 und mehr | | 190 | 113 |
| Reads an anderem Ort als H | | 413 | 258 |

Die Karte nimmt gut ein Drittel der MAPQ-Anhebungen zurück. Von den übrigen 975 liegen 804
außerhalb der Karte, meist kleine Verschiebungen (50 auf 60, 40 auf 50). Offen: Mac-Tempo und
GIAB chr20. Ohne `GC_NACHSUCHE_KARTE` ändert sich nichts.
