# Berichte

Stand: gebaut (Crate `gc-report`). Eigenständig schreibt Genome außerdem den Überblick über eine BAM
([`bam-bericht`](werkzeuge/bam-bericht.md)).

## Grundsatz

- Jedes Werkzeug (HLA, BRCA, KIR, Lp(a), APOE und alle anderen) erstellt einen eigenständigen
  Bericht, auch ohne Genome.
- Der Gesamtbericht rechnet nichts. Er setzt die Berichtsteile der Werkzeuge zusammen; jede Zahl ist
  zum Werkzeugbericht rückverfolgbar.

## Drei Ebenen je Werkzeug

1. Ergebnis `NAME.json` ([Ergebnis-Hülle](formate/ergebnis-huelle.md) oder das Schema des
   Werkzeugs): die Fakten.
2. Berichtsteil `NAME.report.json` ([`genome.report.v1`](formate/genome-report-v1.md)): die
   Darstellung.
3. Seite `NAME.html` des Werkzeugs, gesetzt aus Ergebnis und Berichtsteil.

## Gesamtbericht

`NAME.genome.html` ist eine einzelne Datei ohne Zugriffe ins Netz, Englisch und Deutsch umschaltbar,
auch ohne JavaScript, hell und dunkel, mit Seitenzahlen im Druck. Aufbau:

- Kopf: Probe, Eingabe, Referenz, Fassung, Hinweis auf fehlende und auffällige Teile
- Übersicht: die Kernaussagen aller Werkzeuge. Was ein Werkzeug nicht als sicher einstuft, trägt die
  Worte „teilweise sicher“ oder „nicht sicher“; stehen weitere Aussagen nur im Kapitel, nennt die
  Übersicht, wie viele davon nicht ganz sicher sind
- je Werkzeug ein Kapitel: Ergebnisse, Grafiken, Qualität, Bedeutung, Methode, Validierung, Grenzen,
  Literatur, dazu der Verweis auf die eigene Seite des Werkzeugs
- was nicht gelaufen ist, mit Grund

Für Programme steht dasselbe Gerüst in
[`NAME.genome.report.json`](formate/genome-overall-v1.md).

Ein Berichtsteil, dessen Prüfsumme nicht passt, wird gezeigt und als geändert gekennzeichnet.

Einzelheiten zum Plan: [Plan Abschnitt 14](../plan/Genome-4.0-Plan.md).
