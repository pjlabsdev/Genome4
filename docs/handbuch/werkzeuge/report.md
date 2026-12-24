# `genome report`

Stand: gebaut.

## Zweck
Setzt den [Gesamtbericht](../berichte.md) eines Laufs von [`genome run`](run.md) neu, ohne etwas neu
zu rechnen. Nützlich nach einer neuen Fassung von Genome oder wenn der Bericht gelöscht wurde.

## Aufruf
```bash
genome report ORDNER
```

## Eingaben
`run.json` und die Berichtsteile der Werkzeuge im Ordner des Laufs.

## Ausgaben
`NAME.genome.html` und `NAME.genome.report.json`
([`genome.overall.v1`](../formate/genome-overall-v1.md)). Die Pfade stehen auf der Standardausgabe.

## Grenzen
Fehlt ein Berichtsteil oder passt seine Prüfsumme nicht, steht das im Bericht; nachgerechnet wird
nichts.
