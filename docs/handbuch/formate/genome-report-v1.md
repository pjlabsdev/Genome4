# Berichtsteil eines Werkzeugs: `genome.report.v1`

Stand: gebaut. Geschrieben von den Werkzeugen (`NAME.report.json`), gelesen von `gc-report`.

| Feld | Inhalt |
|---|---|
| `head` | Titel, Werkzeug, Fassung, Commit, Probe, Eingaben, Referenz, Daten, Laufzeit, Prüfsumme des Ergebnisses |
| `findings[]` | Kernaussagen: `id`, `text`, `certainty.level`, `source` |
| `results[]` | Tabellen (`table`), Grafiken (`chart`: `bar`, `stacked_bar`, `interval`, `line`) und Werte (`value`) |
| `quality` | `ok` und die einzelnen Prüfungen `items[]` |
| `meaning`, `method`, `validation`, `limits`, `references` | Texte |
| `messages.en`, `messages.de` | alle Texte als Zeilen `schlüssel = Text mit { $wert }` |
| `checksum` | CRC-32 über das JSON ohne dieses Feld, ohne Leerraum |

Ein Text ist ein Verweis `{ "key": ..., "args": ... }` auf `messages`. Fehlt ein Schlüssel in der
gewählten Sprache, steht der Schlüssel selbst im Bericht, damit die Lücke auffällt.

Ein Teil mit falscher Prüfsumme wird gezeigt und als geändert gekennzeichnet. Ein Teil mit anderem
Schema wird nicht übernommen.
