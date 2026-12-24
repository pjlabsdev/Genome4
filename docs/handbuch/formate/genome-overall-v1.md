# Gesamtbericht für Programme: `genome.overall.v1`

Stand: gebaut (Crate `gc-report`).

`NAME.genome.report.json` neben der Seite `NAME.genome.html`. Alles darin stammt aus
[`run.json`](genome-run-v1.md) und den [Berichtsteilen](genome-report-v1.md) der Werkzeuge.

| Feld | Bedeutung |
|---|---|
| `schema`, `version`, `run`, `sample`, `input`, `assembly`, `started` | wie in `run.json` |
| `warnings[]` | was am Bericht fehlt oder nicht stimmt: `chapter`, `text.en`, `text.de` |
| `chapters[]` | ein Eintrag je Schritt |

Je Kapitel: `id`, `name`, `tool`, `version`, `state`, `reason`; `report` und `html` als Pfade;
`checksum` und `intact` (ob die Prüfsumme des Berichtsteils passt); `quality_ok` (Urteil des
Werkzeugs über seine eigene Messung); `findings[]` mit `id`, `text.en`, `text.de`, `level` (wie
sicher) und `source` (Datei und Feld, aus denen die Aussage stammt).
