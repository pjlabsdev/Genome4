# Werkzeugliste `genome.tools.v1` und Paketinhalt `genome.tools-lock.v1`

Stand: gebaut.

## `tools.json`

Liegt im Wurzelordner des Repositorys. Sie legt fest, welche Werkzeuge in welcher Fassung zu
Genome 4 gehören; `genome-paket` baut danach die [Pakete](../pakete.md).

| Feld | Bedeutung |
|---|---|
| `schema` | `genome.tools.v1` |
| `tools[].id` | Schritt im Ablauf, z. B. `hla` |
| `tools[].repo` | GitHub-Repository, `https://github.com/besitzer/name` |
| `tools[].bin` | Name des Programms |
| `tools[].version` | Version in der `Cargo.toml` dieses Commits |
| `tools[].commit` | voller Commit, 40 Hexziffern, nie ein Zweig oder Tag |

Weitere Felder sind erlaubt und werden beim Paketbau nicht beachtet.

## `tools.lock.json`

Entsteht beim Bau und liegt im Paket. Sie beschreibt, was wirklich darin ist.

| Feld | Bedeutung |
|---|---|
| `schema` | `genome.tools-lock.v1` |
| `system` | z. B. `macos-arm64` |
| `rustc` | Version des Compilers |
| `genome` | Eintrag für `genome` selbst |
| `tools[]` | je Werkzeug `id`, `repo`, `bin`, `version`, `commit` und `sha256` des Programms |

`sha256` gilt für die ausgelieferte Datei, unter macOS also nach dem Signieren.
