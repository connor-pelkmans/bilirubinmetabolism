# Bilirubin Studio

The local application that queues and runs the sensitivity sweep. It serves a web
interface on `http://127.0.0.1:47821`, runs four sweep points at a time, applies the
pre-registered validity and stop rules, and drives `lhs_cc3d_analyze.py` when a batch
finishes.

| File | Role |
|---|---|
| `studio.py` | The whole application: queue, runner, plan state, analysis trigger, web UI |
| `Build Studio.bat` | Packages it into the standalone executable |
| `Run Studio without building.bat` | Runs it straight from source, for development |
| `README.md` | Its own usage notes |

The packaged `Bilirubin Studio.exe` is not tracked here — rebuild it from this source.

Its HTTP interface takes `GET /api/plan` for queue and stop-rule state, and
`POST /api/plan/action` with `{act: 'start_b1' | 'start_b2' | 'check_stop'}`. Requests
carry the session token in an `X-Studio-Token` header; the token is embedded in the
served page. `start_b1` and `start_b2` also requeue runs that stopped when the
workstation went down.

`../tools/cpu_pinner.py` gives each of the four concurrent runs its own block of
physical cores and raises them to Windows High priority.
