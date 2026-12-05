# How `app.py` works

`app.py` is the **server and process host** for the nartfem Strain Calculator. It owns none of the
pavement math — that lives in `nartfem_strains.py` (and `matlea_core.py` / `matlea_strains.py`). Its
only jobs are:

1. Serve the single HTML page (`app_page.PAGE`) to a browser on `127.0.0.1`.
2. Accept analysis requests over a tiny HTTP/JSON API, run them on a background thread, and stream
   progress + results back.
3. Stay alive while the user is working and shut itself down cleanly when they finish.

Nothing leaves the machine: the socket is bound to loopback (`127.0.0.1`) only.

```
browser  ⇄  HTTP/JSON on 127.0.0.1  ⇄  Handler  ⇄  Job (background thread)  ⇄  nartfem_strains.run_all
```

---

## 1. Startup and imports (module top, lines 1–28)

```python
HERE = os.path.dirname(os.path.abspath(__file__))
for p in (HERE, os.path.dirname(HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)
import nartfem_strains as ns
from app_page import PAGE
from app_examples import EXAMPLES
```

Before importing anything local, `app.py` puts **its own folder** (`HERE = strain_app/`) and **its
parent** (the repo root, which contains the `nartfem/` package) on `sys.path`. That is what lets
`import nartfem_strains`, `from app_page import PAGE`, and `nartfem_strains`'s own
`import nartfem...` all resolve whether you launch from PyCharm, from a terminal in any directory, or
from the frozen one-file executable. This is the mechanism described in the PyCharm run notes: you do
**not** need to set a working directory.

- `PAGE` is the entire front-end (HTML + CSS + JS) as one string — imported once and served verbatim.
- `EXAMPLES` is the built-in menu data, served to the page as JSON.
- `APP_NAME` / `IDLE_EXIT_S` are constants; `IDLE_EXIT_S = 240` is the idle-shutdown timeout
  (see the watchdog, §7).

---

## 2. `_finite(o)` — JSON sanitiser (lines 31–39)

```python
def _finite(o):
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):  return {k: _finite(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_finite(v) for v in o]
    return o
```

A recursive walk that replaces any `NaN` / `Infinity` float with `None`. Python's `json.dumps` will
happily emit the tokens `NaN` and `Infinity`, but those are **not valid JSON**, so the browser's
`JSON.parse` throws and the page hangs waiting for a result that never parses. Every response body
goes through `_finite` in `_send` (§5), so a non-finite value anywhere in a result (e.g. a MatLEA
case that could not be solved) becomes a clean `null` the page renders as "–". This is defensive: the
engines try not to emit non-finite numbers, but this guarantees the transport never breaks.

Used by: `Handler._send`.

---

## 3. The `Job` class — one analysis at a time (lines 42–91)

`Job` wraps a **single** background analysis so the HTTP handler can return instantly and the browser
can poll for progress. There is exactly one global instance, `JOB` (line 94).

State fields: `running`, `cancel`, `log` (list of strings), `done` / `total` (batch progress),
`result`, `error`, `id` (increments per run), `t0` / `elapsed` (timing). A `threading.Lock` guards the
start transition.

### `start(self, data, engines) -> bool` (lines 56–67)
Atomically (under `self.lock`): if a job is already `running`, returns `False` (the API turns this
into "An analysis is already running"). Otherwise it resets the state, bumps `id`, records `engines`,
and launches `_work` on a **daemon** thread. Returns `True`. Daemon = the thread won't keep the
process alive on its own.

### `_work(self, data)` (lines 75–85)
The thread body. Calls the real engine:
```python
self.result = ns.run_all(data, log=self._log, progress=self._progress,
                         cancelled=lambda: self.cancel, engines=self.engines)
```
It passes three callbacks into `run_all`:
- `log=self._log` — the engine's log lines are appended to `self.log`.
- `progress=self._progress` — batch sweeps report `(done, total)`.
- `cancelled=lambda: self.cancel` — the engine checks this between cases so **Stop** works.

Error handling is deliberate: a `ns.InputError` (a problem the user can fix) is stored verbatim in
`self.error`; any **other** exception is caught and replaced with a generic message **without a
traceback** — the packaged app must not leak source paths or internals. `finally` always records
`elapsed` and clears `running`, so the page's poll loop can end even if the engine raised.

### `_log` / `_progress` (lines 69–73)
Tiny sinks the engine calls. `_log(*a)` joins args into one line and appends. `_progress(done, total)`
stores counts for the progress bar.

### `status(self, since) -> dict` (lines 87–91)
Builds the poll response. `since` is the number of log lines the browser has already seen, so only
`self.log[since:]` (the new lines) are sent — the log streams incrementally instead of resending the
whole thing each poll. While `running`, `result` is `None` (nothing to show yet) and `elapsed` is the
live running time; once finished, `result` is the full `run_all` output and `elapsed` is final.

---

## 4. Module globals (lines 94–96)

```python
JOB = Job()
LAST_SEEN = [time.time()]
SERVER = [None]
```

`LAST_SEEN` and `SERVER` are **one-element lists** used as mutable holders so inner functions
(`do_GET`, `_watchdog`, `_shutdown`) can update the value without a `global` statement.
`LAST_SEEN[0]` is the timestamp of the last request from the page (refreshed on every GET/POST);
`SERVER[0]` holds the server object so `_shutdown` can stop it.

---

## 5. `parse_json` and the `Handler` (lines 99–178)

### `parse_json(text) -> (data, error)` (lines 99–103)
Parses the user's input textarea. On failure it returns a friendly message **with the line and
column** from the `JSONDecodeError`, which the page shows in red under the input box.

### `class Handler(BaseHTTPRequestHandler)`
One instance per request (the stdlib default). `protocol_version = "HTTP/1.1"` enables keep-alive;
`log_message` is overridden to a no-op so the console isn't spammed with request logs.

#### `_send(self, body, ctype, code)` (lines 112–121)
The single response writer. If `body` isn't already bytes, it is `json.dumps(_finite(body))`-encoded
(so NaN→null, §2). It sets `Content-Type`, an explicit `Content-Length` (required for HTTP/1.1
keep-alive), and `Cache-Control: no-store` so the browser never caches a stale page or result.

#### `_body(self) -> dict` (lines 123–129)
Reads exactly `Content-Length` bytes of a POST and parses them as JSON, returning `{}` on any
problem. Used by every POST handler.

#### `do_GET` (lines 131–149) — the read endpoints
| path | returns |
|---|---|
| `/` or `/index.html` | the whole `PAGE` HTML (the only non-JSON response) |
| `/favicon.ico` | `204 No Content` (stops the browser's favicon 404) |
| `/api/examples` | `{examples, version}` — the dropdown data + `nartfem_strains.__version__` |
| `/api/job` | `JOB.status(since)` — the poll endpoint; `?since=N` trims already-seen log lines |
| anything else | `404` |

Every GET refreshes `LAST_SEEN[0]` (keeps the watchdog from exiting while the page is active).

#### `do_POST` (lines 151–178) — the action endpoints
| path | behaviour |
|---|---|
| `/api/run` | parse the input, validate, start a `Job` |
| `/api/stop` | set `JOB.cancel = True` (the engine stops between cases) |
| `/api/ping` | no-op keep-alive (the page pings every 20 s so the watchdog knows it's there) |
| `/api/quit` | reply `ok`, then shut the server down on a short delay |

`/api/run` does the **early validation** so the user gets an instant, specific error instead of a
failed background job: it `parse_json`s the text, normalises `engines` to a subset of
`("nartfem","matlea")`, then calls `ns.expand_sweep(data)` (to count batch cases and catch a bad
sweep) and `ns.build_load(...)` (to catch a bad load) — both raise `ns.InputError` with a clear
message on bad input. Only if that passes does it `JOB.start(...)`; it returns `{ok, id, total}` where
`total` is the number of batch cases (drives the progress bar).

---

## 6. Shutdown helpers

### `_shutdown()` (lines 181–184)
Sleeps briefly (so the `/api/quit` response can flush to the browser first) then calls
`SERVER[0].shutdown()`, which makes `serve_forever()` return.

### `_watchdog()` (lines 187–191)
Runs on its own daemon thread (started in `main`). Every 5 s it checks: if **no job is running** and
the page hasn't been heard from for `IDLE_EXIT_S` (240 s), it shuts the server down. This is what lets
the app exit on its own if you just close the browser tab without clicking Quit — the pings stop, the
timer lapses, the process ends. A running analysis never triggers it.

---

## 7. `_free_port` and `main` — the host (lines 194–224)

### `_free_port(preferred=8765)` (lines 194–204)
Tries to `bind` 8765, then 8766…8784, then `0` (let the OS pick any free port). Returns the first port
that binds. This is why the URL may read 8766 etc. if a previous instance still holds 8765 — the app
never fails to start just because the default port is busy.

### `main(open_browser=True, port=None)` (lines 207–224)
The run sequence:
1. Pick a port (`_free_port`) unless one was passed.
2. Create a `ThreadingHTTPServer` bound to `127.0.0.1` — **threading** so a long analysis on one
   connection doesn't block the page's poll requests on another; `daemon_threads = True` so worker
   threads don't hold the process open.
3. Store it in `SERVER[0]`.
4. Print the URL — wrapped in `try/except` because a **windowed** packaged build has no console and
   `print` would raise.
5. Start the `_watchdog` thread.
6. After 0.6 s, open the browser at the URL (`webbrowser.open`) unless `--no-browser`.
7. `serve_forever()` — blocks here handling requests until `_shutdown` (Quit or watchdog) or
   Ctrl-C.

---

## 8. `selftest` and the CLI entry (lines 227–241)

### `selftest()` (lines 227–234)
Runs every example once through `run_all` (nartfem only) and prints the two headline strains. It
touches no sockets, so it's the quick way to confirm a **packaged** build works
(`nartfem_strains.exe --selftest`) and to catch a regression after a code change.

### `if __name__ == "__main__":` (lines 237–241)
Argument handling:
- `--selftest` → run the self-test and exit.
- otherwise → `main(...)`, with `--no-browser` (don't auto-open) and `--port N` (force a port)
  honoured. These flags are what the screenshot/test tooling uses.

---

## 9. The request/response protocol (how the page drives it)

A full run, from the browser's side (all in `app_page.PAGE`'s JavaScript):

1. **Load** — `GET /` returns the page; the page then `GET /api/examples` to fill the dropdown.
2. **Run** — on Run, `POST /api/run {text, engines}`. The server validates and starts the job,
   replying `{ok, id, total}`.
3. **Poll** — the page then `GET /api/job?since=<n_log_seen>` every ~350 ms. Each reply carries any
   **new** log lines, `done/total` progress, and — once `running` is false — the full `result` (or an
   `error`). The page appends the log, advances the progress bar, and when the result arrives it
   renders the tiles/charts/tables and stops polling.
4. **Stop** — Stop sends `POST /api/stop`; the engine notices `cancelled()` between cases.
5. **Keep-alive** — a `POST /api/ping` every 20 s tells the watchdog the page is still open.
6. **Quit** — Quit sends `POST /api/quit`; the server replies then shuts down.

Why polling instead of a persistent connection (WebSocket/SSE)? It keeps the whole app on the Python
standard library with no dependencies — important for the small, single-file packaged build — and the
work is coarse-grained (seconds), so 350 ms polling is plenty responsive.

---

## 10. Concurrency and safety model, in one paragraph

There is **one** analysis at a time (`JOB`): `start` refuses a second while one runs, so the single
`Job` instance is never contended for its result. The HTTP server is multi-threaded only so that poll
requests stay responsive while the analysis thread is busy; the analysis itself is one background
daemon thread. All exceptions from the engine are caught in `_work` — user-fixable ones surface as
clear messages, everything else becomes a generic error with no traceback, so the packaged app never
shows source paths or internals. The socket is loopback-only, responses are `no-store`, and the
process is designed to end on its own (watchdog) if the user simply walks away.

---

## 11. One-line map of the call graph

```
__main__ ──▶ main ──▶ _free_port
                 └─▶ ThreadingHTTPServer(Handler) ──▶ serve_forever
                 └─▶ _watchdog (thread) ──▶ _shutdown
Handler.do_GET  ──▶ _send(_finite(...))        [/, /api/examples, /api/job→JOB.status]
Handler.do_POST ──▶ parse_json, ns.expand_sweep, ns.build_load, JOB.start ──▶ Job._work ──▶ ns.run_all
                 └─▶ JOB.cancel / _shutdown     [/api/stop, /api/quit]
```
