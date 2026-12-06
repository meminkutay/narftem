"""nartfem Strain Calculator - a small application around nartfem_strains.

Two ways to run the same program:

LOCAL (default)   python app.py
    Serves one page on 127.0.0.1 (http://127.0.0.1:8765/) and opens it in the
    default browser.  One user, no password.  Nothing leaves the computer.  Ends
    when the page is closed (or with the Quit button).  This is also what the
    packaged one-file program does.

WEB               python app.py --web
    For a hosting service (see render.yaml and DEPLOY_RENDER.md).  Listens on all
    network interfaces on the port given by the PORT environment variable, asks
    every visitor for a password, keeps each visitor's analysis separate, limits
    how many analyses run at once, and never shuts itself down.

    Environment variables (web mode):
      NARTFEM_STRAIN_PASSWORD      required - the password visitors must enter
      PORT                         port to listen on (hosting services set it; default 10000)
      NARTFEM_STRAIN_MAX_RUNS      analyses allowed to run at the same time (default 1)
      NARTFEM_STRAIN_MAX_CASES     most sweep cases accepted per run (default 24)
      NARTFEM_STRAIN_SESSION_HOURS hours without activity before a visitor must
                                   sign in again (default 12)

Other commands:
    python app.py --selftest        run every example once and print key results
    python app.py --port 8800       local mode on another port
    python app.py --no-browser      local mode without opening the browser
"""
from __future__ import annotations
import hmac
import json
import math
import os
import secrets
import socket
import sys
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
for p in (HERE, os.path.dirname(HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

import nartfem_strains as ns                     # noqa: E402
from app_page import PAGE                        # noqa: E402
from app_examples import EXAMPLES                # noqa: E402

APP_NAME = "nartfem Strain Calculator"
IDLE_EXIT_S = 240          # local mode: quit when the page has not been heard from for this long
MAX_BODY = 2_000_000       # largest request body accepted (bytes) - footprints can be large
COOKIE = "nartfem_strain_session"
MAX_SESSIONS = 200
LOGIN_TRIES = 5            # wrong passwords allowed per address ...
LOGIN_WINDOW_S = 600       # ... within this many seconds, then the address must wait


class Config:
    web = False
    password = ""
    max_runs = 1
    max_cases = 24
    session_s = 12 * 3600.0


CFG = Config()
RUN_SLOTS = [threading.BoundedSemaphore(1)]      # replaced in main_web() for web mode


def _finite(o):
    """Recursively replace NaN/Infinity floats with None so the payload is valid JSON."""
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):
        return {k: _finite(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_finite(v) for v in o]
    return o


# ------------------------------------------------------------------ jobs
class Job:
    """One visitor's analysis.  Runs in its own thread; waits for a free run
    slot first, so at most CFG.max_runs analyses compute at the same time."""

    def __init__(self):
        self.lock = threading.Lock()
        self.running = False
        self.queued = False
        self.cancel = False
        self.log = []
        self.done = 0
        self.total = 0
        self.result = None
        self.error = None
        self.id = 0
        self.t0 = 0.0
        self.elapsed = 0.0
        self.engines = ("nartfem",)

    def start(self, data, engines=("nartfem",)):
        with self.lock:
            if self.running:
                return False
            self.running, self.queued, self.cancel = True, True, False
            self.log, self.done, self.total = [], 0, 0
            self.result, self.error = None, None
            self.id += 1
            self.t0 = time.time()
            self.engines = engines
        threading.Thread(target=self._work, args=(data,), daemon=True).start()
        return True

    def _log(self, *a):
        self.log.append(" ".join(str(x) for x in a))

    def _progress(self, done, total):
        self.done, self.total = done, total

    def _work(self, data):
        slots = RUN_SLOTS[0]
        got = False
        try:
            while not got:
                if self.cancel:
                    raise ns.InputError("Stopped.")
                got = slots.acquire(timeout=0.5)
            self.queued = False
            self.t0 = time.time()
            self.result = ns.run_all(data, log=self._log, progress=self._progress,
                                     cancelled=lambda: self.cancel, engines=self.engines)
        except ns.InputError as e:
            self.error = str(e)
        except MemoryError:
            self.error = ("The model is too large for this server. Use a coarser mesh or "
                          "fewer cases.")
        except Exception as e:                                # no traceback: nothing about the code is shown
            self.error = "The analysis failed (%s: %s). Check the input values." % (type(e).__name__, e)
        finally:
            if got:
                slots.release()
            self.elapsed = time.time() - self.t0
            self.queued = False
            self.running = False

    def status(self, since):
        return dict(id=self.id, running=self.running, queued=self.queued, done=self.done,
                    total=self.total, log=self.log[since:], n_log=len(self.log), error=self.error,
                    elapsed=(time.time() - self.t0) if self.running else self.elapsed,
                    result=None if self.running else self.result)


# ------------------------------------------------------------------ sessions
class Session:
    def __init__(self):
        self.job = Job()
        self.seen = time.time()


SESSIONS = {}                      # token -> Session   (local mode: the single key "local")
SESS_LOCK = threading.Lock()
FAILS = {}                         # address -> list of times of wrong passwords
LAST_SEEN = [time.time()]
SERVER = [None]


def _new_session():
    with SESS_LOCK:
        if len(SESSIONS) >= MAX_SESSIONS:          # drop the longest-idle one that is not computing
            idle = sorted((s.seen, k) for k, s in SESSIONS.items() if not s.job.running)
            if idle:
                SESSIONS.pop(idle[0][1], None)
        token = secrets.token_urlsafe(32)
        SESSIONS[token] = Session()
        return token


def _janitor():
    """Web mode: forget visitors who have been away longer than the session time."""
    while True:
        time.sleep(300)
        now = time.time()
        with SESS_LOCK:
            for k in [k for k, s in SESSIONS.items()
                      if now - s.seen > CFG.session_s and not s.job.running]:
                SESSIONS.pop(k, None)
            for a in [a for a, t in FAILS.items() if not t or now - t[-1] > LOGIN_WINDOW_S]:
                FAILS.pop(a, None)


def parse_json(text):
    try:
        return json.loads(text), None
    except json.JSONDecodeError as e:
        return None, "The input is not valid JSON: %s at line %d, column %d." % (e.msg, e.lineno, e.colno)


# ------------------------------------------------------------------ http
class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    server_version = "nartfemStrain"
    sys_version = ""

    def log_message(self, *a):
        pass

    def _send(self, body, ctype="application/json", code=200, cookie=None):
        if not isinstance(body, (bytes, bytearray)):
            # NaN / Infinity are not valid JSON and break the browser's JSON.parse; send null instead.
            body = json.dumps(_finite(body)).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Referrer-Policy", "no-referrer")
        if cookie is not None:
            self.send_header("Set-Cookie", cookie)
        self.end_headers()
        self.wfile.write(body)

    def _body(self):
        try:
            n = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            n = 0
        if n > MAX_BODY:
            self.close_connection = True
            self._send(dict(ok=False, error="The request is too large."), code=413)
            return None
        raw = self.rfile.read(n) if n > 0 else b"{}"
        try:
            d = json.loads(raw.decode("utf-8"))
            return d if isinstance(d, dict) else {}
        except Exception:
            return {}

    def _address(self):
        if CFG.web:                                # behind the hosting service's proxy
            fwd = self.headers.get("X-Forwarded-For", "")
            if fwd:
                return fwd.split(",")[0].strip()
        return self.client_address[0]

    def _https(self):
        return self.headers.get("X-Forwarded-Proto", "").split(",")[0].strip() == "https"

    def _cookie(self, token, max_age):
        return "%s=%s; Path=/; HttpOnly; SameSite=Strict; Max-Age=%d%s" % (
            COOKIE, token, max_age, "; Secure" if self._https() else "")

    def _session(self):
        """The visitor's Session, or None when not signed in (web mode)."""
        if not CFG.web:
            with SESS_LOCK:
                s = SESSIONS.get("local")
                if s is None:
                    s = SESSIONS["local"] = Session()
            return s
        token = self._token()
        if not token:
            return None
        with SESS_LOCK:
            s = SESSIONS.get(token)
            if s is not None:
                if time.time() - s.seen > CFG.session_s and not s.job.running:
                    SESSIONS.pop(token, None)
                    return None
                s.seen = time.time()
        return s

    def _token(self):
        for part in (self.headers.get("Cookie") or "").split(";"):
            k, _, v = part.strip().partition("=")
            if k == COOKIE:
                return v
        return None

    def _login(self, body):
        addr, now = self._address(), time.time()
        with SESS_LOCK:
            recent = [t for t in FAILS.get(addr, []) if now - t < LOGIN_WINDOW_S]
            FAILS[addr] = recent
            blocked = len(recent) >= LOGIN_TRIES
        if blocked:
            self._send(dict(ok=False, error="Too many wrong passwords. Wait ten minutes and "
                                            "try again."), code=429)
            return
        given = str(body.get("password") or "")
        if hmac.compare_digest(given.encode("utf-8"), CFG.password.encode("utf-8")):
            with SESS_LOCK:
                FAILS.pop(addr, None)
            self._send(dict(ok=True), cookie=self._cookie(_new_session(), int(CFG.session_s)))
        else:
            time.sleep(0.6)
            with SESS_LOCK:
                FAILS.setdefault(addr, []).append(now)
            self._send(dict(ok=False, error="That password is not correct."), code=403)

    # -- routes
    def do_GET(self):
        LAST_SEEN[0] = time.time()
        path = self.path.split("?")[0]
        if path == "/healthz":
            self._send(dict(ok=True))
            return
        if path == "/favicon.ico":
            self.send_response(204); self.send_header("Content-Length", "0"); self.end_headers()
            return
        sess = self._session()
        if path in ("/", "/index.html"):
            self._send((PAGE if sess else LOGIN_PAGE).encode("utf-8"), "text/html; charset=utf-8")
        elif sess is None:
            self._send(dict(error="signed out"), code=401)
        elif path == "/api/examples":
            self._send(dict(examples=EXAMPLES, version=ns.__version__, web=CFG.web))
        elif path == "/api/job":
            since = 0
            if "since=" in self.path:
                try:
                    since = max(0, int(self.path.split("since=")[1].split("&")[0]))
                except ValueError:
                    since = 0
            self._send(sess.job.status(since))
        else:
            self._send(dict(error="not found"), code=404)

    def do_HEAD(self):                             # some uptime checks use HEAD
        self.send_response(200); self.send_header("Content-Length", "0"); self.end_headers()

    def do_POST(self):
        LAST_SEEN[0] = time.time()
        path = self.path.split("?")[0]
        body = self._body()
        if body is None:
            return
        if CFG.web and path == "/api/login":
            self._login(body)
            return
        sess = self._session()
        if sess is None:
            self._send(dict(error="signed out"), code=401)
            return
        if CFG.web and path == "/api/logout":
            with SESS_LOCK:
                SESSIONS.pop(self._token(), None)
            self._send(dict(ok=True), cookie=self._cookie("", 0))
        elif path == "/api/run":
            data, err = parse_json(body.get("text", ""))
            if err:
                self._send(dict(ok=False, error=err)); return
            engines = [e for e in ("nartfem", "matlea") if e in (body.get("engines") or ["nartfem"])] or ["nartfem"]
            try:
                n = len(ns.expand_sweep(data)) if isinstance(data, dict) else 0     # early input check
                if isinstance(data, dict):
                    ns.build_load(data.get("load"))
            except ns.InputError as e:
                self._send(dict(ok=False, error=str(e))); return
            if CFG.web and n > CFG.max_cases:
                self._send(dict(ok=False, error="This server accepts at most %d sweep cases per "
                                                "run; this input has %d." % (CFG.max_cases, n)))
                return
            if not sess.job.start(data, engines=engines):
                self._send(dict(ok=False, error="An analysis is already running.")); return
            self._send(dict(ok=True, id=sess.job.id, total=n))
        elif path == "/api/stop":
            sess.job.cancel = True
            self._send(dict(ok=True))
        elif path == "/api/ping":
            self._send(dict(ok=True))
        elif path == "/api/quit" and not CFG.web:             # local mode only
            self._send(dict(ok=True))
            threading.Thread(target=_shutdown, daemon=True).start()
        else:
            self._send(dict(error="not found"), code=404)


def _shutdown():
    time.sleep(0.3)
    if SERVER[0]:
        SERVER[0].shutdown()


def _watchdog():
    """Local mode: quit some minutes after the page was closed."""
    while True:
        time.sleep(5)
        busy = any(s.job.running for s in list(SESSIONS.values()))
        if not busy and time.time() - LAST_SEEN[0] > IDLE_EXIT_S:
            _shutdown(); return


def _free_port(preferred=8765):
    for port in list(range(preferred, preferred + 20)) + [0]:
        try:
            s = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
            s.bind(("127.0.0.1", port))
            port = s.getsockname()[1]
            s.close()
            return port
        except OSError:
            continue
    raise RuntimeError("no free port")


def _env_number(name, default, lo, hi):
    try:
        v = float(os.environ.get(name, "") or default)
    except ValueError:
        v = default
    return min(max(v, lo), hi)


# ------------------------------------------------------------------ start
def main(open_browser=True, port=None):
    """LOCAL mode: 127.0.0.1, one user, no password, opens the browser."""
    CFG.web = False
    port = port or _free_port()
    srv = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    srv.daemon_threads = True
    SERVER[0] = srv
    url = "http://127.0.0.1:%d/" % port
    try:
        print("%s is running at %s\nLeave this window open while you work; close the browser "
              "page to quit." % (APP_NAME, url), flush=True)
    except Exception:
        pass                                                   # windowed build: no console
    threading.Thread(target=_watchdog, daemon=True).start()
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    srv.server_close()


def main_web(port=None):
    """WEB mode: all interfaces, password, one session per visitor, run limit."""
    CFG.web = True
    CFG.password = os.environ.get("NARTFEM_STRAIN_PASSWORD", "")
    if len(CFG.password) < 8:
        sys.exit("Web mode needs a password of at least 8 characters in the environment "
                 "variable NARTFEM_STRAIN_PASSWORD. (For use on your own computer without a "
                 "password, start the program without --web.)")
    CFG.max_runs = int(_env_number("NARTFEM_STRAIN_MAX_RUNS", 1, 1, 16))
    CFG.max_cases = int(_env_number("NARTFEM_STRAIN_MAX_CASES", 24, 1, 500))
    CFG.session_s = 3600.0 * _env_number("NARTFEM_STRAIN_SESSION_HOURS", 12, 0.25, 720)
    RUN_SLOTS[0] = threading.BoundedSemaphore(CFG.max_runs)
    port = port or int(_env_number("PORT", 10000, 1, 65535))
    srv = ThreadingHTTPServer(("0.0.0.0", port), Handler)
    srv.daemon_threads = True
    SERVER[0] = srv
    print("%s (web mode) is listening on port %d; at most %d analysis run(s) at a time, "
          "up to %d sweep case(s) per run." % (APP_NAME, port, CFG.max_runs, CFG.max_cases), flush=True)
    threading.Thread(target=_janitor, daemon=True).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    srv.server_close()


def selftest():
    """Run every example once and print the critical strains (checks a packaged build)."""
    for ex in EXAMPLES:
        out = ns.run_all(ex["data"], log=lambda *a: None, engines=["nartfem"])
        r = out["rows"][0]
        print("%-48s cases %2d   tensile %8.1f   subgrade %9.1f microstrain" % (
            ex["label"][:48], len(out["rows"]), r["nartfem_eps_h_max"], r["nartfem_eps_zz_subgrade"]), flush=True)
    print("self-test finished.")


# A minimal sign-in page for web mode (local mode never serves it).
LOGIN_PAGE = """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>nartfem Strain Calculator - sign in</title>
<style>
 body{font:16px/1.5 -apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;
      background:#f4f5f7;color:#1c2330;margin:0;display:flex;min-height:100vh;
      align-items:center;justify-content:center}
 .card{background:#fff;border:1px solid #d9dee6;border-radius:12px;padding:28px 30px;
       width:320px;box-shadow:0 6px 24px rgba(20,30,50,.08)}
 h1{font-size:18px;margin:0 0 4px} p{color:#5b6472;margin:0 0 18px;font-size:14px}
 label{display:block;font-size:13px;color:#5b6472;margin-bottom:6px}
 input{width:100%;box-sizing:border-box;padding:10px 12px;font-size:15px;
       border:1px solid #c4ccd6;border-radius:8px}
 button{margin-top:16px;width:100%;padding:11px;font-size:15px;font-weight:600;color:#fff;
        background:#2558c8;border:0;border-radius:8px;cursor:pointer}
 button:hover{background:#1e49a8} .err{color:#c0392b;font-size:13px;min-height:18px;margin-top:10px}
</style></head><body>
<form class="card" onsubmit="return go(event)">
 <h1>nartfem Strain Calculator</h1>
 <p>Enter the password to continue.</p>
 <label for="pw">Password</label>
 <input id="pw" type="password" autocomplete="current-password" autofocus>
 <button type="submit">Sign in</button>
 <div class="err" id="err"></div>
</form>
<script>
async function go(e){e.preventDefault();
 var err=document.getElementById('err');err.textContent='';
 var r=await fetch('/api/login',{method:'POST',headers:{'Content-Type':'application/json'},
   body:JSON.stringify({password:document.getElementById('pw').value})});
 var d=await r.json().catch(function(){return {};});
 if(d.ok){location.reload();}else{err.textContent=d.error||'Sign-in failed.';}
 return false;}
</script></body></html>"""


if __name__ == "__main__":
    _port = int(sys.argv[sys.argv.index("--port") + 1]) if "--port" in sys.argv else None
    if "--selftest" in sys.argv:
        selftest(); sys.exit(0)
    elif "--web" in sys.argv:
        main_web(port=_port)
    else:
        main(open_browser="--no-browser" not in sys.argv, port=_port)
