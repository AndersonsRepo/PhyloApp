# PhyloApp Modernization — SPEC

**Repo:** AndersonsRepo/PhyloApp (public) · **Last commit:** 2022-08-18 · **Stack:** Flask 1.1.2 / Python 3.7 / Google App Engine flex
**Reviewed:** 2026-07-15 by 5-agent swarm + synthesis; all load-bearing claims re-verified against source.

---

## State: why it doesn't run today (two independent reasons)

1. **Native Linux-only binaries.** `execs/FastTree` and `execs/spidey.linux.64` are ELF x86-64 (GNU/Linux) — *verified with `file`*. They cannot execute on macOS arm64 at all (wrong OS format + CPU arch, not Rosetta-eligible). A third tool the pipeline calls, **`clustalo`, is missing from `execs/` entirely** — the multiple-sequence-alignment path fails file-not-found even on a correct Linux host.
2. **Python-3.7-era pinned stack.** `requirements.txt` pins compiled wheels (numpy 1.20.1, pandas 1.2.3, matplotlib 3.3.4, Pillow 8.1.1) with no cp311/cp312 wheels; a plain `pip install` on Python 3.12 fails (distutils removed).

**Conclusion:** there is no native-Mac path. Everything runs in a `linux/amd64` container (Docker is already installed on this host).

Good news the review surfaced: the SQL surface is **clean** (parameterized `sqlite3` throughout, not the ORM) — so the scary SQLAlchemy-2.0 / pandas-2 / numpy-2 code migrations are mostly moot. The real code blockers are import-time and only bite once you upgrade.

---

## 🔴 URGENT (independent of either scope)

- [ ] **Rotate the NCBI Entrez API key** — a live key + email are hardcoded ~9× in `src/collector.py` and sit in the **public** git history. Rotating the env var alone does NOT fix history; anyone with the repo URL already has the credential. Needs: (a) rotate the key at NCBI, (b) move key + email to env vars, (c) scrub from git history (force-push — needs Anderson's explicit go).

---

## Scope A — Minimal "just run it again" (golden reference, ~hours)

**STATUS 2026-07-15: ✅ BOOTS & SERVES.** `phyloapp:scope-a` image builds (linux/amd64), container runs, homepage renders the real "Ortholog Finding Tool / Orthotracker" UI (HTTP 200 on :8080). Two blockers fixed beyond the plan: removed dead `flask_session` import (`main.py`, missing from requirements); dropped yanked `bio==0.3.0` pin (unused wrapper — real `Bio` is biopython 1.78). ⏳ REMAINING: exercise one full pipeline run (NCBI fetch → clustalo → FastTree → render) to confirm the native-binary path end-to-end.

Honor the existing pins; do NOT upgrade. Goal: a booting app to confirm original behavior.

- [ ] Dockerfile `FROM python:3.8-slim`, platform `linux/amd64` (the pinned cp38 wheels resolve on linux x86-64)
- [ ] `pip install -r requirements.txt` inside the image; copy app in
- [ ] `apt-get install clustalo` (or restore a vendored clustalo binary); confirm `src/processor.py` / `src/handler.py` point at a path that exists
- [ ] Set `MPLBACKEND=Agg` and `QT_QPA_PLATFORM=offscreen` in the container env (headless-Qt / matplotlib GUI landmine)
- [ ] Run: `docker run --platform linux/amd64 -p 8080:8080 <img> gunicorn -b :8080 main:app` (bundled ELF binaries now run natively because the container IS linux/amd64; on Mac this is qemu-emulated — slow but functional)
- [ ] Smoke test: fetch a known protein accession, run the pipeline end-to-end, confirm tree/alignment/intron render
- [ ] Ignore the README `python app.py` instruction — there is no `app.py`; entrypoint is `main.py` on `:8080`

**Test command:** `docker build --platform linux/amd64 -t phyloapp . && docker run --platform linux/amd64 -p 8080:8080 phyloapp` → app answers on `http://localhost:8080`, one pipeline run completes without error.

---

## Scope B — Full modernization (~days, builds on A)

- [ ] **Runtime:** Python 3.12 in a `linux/amd64` container; install bio tools from the distro (`apt-get install fasttree clustalo` + NCBI spidey) instead of trusting the brittle glibc-2.6.18 vendored ELF binaries
- [ ] **Framework stack (lockstep):** Flask 3.1, Werkzeug 3.1.3, Jinja2 3.1.4, click 8.1, itsdangerous 2.2, MarkupSafe 3.0; Flask-SQLAlchemy 3.1 + SQLAlchemy 2.0 (low risk — app uses raw `sqlite3`); gunicorn 23 (fixes request-smuggling CVE); Flask-Cors 5; delete the unused Flask-RESTful `api` + `flask_session` import
- [ ] **Scientific stack (all-or-nothing numpy-2 ABI jump):** numpy 2.1 (fallback 1.26.4 if a dep lags), pandas 2.2, matplotlib 3.9, Pillow 11, reportlab 4.2, biopython 1.84, DendroPy 5; unpin typing-extensions
- [ ] **Code fixes the upgrades force:**
  - [ ] Replace removed `ClustalOmegaCommandline` (`processor.py:84`) with `subprocess.run` to clustalo (same pattern already used for FastTree/spidey)
  - [ ] Migrate `Bio.pairwise2` → `Bio.Align.PairwiseAligner` (deprecated)
  - [ ] Raw-string the invalid regex escapes (`handler.py`/`parser.py`/`processor.py` — SyntaxWarnings now, SyntaxError later)
  - [ ] Migrate toytree 2.0.1 → 3.x `buildTree()` (`tree_format` kwarg removed)
  - [ ] Force `matplotlib.use('Agg')`
- [ ] **Drop the Qt liability:** remove `ete3` + `PyQt5*`, render trees with the already-present headless-safe toytree/toyplot (SVG/HTML); delete the dead mpld3 `buildIntronFig()` + mpld3 dep
- [ ] **Config/security hardening:**
  - [ ] Load a stable `SECRET_KEY` from env (stop regenerating per boot, `main.py:16` — breaks sessions across restarts/instances)
  - [ ] Move NCBI key + `Entrez.email` to env (see URGENT above)
  - [ ] Scope CORS to the real frontend origin; `debug=False`; stop echoing exceptions into the 500 response
  - [ ] Per-request unique temp files (`tempfile.mkdtemp`/uuid) instead of shared `execs/tmp/*.tmp` (concurrent requests silently clobber → wrong answers)
  - [ ] Fix the dead `/deleteRow` route
- [ ] **Frontend load-time fixes:**
  - [ ] Generate `static/images/tree_img.html` (or swap iframe for rendered SVG) so the tree tab isn't blank
  - [ ] Replace hardcoded `localhost:8080`/`:5000`/`127.0.0.1` API URLs with same-origin relative paths; fix the `:8080`-vs-`:5000` mismatch
  - [ ] Delete the debug `alert()` in `genomicContext.html`; use `value|tojson` in `MSA.html`
  - [ ] Consolidate to one jQuery 3.7.1; migrate Bootstrap 4.4.1 → 5.3 (or 4.6.2 for XSS fixes); `url_for('static', ...)` throughout
  - [ ] Delete `intronDEPRECATED.html`, `logo.psd`, duplicate loader GIFs
- [ ] **Deploy:** off App Engine flex (legacy, ~$40+/mo idle) → Cloud Run or Fly.io container; move persistence to managed Postgres or a mounted volume so `Sequences.db` survives restarts

---

## Don't touch

- The SQL layer (`src/sqlite.py`, parameterized queries) — it's clean; no injection surface
- The core phylogenetics algorithm logic in `processor.py` — modernize the *plumbing* around it, not the science
- Original behavior in Scope A — honor pins exactly so A is a faithful reference to diff B against

---

## Top risks (verified)

1. **ELF binaries can't run on macOS arm64** — no native path; must containerize; local dev is qemu-emulated (slow)
2. **clustalo missing** — a different apt version can silently drift alignment output from the original
3. **numpy 1→2 is a C-ABI break** — every compiled consumer must be a numpy-2 wheel simultaneously or fall back to 1.26.4 as a set
4. **Biopython removed `ClustalOmegaCommandline` in 1.85** — HARD startup blocker (imported at boot), takes the whole app down, not just the MSA route
5. **Public repo + live NCBI key in history** — rotation alone insufficient; needs history scrub
6. **SQLite on ephemeral disk + shared temp files** — data loss on restart; concurrent-request corruption with no error

---

## Recommendation

Do **Scope A first** as a golden reference (fast, honors pins, gets it booting in a container), then **Scope B** on top — with A as the behavioral baseline to diff B against. Rotate the NCBI key immediately regardless.

**Decision needed from Anderson:** (1) which scope to execute first, and (2) go/no-go on the key rotation + git-history scrub (force-push).
