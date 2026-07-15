# PhyloApp Scope B — modernization task (you are editing the repo in this cwd)

You are modernizing a 2022 Flask phylogenetics app so it builds and runs on **Python 3.12** with **current** dependencies. Scope A (a linux/amd64 container on the OLD pins) already works — do NOT regress the working pipeline. This is on the `scope-b-modernization` branch. Make the edits directly. Be surgical and preserve behavior; the science logic must not change.

## Hard constraints
- The app fetches from NCBI, aligns with clustalo, builds trees with FastTree, and renders intron/genomic/domain displays. Keep that pipeline intact.
- The app uses **raw `sqlite3`** (not the ORM) — SQLAlchemy is only imported for the model class; the SQLAlchemy 2.0 migration risk is therefore LOW. Do not rewrite the data layer.
- Native tools (FastTree, clustalo, spidey) come from the **system/apt** in the new Dockerfile — do NOT rely on the vendored `execs/` ELF binaries anymore.

## 1. requirements.txt — replace with these exact modern pins
```
Flask==3.1.0
Werkzeug==3.1.3
Jinja2==3.1.4
click==8.1.7
itsdangerous==2.2.0
MarkupSafe==3.0.2
Flask-Cors==5.0.0
Flask-SQLAlchemy==3.1.1
SQLAlchemy==2.0.35
gunicorn==23.0.0
numpy==2.1.3
pandas==2.2.3
matplotlib==3.9.2
Pillow==11.0.0
reportlab==4.2.5
biopython==1.84
dendropy==5.0.1
toytree==3.0.5
toyplot==1.0.3
randomcolor==0.4.4.5
requests==2.32.3
```
DROP entirely (do not include): `bio`, `PyQt5`, `PyQt5-Qt5`, `PyQt5-sip`, `ete3`, `mpld3`, `Flask-RESTful`, and all their transitive-only pins (aniso8601, arrow, custom-inherit, cycler, kiwisolver, etc. — let pip resolve transitives). Keep the file to just direct deps.

## 2. Code migrations (the upgrades force these)

**src/processor.py**
- Line 1 `from Bio.Align.Applications import ClustalOmegaCommandline` — REMOVED in biopython ≥1.85. Replace the ClustalOmegaCommandline usage (~line 84-87) with a direct `subprocess.run(["clustalo", "-i", in_file, "-o", out_file, "--auto", "-v", "--force"], check=True)` (clustalo is now on PATH). Mirror the existing FastTree subprocess pattern.
- Line 3 `import matplotlib.pyplot as plt, mpld3` — drop `mpld3`. Add `import matplotlib; matplotlib.use("Agg")` BEFORE `import matplotlib.pyplot as plt`.
- Line 7 `from ete3 import Tree` — ete3 is being removed. It's used only at ~line 134 and ~line 193 as `Tree(nwkTree)` to parse a newick string. Replace both with **dendropy** (`dendropy.Tree.get(data=nwkTree, schema="newick")`) or toytree, whichever makes the surrounding code work with minimal change. Preserve the downstream logic.
- Line 8 toytree: `toytree.tree(nwkTree, tree_format=1)` (~line 555) — in toytree 3.x the `tree_format` kwarg is GONE. Use `toytree.tree(nwkTree)`. Verify `toyplot.html.render(canvas, ...)` still matches toyplot 1.x (it does).
- The dead mpld3 function `buildIntronFig` (~line 563-599, already commented out at its call site in main.py:164) — delete it and its mpld3 references.
- Fix invalid regex escapes (e.g. `strip('\[&R\] ')` ~line 48) — make them raw strings `r'...'` (Python 3.12 SyntaxWarning → future error).

**src/collector.py** — NCBI hardening
- A live NCBI Entrez api_key + email are hardcoded ~9×. Move them to module-level constants read from env: `ENTREZ_EMAIL = os.environ.get("ENTREZ_EMAIL", "<keep existing as fallback>")` and `ENTREZ_API_KEY = os.environ.get("ENTREZ_API_KEY", "<keep existing as fallback>")`. Replace every hardcoded literal with the constant. (Do NOT delete the fallback — the app must still run without env set. History-scrub is out of scope.)
- Add a **retry wrapper** around NCBI calls: NCBI intermittently drops connections (`RuntimeError: ... Read failed: EOF`). Wrap the Entrez esearch/efetch/elink/read calls in a small helper that retries up to 3× with exponential backoff (1s, 2s, 4s) on exceptions. Apply it to the collect* methods.
- Fix any invalid regex escapes here too.

**src/handler.py, src/parser.py** — fix any invalid regex escapes (raw strings). Update the hardcoded `execs/clustalo-1.2.0` path in handler.py (~line 80) to just `clustalo` (system PATH) since we no longer use the vendored binary.

**main.py**
- Line ~16 `app.secret_key = secrets.token_urlsafe(16)` — replace with `app.secret_key = os.environ.get("SECRET_KEY") or secrets.token_urlsafe(16)` (stable across restarts when SECRET_KEY is set).
- Remove the unused `from flask_restful import Api` + `api = Api(app)` (Flask-RESTful dropped).
- Scope CORS: `CORS(app)` → keep but note it; leave functional.
- Set `SQLALCHEMY_TRACK_MODIFICATIONS = False` to kill the deprecation warning.
- Do NOT change routes or the pipeline logic.

## 3. Dockerfile — rewrite for Python 3.12 + apt bio tools
```dockerfile
FROM python:3.12-slim-bookworm
ENV PYTHONUNBUFFERED=1 MPLBACKEND=Agg PORT=8080
RUN apt-get update && apt-get install -y --no-install-recommends \
      clustalo fasttree ncbi-tools-bin \
      libgomp1 \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY . .
EXPOSE 8080
CMD ["sh", "-c", "gunicorn -b :${PORT:-8080} --timeout 300 main:app"]
```
Note: `fasttree` apt binary is named `fasttree` or `FastTree` — the code calls `./execs/FastTree`; either add a symlink `ln -sf $(command -v fasttree || command -v FastTree) /usr/local/bin/FastTree` and change the code's `./execs/FastTree` calls to just `FastTree`, OR keep the vendored FastTree (it's linux-amd64 and this is now an amd64-agnostic base — but on arm64 it won't run, so prefer the apt binary + code change). Spidey: `ncbi-tools-bin` may not provide it; if spidey isn't available via apt, KEEP the vendored `execs/spidey.linux.64` for now and note it as a follow-up (it only runs on amd64). Make the intron-collection path degrade gracefully if spidey is absent rather than 500 the whole request.

## Deliverable
All edits applied on the branch. Write a short `SCOPE-B-CHANGES.md` at repo root listing exactly what you changed per file, and any decisions/risks (especially anything you were unsure about re: ete3 replacement, spidey, toytree). Do NOT git commit — leave changes staged/unstaged for review.
