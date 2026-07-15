# Scope B modernization changes

## Files changed

- `requirements.txt`: replaced the legacy dependency set with the 21 exact direct Python 3.12-compatible pins from the Scope B specification. Removed obsolete and transitive-only packages, including `bio`, Qt, ete3, mpld3, and Flask-RESTful.
- `Dockerfile`: moved the runtime to `python:3.12-slim-bookworm`, installed clustalo, FastTree, NCBI tools, and libgomp from apt, exposed port 8080, and retained the Gunicorn startup command. Added a `/usr/local/bin/FastTree` symlink so either apt binary casing works.
- `main.py`: removed Flask-RESTful initialization, allowed `SECRET_KEY` to provide a stable secret, disabled SQLAlchemy track modifications, retained the existing global CORS behavior, and removed the obsolete commented mpld3 call.
- `src/processor.py`: replaced Biopython's removed Clustal Omega wrapper with checked `clustalo` subprocess execution; switched FastTree calls to the checked system `FastTree`; configured Matplotlib's Agg backend before importing pyplot; replaced ete3 Newick parsing and leaf access with DendroPy; removed the dead mpld3 intron figure function; updated the toytree 3.x call; and made invalid regex escapes raw strings.
- `src/collector.py`: moved the NCBI email and API key to environment-backed module constants while retaining the prior values as fallbacks; wrapped all Entrez/SeqIO NCBI operations in three-retry exponential backoff; and made missing, non-executable, or unrunnable Spidey degrade to the existing `('NONE', 'NONE')` intron sentinel.
- `src/handler.py`: changed the Clustal Omega executable path to the system `clustalo` and converted invalid regex escapes to raw strings.
- `src/parser.py`: converted the accession regex to a raw string.

## Decisions and remaining risks

- DendroPy replaces ete3 only for Newick parsing and ordered leaf-label extraction. The domain, intron, and genomic-context mapping logic remains unchanged.
- The vendored `execs/spidey.linux.64` remains the Spidey implementation because availability from `ncbi-tools-bin` is uncertain. It is still amd64-only; other architectures now skip intron calculation without failing the whole request.
- `toytree.tree(nwkTree)` uses the toytree 3.x API. The existing `draw()` tuple handling and `toyplot.html.render()` call were retained for toyplot 1.x.
- The FastTree symlink handles Debian packages that install either `fasttree` or `FastTree`; application code no longer invokes the vendored FastTree binary.
