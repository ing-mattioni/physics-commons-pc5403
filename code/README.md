# Code

Python 3.12. `pip install -r requirements.txt` (NumPy, SciPy, highspy, python-flint, pytest). Run everything from this folder. Outputs go to `../output/`. Float values from the searches are candidates; only certificates checked by `../verify_certificate.py` are results.

| File | Role |
|---|---|
| `copylp.py` | Copy programs, rows (Shannon, copy, sym; optional page symmetry), the LP, HiGHS; command line |
| `copylp_reduced.py` | Same LP with the copy and sym equalities eliminated by exact substitution |
| `copylp_exact.py` | Exact rational certificate and exact primal from the optimal basis |
| `multiblock.py` | Joint LP of several programs sharing the 15 base coordinates; multi-block certificates |
| `sym_to_blocks.py` | One-block certificate with sym rows → four-block certificate without them (standard library only) |
| `search_extend.py` | One extra copy step on a parent program, every program of the family (resumable) |
| `greedy_intersect.py` | Greedy intersection of the programs found by `search_extend.py` |
| `archive_search.py` | Iterated local search over programs with at most 10 variables |
| `cutpool.py`, `greedy_pool.py` | Cut pool on the base, J(Q), greedy over many candidate programs |
| `screen_cuts.py` | Resumable screen: which programs cut off the optimum of a seed program (default: the six-step program) |
| `make_submission.py` | Four-block certificate → `../submission/certificate.json`, the format of the problem's checking program (standard library only) |
| `check_submission.py` | Separate checker of that file, written from the format rules (standard library only) |
| `test_submission.py` | Tests of the two (`python -m pytest test_submission.py`) |
| `run_official_check.py` | Runs the problem's checking program (not included) unchanged on Windows: `python -I run_official_check.py <check.py> ../submission` |
| `catalogue_check.py` | Checks a base point against the DFZ and Csirmaz 2013 lists (sources not included) |
| `tests/test_copylp.py` | Tests (`python -m pytest tests`) |

## Commands

The 185/1212 certificate (about 1 minute), then the version without sym rows:

    python copylp.py --program "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv; x=a:bctvw; y=a:bctvwx" --sym --method ipm --cert ../output/cert_sym.json
    python sym_to_blocks.py ../output/cert_sym.json ../output/cert_shannon-copy.json
    python -I ../verify_certificate.py ../output/cert_shannon-copy.json

Steps 1–5 (11/72) and Chang's program P (19/124): the same with the last step, or the last two steps, removed from `--program`.

The page-symmetry test, float only (no certificate):

    python copylp.py --program "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv; x=a:bctvw; y=a:bctvwx" --sym --pages x,y

The fifth-step search (5,100 LPs, resumable; `--workers` processes), its summary, and the exact certificates of the programs below 19/124:

    python search_extend.py --name F1 --parent "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv" --xsize 1 --min-left-out 1 --workers 8
    python search_extend.py --name F1 --summarize --certify-below
    python greedy_intersect.py --name F1

Pair steps on R, archive search, greedy with the cut pool, sixth steps:

    python search_extend.py --name F2 --parent "rs=bd:ac; tu=cd:abs; v=b:acrst" --xsize 2 --min-left-out 0
    python archive_search.py --minutes 150 --workers 8
    python greedy_pool.py --name G3 --workers 8 --max-archive 4000
    python search_extend.py --name T5 --family "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv; x=a:bctvw|1|2|6|winners" --family "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv|2|0|2|natural"
    python search_extend.py --name T5 --summarize --threshold 11/72 --certify-best

Screen for programs that cut off the 185/1212 optimum (uses the outputs of F1, F2 and the archive search; `--status` prints its state):

    python screen_cuts.py --name G4 --workers 2

Catalogue check (needs the TeX sources of arXiv:1104.3602 and arXiv:1310.4638v2, unpacked into `p_1104.3602/x/` and `p_1310.4638v2/x/`):

    python catalogue_check.py --lit-dir <folder> --cert ../certificates/cert_11-72_sym.json
