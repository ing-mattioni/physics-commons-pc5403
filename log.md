# Work log: PC-5403, Ingleton score

Machine: laptop, Intel i7-1355U (10 cores), Windows 11. Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, highspy 1.16.1 (HiGHS), python-flint 0.9.0, pytest 9.2.0.
Paths are relative to this repository. The order is chronological; times are wall clock on this machine.

## 2026-12-10

### Choice of the problem and prior work

- Problem statement read on the PC-5403 page. Record: `M ≤ 19/124` (Chang, arXiv:2610.05168) from the copy program `rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv`.
- Chang's paper has no ancillary files on arXiv, so his certificates were not available. The literature (DFZ, Gürpınar–Romashchenko, Matúš–Csirmaz, Boston–Nan, Riis) was read for the definitions and the known bounds.
- Goal: an upper bound below 19/124 with a Shannon and copy-lemma certificate.

### Method

- **Linear programme.** One entropy coordinate per non-empty set of the `n` variables. Rows:
  - the elemental Shannon inequalities;
  - for each copy step, the equalities `h(S'∪T) = h(S∪T)` and `I(S'; U | Y) = 0`;
  - normalisation `h(ABCD) = 1`.

  Objective: maximise `-Ing`. Symmetry `A↔B`, `C↔D` is used either as equalities on the base (one block) or as four mirrored blocks.
- **Solving.** `code/copylp.py` builds the LP in full form; `code/copylp_reduced.py` eliminates the equalities by exact substitution. HiGHS interior point with crossover gives an optimal basis.
- **Exact certificate.** `code/copylp_exact.py` solves the square basis system exactly (numeric lifting with exact residuals; python-flint as fallback). It checks the dual identity and signs exactly, and keeps the primal point if it is feasible with the same value.
- **Checker.** `verify_certificate.py` is written independently, with the standard library only. It was reviewed line by line, once by a separate agent and once by the directing session.

### Validation

- **No copy step:** exactly 1/4.
- **Zhang–Yeung** (float test): implied after copying A over {C, D}, C over {A, D} or D over {A, C}, and by no other one-variable-over-two step.
- **Published values** reproduced in both formulations: 1/6, 3/19 (1/5 without symmetry), 5/32, 11/70, 19/124 (3/17 without symmetry).
- **Chang's program:** 19/124 with an exact certificate and an exact primal. The optimal base point equals the one he reports.
- **Tests:** 80 pass at this stage (`python -m pytest tests` in `code/`).

### Fifth steps

    python search_extend.py --name F1 --parent "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv" --xsize 1 --min-left-out 1 --workers 8

- All 5,100 programs (any variable copied over any non-empty Z leaving at least one variable out) were solved, in about 2 h 40 min with 8 processes.
- 32 are below 19/124: 11/72 (`x=a:bctvw`), 15/98 (3), 49/320 (18), 17/111 (10). Every one has an exact certificate that passes the checker.
- In all 32, Z contains `b` and `w`. 28 copy `v`, 3 copy `a`, 1 copies `s`.

### Searches for more before the sixth step (no result below 11/72)

| Search | Size | Outcome |
|---|---:|---|
| Intersection of the 32 programs: does the 11/72 optimum h* extend to the other 31? | 31 LPs | yes for all: joint value 11/72 |
| Chang's first three steps plus one pair step | 4,572 | best 19/124 |
| Catalogue inequalities at h* (DFZ 214, Csirmaz 2013 435; 24 relabellings; exact) | 649 | none violated |
| Local search, at most 10 variables, 1- and 2-variable steps | 34,150 | best 19/124; 198 below 5/32, all with Chang's first two steps |
| Cut pool: LP of a candidate plus cuts that reproduce 11/72 | 4,170 | none below 11/72 |
| Matúš–Csirmaz equalities on the base | 5 programs | no value changed |

Float results, except the catalogue check. The machine slept from about 18:00 to 19:30; that stretch of the timings is void.

### Certificates

- `code/sym_to_blocks.py` turns a certificate with symmetry rows into one with four mirrored blocks and none. The four relabelled identities, averaged, cancel the symmetry rows.
- Results:
  - `cert_11-72_shannon-copy.json`: 5,009 Shannon and 672 copy rows; largest denominator 4,109,160,672; PASS with primal.
  - `cert_19-124_shannon-copy.json`: 2,361 Shannon and 476 copy rows; PASS with primal.

<!-- sixth-steps-log:start -->
### Sixth steps

    python search_extend.py --name T5 --family "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv; x=a:bctvw|1|2|6|winners" --family "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv|2|0|2|natural" --workers 8

- 10,872 programs at n = 12: 9,207 sixth steps on the five-step program (winner-like steps first: copied variable among v, a, s, x, w and Z containing b and w), then 1,665 pair steps on Chang's program.
- State: 2,109 of 10,872 solved; the run continues; 2,109 of the first family. Below 11/72: 2 programs (all at 185/1212).
- `y=a:bctvwx` (185/1212) was certified exactly: `cert_185-1212_shannon-copy.json` (9,721 Shannon and 920 copy rows; largest denominator 195,397,077,654,432) and `cert_185-1212_sym.json`; both PASS with primal.
<!-- sixth-steps-log:end -->

### More copies of A and page symmetry (float)

- **More copies.** A third copy of A over the same set, `z=a:bctvwxy` (13 variables), gives 185/1212. So does a fourth, `q=a:bctvwxyz` (14 variables, 365,003 rows × 15,620 columns, 27 min). Also 185/1212: `z=s:bctvwxy` and `z=v:abw`, and the other 185/1212 sixth step `y=s:bctvwx` followed by `z=a:bctvwxy` or `z=s:bctvwxy`.
- **Page symmetry.**
  - Steps `x=a:Z`, `y=a:Z∪{x}` give the law `p(old) q(x|Z) q(y|Z)` with `q = p(a|Z)`, which is symmetric in `x, y`.
  - The switch `pages` adds `h(πS) = h(S)` for every set `S` and every swap `π` of consecutive copies.
  - Result: 185/1212 with copies `x, y` (12 variables) and with `x, y, z` (13 variables).
  - At the exact 185/1212 optimum, 365 of these equalities fail (largest gap 0.017). Another optimal point satisfies them, so the value does not move.
- **A wrong first test.** The first small test used `rs=bd:ac; t=c:abs; u=c:absr`, where `u` is copied over `r`, not over the previous copy `t`.
  - That is not a page chain, and the equalities gave the value 0.
  - The switch now checks the structure: the copies must be the last steps, each copying the same variable over `Z`, `Z ∪ {p1}`, …. It refuses anything else.
  - It has no certificate support.
- **Tests:** 83 pass.

### Screen for programs that cut off the 185/1212 optimum (float)

    python screen_cuts.py --name G4 --workers 2

- Cut pool seeded with the six-step program: 7 cuts on the base reproduce 185/1212. On the pool's optimal face every base parameter is fixed to within 8.1e-08.
- Candidates: 9,239 programs (the 5,100 fifth-step programs and the candidates of the earlier screen). J(Q) is the LP value of Q with the pool's cuts; J(Q) < 185/1212 would mean that Q cuts off the optimum.
- State in `data/searches.md`.

### Independent review

- A separate agent, given only `proof.md`, `certificates/FORMAT.md` and the two 11/72 certificates, wrote its own checker (`review/independent_check.py`). Both certificates pass; the feasible point satisfies all 113,580 rows of the four blocks; averaging the one-block identity over the group reproduces the main certificate row by row; altered certificates are rejected.
- Its numerical test (`review/numerical_check.py`) builds the extensions explicitly for 38 laws of four binary variables: largest equality residual 3.6e-15, largest inequality violation 5.3e-15.
- Its remarks on `proof.md` (numbering of the mirrored programs, which point proves the optimum, zero probabilities in the lemma, notation) were taken into the text.
- Second round, on the 185/1212 certificates and the rewritten note: both pass its updated checker; the feasible point satisfies all 271,664 rows; the 11/72 files still pass; a certificate with the bound changed to 11/72 or 19/125 is rejected. Numerical test with 12 variables: residuals at most 3.6e-15 (equalities) and 5.3e-15 (inequalities); `A`, `x`, `y` conditionally independent given `B, C, t, v, w` to 4.4e-15. Its further remarks on the two texts were applied.

### Other work in the same session

A survey of open problems preceded the choice of PC-5403. One- and two-step programs (n ≤ 9) were enumerated first: best 1/6.

## 2026-12-11

- The machine restarted during the night. The sixth-step search and the screen stopped at 02:35 and were resumed at 09:45 from their saved state.
- The scripts now find `verify_certificate.py` one level above `code/` as well (it was looked for only beside the scripts).
- The automatic check of the submission failed (09:32 UTC): the problem's checking program reads `submission/certificate.json` in its own format, and the package had only `certificates/` in ours.
- The contributor obtained access to the problem package. The format rules were read there; the checking program was read, not copied.
- `code/make_submission.py` converts the four-block 185/1212 certificate: multipliers times their common denominator (s = 195397077654432, c = 29825461523160, c/s = 185/1212); `mono` → `entropy`, `cmi` → `mutual`, `copy_id` → `exchange`. A `copy_ci` row is minus a conditional mutual information, so with a negative multiplier it becomes a `mutual` term and with a positive one an `independence` term plus two `mutual` terms (chain rule). Result: 16 `entropy`, 10,125 `mutual`, 24 `independence`, 484 `exchange` terms; 371,308 bytes; integers of at most 15 digits.
- `code/check_submission.py` (separate code) accepts it with bound 185/1212; 57 tests pass, among them the conversions of the 19/124 and 11/72 certificates and rejected malformed files. A third re-expansion written in the main session gives the same s and c.
- The problem's checking program, run locally on `submission/`, accepts it: valid, milestone L3, exact objective 185/1212, improves the record (`check_output.txt`). The copy used has the git blob id of the file in the problem package. It was run on Windows through `code/run_official_check.py`, which only defines two POSIX-only file-open flags that Windows lacks.
- Controls with the same program: the package as first published gives the message of the automatic check; the converted 19/124 certificate gives L2 (equals the record); the converted 11/72 certificate gives L3; the 185/1212 file with one weight changed is rejected.
