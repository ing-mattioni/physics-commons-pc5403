# PC-5403: M ≤ 185/1212 from a six-step copy program

Physics Commons problem PC-5403, "Exact supremum of the normalized violation of Ingleton's inequality for four discrete random variables". Here `Ing = I(A;B|C) + I(A;B|D) + I(C;D) - I(A;B)` and `M = sup -Ing/H(ABCD)`.

## Result

**Improvement of the published upper bound (proved, exact certificate).**

    M ≤ 185/1212 = 0.152640…

The previous published bound is 19/124 = 0.153225… (Chang, arXiv:2610.05168).

**The program.** It is Chang's four steps plus two more. Each step copies some variables over a set Z: the copies have the same joint distribution with Z as the originals, and are independent of everything else given Z.

1. `r, s`: copies of B, D over {A, C}.
2. `t, u`: copies of C, D over {A, B, s}.
3. `v`: copy of B over {A, C, r, s, t}.
4. `w`: copy of B over {C, r, s, t, v}.
5. `x`: copy of A over {B, C, t, v, w} (new step).
6. `y`: copy of A over {B, C, t, v, w, x} (new step).

So `A`, `x` and `y` are conditionally independent given `B, C, t, v, w`. In Chang's notation: `rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv; x=a:bctvw; y=a:bctvwx`.

**The certificate.** `certificates/cert_185-1212_shannon-copy.json` uses only:

- elemental Shannon inequalities (9,721 rows);
- copy-lemma equalities (920 rows);
- exact rational multipliers.

There are four blocks: the program and its images under A↔B, C↔D and both, sharing the coordinates of A, B, C, D. The certificate also contains a feasible point of value 185/1212. So **185/1212 is also the exact optimum of this linear programme**.

**The optimal base point.** `h(A) = h(B) = 113/202`, `h(AB) = 1027/1212`, `h(C) = h(D) = 1/2`, `h(AC) = h(AD) = h(BC) = h(BD) = 315/404`, and `h(CD)`, every triple and `h(ABCD)` equal 1.

**Five steps.** Steps 1–5 alone give `M ≤ 11/72 = 0.152777…`, which is the exact optimum of their linear programme (`certificates/cert_11-72_*.json`).

**Not claimed:**

- the value of M;
- any lower bound;
- that 185/1212 is optimal for anything other than the linear programme of this program.

## Check

Standard library only:

    python -I verify_certificate.py certificates/cert_185-1212_shannon-copy.json

Output (23 s on the machine below):

    PASS  bound = 185/1212 (0.152640264026)  file: certificates/cert_185-1212_shannon-copy.json
          claim: max -Ing(h) / h(ABCD)  [Ingleton score] <= bound
          4 block(s), largest n = 12, program(s) as checked: B,D|A,C; C,D|A,B,5; B|A,C,4,5,6; B|C,4,5,6,8; A|B,C,6,8,9; A|B,C,6,8,9,10 || A,D|B,C; C,D|A,B,5; A|B,C,4,5,6; A|C,4,5,6,8; B|A,C,6,8,9; B|A,C,6,8,9,10 || B,C|A,D; C,D|A,B,5; B|A,D,4,5,7; B|D,4,5,7,8; A|B,D,7,8,9; A|B,D,7,8,9,10 || A,C|B,D; C,D|A,B,5; A|B,D,4,5,7; A|D,4,5,7,8; B|A,D,7,8,9; B|A,D,7,8,9,10, exchange = False, mc = False
          primal checked: the bound is the exact LP optimum

The certificate format is specified in `certificates/FORMAT.md`; `proof.md` gives the argument.

**Official checker format.** `submission/certificate.json` is the same certificate in the format read by the problem's checking program: four blocks, 10,649 integer-weighted terms, 371,308 bytes. `code/make_submission.py` produces it from the file above and `code/check_submission.py`, written separately from the format rules, re-expands it:

    python code/make_submission.py certificates/cert_185-1212_shannon-copy.json submission/certificate.json
    python code/check_submission.py submission

    VALID  bound = 185/1212 (0.152640264026)  strictly below record 19/124: YES  [4 blocks, 10649 terms, 371308 bytes]

The checking program itself is in the problem package and is not copied here. Run locally on `submission/`, it prints the verdict in `check_output.txt`: valid, milestone L3, exact objective 185/1212.

**Second check.** `review/independent_check.py` was written by a separate AI agent from `proof.md` and `certificates/FORMAT.md` alone, without reading `verify_certificate.py`. It derives the four programs and every admissible row itself, checks the identity and the feasible point exactly (all 271,664 rows of the four blocks), and rejects altered certificates. `review/numerical_check.py` builds the 12-variable distributions explicitly from 38 laws of four binary variables and evaluates every row of the certificate on them: the equalities vanish and the inequalities hold, to 1e-14. The same agent checked the 11/72 certificates before. Outputs are in `review/`.

## Searches

- **Fifth steps.** Every single-variable fifth step on Chang's program was solved: 5,100 linear programmes. 32 of them go below 19/124, to 11/72, 15/98, 49/320 and 17/111. All 32 values have exact certificates (`data/fifth_steps.csv`).
<!-- sixth-steps:start -->
- **Sixth steps** (12 variables): one variable copied over Z on the five-step program, Z leaving 2 to 6 variables out, followed by pair steps on Chang's program. 2,109 of 10,872 programs solved so far; the run continues. Below 11/72: 2 programs (all at 185/1212); best 185/1212 (`y=a:bctvwx`, `y=s:bctvwx`). Only 185/1212 is certified (`data/sixth_steps.csv`).
<!-- sixth-steps:end -->
- **More copies of A.** A third and a fourth copy of A over the same variables (13 and 14 variables), and four other seventh steps, all give 185/1212.
- **Page symmetry.** For these programs, the law of `(x, y)` is symmetric under swapping the two copies. Adding the equalities `h(πS) = h(S)` for these swaps changes nothing: 185/1212 at 12 and 13 variables.
- **Programs that cut off the 185/1212 optimum.** A cut-based screen of 9,239 programs (all fifth-step programs and the candidates of the earlier screen) is running; none found so far (`data/searches.md`).
- **Before the sixth step, nothing below 11/72 was found by:**
  - intersecting the 32 fifth-step programs;
  - 4,572 pair steps on Chang's first three steps;
  - a local search over 34,150 programs with at most 10 variables;
  - a cut-based screen of 4,170 programs;
  - the 649 inequalities of the DFZ and Csirmaz 2013 lists.

These are floating-point findings, except the catalogue check, which is exact (`data/searches.md`).

## Files

| Path | Content |
|---|---|
| `proof.md` | Statement and argument |
| `verify_certificate.py` | Checker, standard library only |
| `review/` | Second checker and numerical test by a separate agent, with their outputs |
| `certificates/cert_185-1212_shannon-copy.json` | Main certificate: four blocks, Shannon and copy rows only |
| `certificates/cert_185-1212_sym.json` | Same bound, one block with symmetry rows |
| `certificates/cert_11-72_*.json` | Steps 1–5 (11/72), both forms |
| `certificates/cert_19-124_*.json` | Chang's program, both forms (his certificates are not public) |
| `certificates/FORMAT.md` | Specification of the certificate files |
| `submission/certificate.json` | Main certificate in the format of the problem's checking program |
| `check_output.txt` | Output of the problem's checking program on `submission/` (local run) |
| `code/` | LP construction, exact certificates, searches, tests (`code/README.md`) |
| `data/` | All fifth- and sixth-step values; table of the searches |
| `log.md` | Work log |

## Sources

- Problem statement: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5403
- Chang, arXiv:2610.05168: the 19/124 program and the notation for copy steps.
- Dougherty, Freiling, Zeger, arXiv:1104.3602: the problem, and the list of 214 inequalities used in the catalogue check.
- Csirmaz, arXiv:1310.4638v2: the list of 435 inequalities used in the catalogue check.
- Gürpınar, Romashchenko, arXiv:1901.07476: the symmetrisation lemma behind the certificates with symmetry rows.
- Matúš, Csirmaz, arXiv:1310.5957: the reductions behind the optional `mc` switch, which no certificate here uses.
- Boston, Nan, Kybernetika 56(5) 916–933, and Riis, Zenodo 10.5281/zenodo.23662511: lower bounds, read for context only.

## Tools

Claude Code with Claude Fable 5.2 (Anthropic) chose the problem, directed the work and checked the results; Claude Opus 5.5 sub-agents wrote and ran the code and the literature digest. Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, highspy 1.16.1 (HiGHS), python-flint 0.9.0, pytest 9.2.0. Windows 11, Intel i7-1355U.

## Contributor

Claudio Mattioni (independent researcher, GitHub: ing-mattioni), solver. The work was carried out by the AI agents named above under his direction; he is responsible for this submission.

## License

Text, data and logs: CC BY 4.0. Code (`verify_certificate.py`, `code/`, `review/*.py`): MIT (see `LICENSE-CODE`).
