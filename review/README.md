# Second check

Written by a separate AI agent (Claude Opus 5.5) that was given only `proof.md`, `certificates/FORMAT.md` and the certificates, and was told not to read `verify_certificate.py` or `code/`. It reviewed the 11/72 result first and then the 185/1212 result; its remarks on the two texts were taken into them.

    python -I review/independent_check.py certificates/cert_185-1212_shannon-copy.json certificates/cert_185-1212_sym.json
    python -I review/independent_check.py certificates/cert_11-72_shannon-copy.json certificates/cert_11-72_sym.json
    python -I review/numerical_check.py certificates/cert_185-1212_shannon-copy.json

- `independent_check.py` (standard library only). It derives the four programs and all admissible rows from the note, then checks exactly: row membership, signs, the identity, and the feasible point against every row of every block (271,664 rows for 185/1212). It reproduces the four-block identity from the one-block file and runs negative controls, which must be rejected. Outputs: `independent_check_output.txt` (185/1212), `independent_check_output_11-72.txt`.
- `numerical_check.py` (NumPy). For 38 laws of four binary variables it builds each 12-variable law by the construction of the copy lemma and evaluates every row of the main certificate: equalities vanish to 3.6e-15, inequalities hold to 5.3e-15. It also checks that `A`, `x`, `y` are conditionally independent given `B, C, t, v, w`. Output: `numerical_check_output.txt`.

Not covered: the 19/124 certificates, the searches, alphabets larger than binary in the numerical test.
