"""pytest suite for make_submission.py (converter) and check_submission.py (independent checker).

Run from this folder:  python -m pytest test_submission.py
Our certificates are looked up in ../certificates (published package) or in
../03_output/*/repo/certificates (work tree); the tests that need them are skipped if neither exists.
"""
import copy
import importlib.util
import json
import subprocess
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import check_submission as CS  # noqa: E402
import make_submission as MS  # noqa: E402

CHECKER = HERE / "check_submission.py"
CONVERTER = HERE / "make_submission.py"
CERT_185 = "cert_185-1212_shannon-copy.json"


def _cert_dir():
    """../certificates in the package; ../03_output/<dated folder>/repo/certificates in the work tree."""
    candidates = [HERE.parent / "certificates"]
    candidates += sorted((HERE.parent / "03_output").glob("*/repo/certificates"), reverse=True)
    return next((d for d in candidates if (d / CERT_185).is_file()), None)


CERT_DIR = _cert_dir()
needs_certs = pytest.mark.skipif(CERT_DIR is None, reason="folder with our certificates not found")
# our own checker of our format: beside the code (work tree) or one folder up (package)
VERIFIER = next((d / "verify_certificate.py" for d in (HERE, HERE.parent) if (d / "verify_certificate.py").is_file()),
                None)


def dumps(obj):
    return json.dumps(obj, separators=(",", ":")).encode("utf-8")


def check(obj_or_bytes):
    data = obj_or_bytes if isinstance(obj_or_bytes, bytes) else dumps(obj_or_bytes)
    return CS.check_bytes(data)


def rejected(obj_or_bytes, reason):
    with pytest.raises(CS.Invalid) as e:
        check(obj_or_bytes)
    assert reason in str(e.value), str(e.value)


# ------------------------------------------------------------------ hand-checked official certificates
# Masks: A=1, B=2, C=4, D=8, AB=3, ..., ABCD=15. Ing = h3+h5+h6+h9+h10 - h1-h2-h12-h7-h11.
#
# EX_A, no copy step: h(ABCD) + Ing(h) = H(CD|AB) + H(B|A) + H(A|B) + I(A;B|C) + I(A;B|D) + I(C;D).
#   H(CD|AB) = h15 - h3;  H(B|A) = h3 - h1;  H(A|B) = h3 - h2
#   I(A;B|C) = h5 + h6 - h7 - h4;  I(A;B|D) = h9 + h10 - h11 - h8;  I(C;D) = h4 + h8 - h12 (- h0, ignored)
#   sum: h15 +1 | h3 -1+1+1 = +1 | h1 -1 | h2 -1 | h5 +1 | h6 +1 | h7 -1 | h9 +1 | h10 +1 | h11 -1 | h12 -1
#        h4 -1+1 = 0 | h8 -1+1 = 0.   So s = 1 (h3), base = 1 * Ing, c = 1 (h15): bound 1/1.
EX_A = {"blocks": [{"copies": [], "terms": [
    ["entropy", 1, 12, 3], ["entropy", 1, 2, 1], ["entropy", 1, 1, 2],
    ["mutual", 1, 1, 2, 4], ["mutual", 1, 1, 2, 8], ["mutual", 1, 4, 8, 0]]}]}

# EX_B, one copy step: copy B over A; the new variable 4 = B' has mask 16.
#   step 0: source [1] (position 0 = B), given 1 (A); F = 16, G = 1, O = 15 (variables before the step).
#   ["exchange", 1, 0, 1, 0, 1]  = h(X_S | W) - h(F_S | W) = h(AB) - h(AB')      = h3 - h17
#   ["entropy", 1, 16, 1]        = H(B'|A)                 = h17 - h1
#     (these two replace H(B|A) = h3 - h1 of EX_A; h17 cancels)
#   ["independence", -1, 0]      = -(h(F|G) + h(O) - h(F|O) - h(G)) = -h17 - h15 + h31 + h1
#   ["mutual", 1, 16, 14, 1]     = I(B'; BCD | A)          = h17 + h15 - h31 - h1
#     (the last two cancel exactly: the independence term is I(B'; BCD | A) = 0)
#   aux: h17 -1+1-1+1 = 0, h31 +1-1 = 0; base as in EX_A: bound 1/1.
EX_B = {"blocks": [{"copies": [{"source": [1], "given": 1}], "terms": [
    ["entropy", 1, 12, 3], ["exchange", 1, 0, 1, 0, 1], ["entropy", 1, 16, 1], ["entropy", 1, 1, 2],
    ["mutual", 1, 1, 2, 4], ["mutual", 1, 1, 2, 8], ["mutual", 1, 4, 8, 0],
    ["independence", -1, 0], ["mutual", 1, 16, 14, 1]]}]}


def test_hand_example_no_copies():
    r = check(EX_A)
    assert (r.bound, r.s, r.c, r.blocks, r.terms) == (1, 1, 1, 1, 6)


def test_hand_example_one_copy():
    r = check(EX_B)
    assert (r.bound, r.s, r.c, r.blocks, r.terms) == (1, 1, 1, 1, 9)


def test_scaled_example():
    """All weights times 3: s = 3, c = 3, bound still 1."""
    ex = copy.deepcopy(EX_A)
    for t in ex["blocks"][0]["terms"]:
        t[1] *= 3
    r = check(ex)
    assert (r.bound, r.s, r.c) == (1, 3, 3)


# ------------------------------------------------------------------ negative controls (small certificates)
def _mut(base, f):
    ex = copy.deepcopy(base)
    f(ex)
    return ex


def _terms(ex):
    return ex["blocks"][0]["terms"]


def _pairs(ex, w, count):
    """Append count pairs of exchange terms +w, -w on step 0 (they cancel)."""
    _terms(ex).extend([["exchange", w, 0, 1, 0, 0], ["exchange", -w, 0, 1, 0, 0]] * count)


def _with_copy(ex):
    ex["blocks"][0]["copies"].append({"source": [0], "given": 0})


def _doubled_but_icd(ex):
    """Every weight doubled except I(C;D): no auxiliary leftover, s = 2, but h(C) gets -1 instead of 0."""
    for i, t in enumerate(_terms(ex)):
        if i != 6:
            t[1] *= 2


BAD = {
    "changed weight": (lambda ex: _terms(ex)[6].__setitem__(1, 2), "coefficient of set"),
    "negative Shannon weight": (lambda ex: _terms(ex).extend([["mutual", -1, 1, 2, 4], ["mutual", 1, 1, 2, 4]]),
                                "negative weight"),
    "auxiliary coefficient left over": (lambda ex: _terms(ex).extend([["entropy", 1, 16, 1], ["entropy", 1, 1, 0]]),
                                        "auxiliary"),
    "wrong Ingleton multiple": (_doubled_but_icd, "coefficient of set 4 is -1, expected 0"),
    "h(AB) coefficient not positive": (lambda ex: ex["blocks"][0].__setitem__("terms", []), "not positive"),
    "source inside given": (lambda ex: ex["blocks"][0]["copies"][0].__setitem__("given", 3), "is in given"),
    "future variable in a source": (lambda ex: ex["blocks"][0]["copies"][0].__setitem__("source", [4]),
                                    "existing variables"),
    "repeated source variable": (lambda ex: ex["blocks"][0]["copies"][0].__setitem__("source", [2, 2]), "repeated"),
    "given not a mask of existing variables": (lambda ex: ex["blocks"][0]["copies"][0].__setitem__("given", 16),
                                               "given must be"),
    "exchange W outside given": (lambda ex: _terms(ex)[1].__setitem__(5, 5), "contained in the step's given"),
    "exchange position out of range": (lambda ex: _terms(ex)[1].__setitem__(3, 2), "position mask"),
    "independence on a missing step": (lambda ex: _terms(ex).append(["independence", 1, 1]), "does not exist"),
    "mask beyond the block's variables": (lambda ex: _terms(ex).append(["entropy", 1, 32, 0]), "outside"),
    "entropy X and Z overlap": (lambda ex: _terms(ex).append(["entropy", 1, 3, 1]), "disjoint"),
    "mutual X empty": (lambda ex: _terms(ex).append(["mutual", 1, 0, 2, 1]), "non-empty"),
    "mutual not disjoint": (lambda ex: _terms(ex).append(["mutual", 1, 1, 3, 4]), "pairwise disjoint"),
    "unknown term type": (lambda ex: _terms(ex).append(["entropy2", 1, 1, 0]), "unknown term"),
    "wrong term length": (lambda ex: _terms(ex).append(["entropy", 1, 1]), "needs 4 entries"),
    "string weight": (lambda ex: _terms(ex)[0].__setitem__(1, "1"), "JSON integers"),
    "boolean weight": (lambda ex: _terms(ex)[0].__setitem__(1, True), "JSON integers"),
    "boolean mask": (lambda ex: _terms(ex)[0].__setitem__(2, True), "JSON integers"),
    "extra top-level field": (lambda ex: ex.__setitem__("meta", 1), "single key blocks"),
    "extra block field": (lambda ex: ex["blocks"][0].__setitem__("note", ""), "exactly the keys copies, terms"),
    "extra copy field": (lambda ex: ex["blocks"][0]["copies"][0].__setitem__("x", 0), "exactly the keys source, given"),
    "no blocks": (lambda ex: ex.__setitem__("blocks", []), "1 to 64"),
    "more than 50,000 terms": (lambda ex: _pairs(ex, 1, 24996), "more than 50000"),  # 9 + 49,992 = 50,001
    "integer above 128 digits": (lambda ex: _pairs(ex, 10 ** 128, 1), "more than 128 digits"),
}


@pytest.mark.parametrize("name", sorted(BAD))
def test_rejected(name):
    f, reason = BAD[name]
    rejected(_mut(EX_B, f), reason)


def test_limits_accepted_at_the_edge():
    # exactly 50,000 terms: EX_A (6) + one unused copy + 24,997 cancelling pairs
    ex = _mut(EX_A, _with_copy)
    _pairs(ex, 1, 24997)
    r = check(ex)
    assert (r.terms, r.bound) == (50000, 1)
    # 128-digit weights are allowed
    assert check(_mut(EX_B, lambda e: _pairs(e, 10 ** 128 - 1, 1))).bound == 1
    # 64 blocks (s = c = 64) and 32 variables (28 single copies) are allowed
    assert check({"blocks": [copy.deepcopy(EX_A["blocks"][0]) for _ in range(64)]}).bound == 1
    ex = copy.deepcopy(EX_A)
    ex["blocks"][0]["copies"] = [{"source": [0], "given": 0}] * 28
    assert check(ex).bound == 1


def test_limits_exceeded():
    rejected({"blocks": [copy.deepcopy(EX_A["blocks"][0]) for _ in range(65)]}, "1 to 64")
    ex = copy.deepcopy(EX_A)
    ex["blocks"][0]["copies"] = [{"source": [0], "given": 0}] * 29
    rejected(ex, "more than 32 variables")
    rejected(dumps(EX_A) + b" " * (4 * 1024 * 1024), "4 MiB")


@pytest.mark.parametrize("old, new, reason", [
    (b'["entropy",1,12,3]', b'["entropy",1.0,12,3]', "non-integer"),
    (b'["entropy",1,12,3]', b'["entropy",1e0,12,3]', "non-integer"),
    (b'["entropy",1,12,3]', b'["entropy",true,12,3]', "JSON integers"),
    (b'["entropy",1,12,3]', b'["entropy",NaN,12,3]', "NaN is not allowed"),
    (b'["entropy",1,12,3]', b'["entropy",Infinity,12,3]', "Infinity is not allowed"),
    (b'"given":1}', b'"given":1,"given":1}', "duplicate JSON key"),
])
def test_rejected_text(old, new, reason):
    text = dumps(EX_B)
    assert text.count(old) == 1
    rejected(text.replace(old, new), reason)


def test_rejected_duplicate_top_key_and_bad_encoding():
    blocks = json.dumps(EX_A["blocks"], separators=(",", ":")).encode()
    rejected(b'{"blocks":' + blocks + b',"blocks":' + blocks + b"}", "duplicate JSON key")
    rejected(b"\xef\xbb\xbf" + dumps(EX_A), "not valid JSON")
    rejected(b"\xff" + dumps(EX_A), "not UTF-8")
    rejected(b"[]", "single key blocks")


# ------------------------------------------------------------------ converter on a hand-made certificate of ours
# Our format v2, one block, step X = [1] (B), Y = [0] (A): variable 4 = E is the copy of B, n = 5.
# Identity  sum m * row = 1 * h(ABCD) + Ing,  using
#   H(CD|AB) = H(C|AB) + H(D|ABC) = [mono 2 + I(C;D|AB) + I(C;E|ABD)] + [mono 3 + I(D;E|ABC)]
#   H(A|B)   = mono 0 + I(A;C|B) + I(A;D|BC) + I(A;E|BCD)
#   H(B|A)   = h(AB) - h(AE) + H(E|A) = -copy_id(S=[1], T=[0]) + mono 4 + I(E;B|A) + I(E;C|AB) + I(E;D|ABC)
#   I(A;B|C), I(A;B|D), and I(C;D) split as 1/3 + 2/3 (so L = 3);
#   copy_ci(Sp=[4], U=[2]) = -I(E;C|A), cancelled by cmi I(E;C|A)  (converter: independence + chain rule);
#   copy_ci(Sp=[4], U=[3]) with m = -1 and m = +1 (cancel; converter: plain mutual, and independence + chain).
def _row(t, **kw):
    return dict(type=t, block=0, **kw)


OURS_TINY = {
    "format": "copylp-certificate-v2",
    "blocks": [{"steps": [{"X": [1], "Y": [0]}], "n": 5}],
    "objective": {"type": "ingleton"},
    "bound": "1",
    "multipliers": [{"m": m, "row": r} for m, r in [
        ("1", _row("mono", i=2)), ("1", _row("cmi", i=2, j=3, K=[0, 1])), ("1", _row("cmi", i=2, j=4, K=[0, 1, 3])),
        ("1", _row("mono", i=3)), ("1", _row("cmi", i=3, j=4, K=[0, 1, 2])),
        ("1", _row("mono", i=0)), ("1", _row("cmi", i=0, j=2, K=[1])), ("1", _row("cmi", i=0, j=3, K=[1, 2])),
        ("1", _row("cmi", i=0, j=4, K=[1, 2, 3])),
        ("-1", _row("copy_id", step=0, S=[1], T=[0])), ("1", _row("mono", i=4)), ("1", _row("cmi", i=4, j=1, K=[0])),
        ("1", _row("cmi", i=4, j=2, K=[0, 1])), ("1", _row("cmi", i=4, j=3, K=[0, 1, 2])),
        ("1", _row("cmi", i=0, j=1, K=[2])), ("1", _row("cmi", i=0, j=1, K=[3])),
        ("1/3", _row("cmi", i=2, j=3, K=[])), ("2/3", _row("cmi", i=2, j=3, K=[])),
        ("1", _row("copy_ci", step=0, Sp=[4], U=[2])), ("1", _row("cmi", i=4, j=2, K=[0])),
        ("-1", _row("copy_ci", step=0, Sp=[4], U=[3])), ("1", _row("copy_ci", step=0, Sp=[4], U=[3])),
    ]],
}


@pytest.mark.skipif(VERIFIER is None, reason="verify_certificate.py not found")
def test_tiny_ours_is_valid_in_our_format():
    spec = importlib.util.spec_from_file_location("verify_certificate_for_tests", VERIFIER)
    V = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(V)
    assert V.check(copy.deepcopy(OURS_TINY))[0] == 1


def test_tiny_ours_converted():
    official, s, c = MS.convert(copy.deepcopy(OURS_TINY))
    assert (s, c) == (3, 3)
    assert official["blocks"][0]["copies"] == [{"source": [1], "given": 1}]
    kinds = [t[0] for t in official["blocks"][0]["terms"]]
    assert "independence" in kinds and "exchange" in kinds
    # the two copy_ci rows with m = +1 give independence weights -3 each, merged into one term
    assert [t for t in official["blocks"][0]["terms"] if t[0] == "independence"] == [["independence", -6, 0]]
    # copy_id with m = -1 (L = 3): exchange weight +3, positions {0}, T = 0, W = A
    assert [t for t in official["blocks"][0]["terms"] if t[0] == "exchange"] == [["exchange", 3, 0, 1, 0, 1]]
    r = check(official)
    assert (r.bound, r.s, r.c) == (1, 3, 3)


@pytest.mark.parametrize("name, change, reason", [
    ("sym row", lambda d: d["multipliers"].append(
        {"m": "0", "row": _row("sym", sigma=[1, 0, 2, 3], S=[0])}), "'sym' is not converted"),
    ("copy_ex row", lambda d: d["multipliers"].append(
        {"m": "0", "row": _row("copy_ex", step=0, S=[1], R=[], T=[])}), "'copy_ex' is not converted"),
    ("mc row", lambda d: d["multipliers"].append({"m": "0", "row": _row("mc", kind="icd")}), "'mc' is not converted"),
    ("linear objective", lambda d: d.__setitem__("objective", {"type": "linear", "terms": [[[0], "1"]]}),
     "Ingleton objective"),
    ("format v1", lambda d: d.__setitem__("format", "copylp-certificate-v1"), "copylp-certificate-v2"),
    ("negative cmi multiplier", lambda d: d["multipliers"][1].__setitem__("m", "-1"), "negative multiplier"),
    ("wrong bound", lambda d: d.__setitem__("bound", "2"), "internal"),
    ("copy_id S outside X", lambda d: d["multipliers"][9]["row"].__setitem__("S", [2]), "subset of X"),
])
def test_converter_refuses(name, change, reason):
    d = copy.deepcopy(OURS_TINY)
    change(d)
    with pytest.raises(MS.ConversionError) as e:
        MS.convert(d)
    assert reason in str(e.value), str(e.value)


# ------------------------------------------------------------------ our real certificates
@lru_cache(maxsize=None)
def converted(name):
    official, s, c = MS.convert(MS.load_certificate(CERT_DIR / name))
    return MS.dumps(official), s, c


@needs_certs
@pytest.mark.parametrize("name, bound", [
    ("cert_185-1212_shannon-copy.json", Fraction(185, 1212)),
    ("cert_19-124_shannon-copy.json", Fraction(19, 124)),
    ("cert_11-72_shannon-copy.json", Fraction(11, 72)),
])
def test_converted_certificates(name, bound):
    data, s, c = converted(name)
    r = CS.check_bytes(data)
    assert r.bound == bound and Fraction(c, s) == bound and (r.s, r.c) == (s, c)
    assert r.size <= 4 * 1024 * 1024 and r.terms <= 50000 and r.blocks <= 64


@needs_certs
def test_185_1212_beats_19_124_and_matches_the_shipped_file():
    data, _, _ = converted(CERT_185)
    assert CS.check_bytes(data).bound < Fraction(19, 124)
    shipped = CERT_DIR.parent / "submission" / "certificate.json"
    if shipped.is_file():
        assert shipped.read_bytes() == data, "the shipped certificate.json differs from a fresh conversion"


@needs_certs
@pytest.mark.parametrize("where", ["mutual", "exchange", "independence"])
def test_mutated_real_certificate_rejected(where):
    data, _, _ = converted("cert_19-124_shannon-copy.json")
    obj = json.loads(data)
    term = next(t for b in obj["blocks"] for t in b["terms"] if t[0] == where)
    term[1] += 1
    rejected(obj, "")


@needs_certs
def test_command_lines(tmp_path):
    out = tmp_path / "submission"
    run = subprocess.run([sys.executable, str(CONVERTER), str(CERT_DIR / "cert_19-124_shannon-copy.json"),
                          str(out / "certificate.json")], capture_output=True, text=True)
    assert run.returncode == 0 and "c/s = 19/124" in run.stdout, run.stdout + run.stderr
    run = subprocess.run([sys.executable, str(CHECKER), str(out)], capture_output=True, text=True)
    assert run.returncode == 0 and run.stdout.startswith("VALID  bound = 19/124") and ": NO" in run.stdout
    run = subprocess.run([sys.executable, str(CHECKER), str(out), "--record", "1/6"], capture_output=True, text=True)
    assert run.returncode == 0 and ": YES" in run.stdout
    (out / "certificate.json").write_bytes(dumps(_mut(EX_B, BAD["changed weight"][0])))
    run = subprocess.run([sys.executable, str(CHECKER), str(out)], capture_output=True, text=True)
    assert run.returncode == 1 and run.stdout.startswith("INVALID")
    run = subprocess.run([sys.executable, str(CHECKER), str(tmp_path / "missing")], capture_output=True, text=True)
    assert run.returncode == 1 and run.stdout.startswith("INVALID")
    bad = tmp_path / "ours_sym.json"
    d = copy.deepcopy(OURS_TINY)
    d["multipliers"].append({"m": "0", "row": _row("sym", sigma=[1, 0, 2, 3], S=[0])})
    bad.write_text(json.dumps(d), encoding="utf-8")
    run = subprocess.run([sys.executable, str(CONVERTER), str(bad), str(tmp_path / "x" / "certificate.json")],
                         capture_output=True, text=True)
    assert run.returncode == 1 and run.stdout.startswith("REFUSED") and not (tmp_path / "x").exists()
