"""pytest suite: run from the code folder with  python -m pytest tests"""
import copy
import json
import random
import subprocess
import sys
from fractions import Fraction
from math import comb
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
UTIL = HERE.parent
# the verifier sits next to the code, or one folder up (package layout)
VERIFIER = next(p for p in (UTIL / "verify_certificate.py", UTIL.parent / "verify_certificate.py") if p.exists())
sys.path.insert(0, str(VERIFIER.parent))
sys.path.insert(0, str(UTIL))

import copylp as C  # noqa: E402
import verify_certificate as V  # noqa: E402
from copylp_exact import certificate_dict, certify, certify_any  # noqa: E402

A, B, Cc, D = 1, 2, 4, 8
ZY_VIOLATION = {m: -a for m, a in C.ZHANG_YEUNG.items()}


def cert_json(program, sym=False, objective=None, formulation="reduced", exchange=False):
    cert = certify(C.build(program, sym, objective, formulation, exchange), "ipm")
    return cert, json.loads(json.dumps(certificate_dict(cert)))


# ------------------------------------------------------------------ basics
def test_shannon_row_count():
    for n in range(4, 9):
        assert sum(1 for _ in C.shannon_rows(n)) == n + comb(n, 2) * 2 ** (n - 2)


def test_ingleton_expansion():
    alt = C.lin((1, C.mi(A, B, Cc)), (1, C.mi(A, B, D)), (1, C.mi(Cc, D)), (-1, C.mi(A, B)))
    assert alt == C.INGLETON


def test_guess_fraction():
    assert C.guess_fraction(19 / 124) == Fraction(19, 124)
    assert C.guess_fraction(0.25) == Fraction(1, 4)


# ------------------------------------------------------------------ 1/4 without copy steps
@pytest.mark.parametrize("formulation", ["simple", "reduced"])
@pytest.mark.parametrize("sym", [False, True])
def test_shannon_quarter(formulation, sym, tmp_path):
    cert, d = cert_json("", sym, None, formulation)
    assert cert.bound == Fraction(1, 4) and cert.optimum_proved
    bound, n, _, exact, what, _ = V.check(d)
    assert "Ingleton" in what
    assert bound == Fraction(1, 4) and n == 4 and exact
    p = tmp_path / "c.json"
    p.write_text(json.dumps(d))
    out = subprocess.run([sys.executable, str(VERIFIER), str(p)], capture_output=True, text=True)
    assert out.returncode == 0 and out.stdout.startswith("PASS") and "1/4" in out.stdout


# ------------------------------------------------------------------ Zhang-Yeung
def test_zhang_yeung_not_shannon():
    v = C.implied([], C.ZHANG_YEUNG, formulation="simple")
    assert v > 0.2
    cert, d = cert_json([], False, ZY_VIOLATION, "simple")
    assert cert.bound == Fraction(1, 4) and V.check(d)[0] == Fraction(1, 4)


def test_zhang_yeung_single_copy():
    """Copy of one variable over two: exactly A|CD, C|AD, D|AC make ZY implied (exact bound 0, verified)."""
    proving = set()
    for x in range(4):
        rest = [v for v in range(4) if v != x]
        for Y in [(rest[0], rest[1]), (rest[0], rest[2]), (rest[1], rest[2])]:
            prog = [((x,), Y)]
            v = C.implied(prog, C.ZHANG_YEUNG, formulation="simple")
            if v < 1e-9:
                cert, d = cert_json(prog, False, ZY_VIOLATION, "reduced")
                assert cert.bound == 0 and V.check(d)[0] == 0
                proving.add(C.format_program(prog))
            else:
                assert v > 1e-3
    assert proving == {"A|CD", "C|AD", "D|AC"}


# ------------------------------------------------------------------ simple vs reduced
def random_program(rng, max_n=8):
    steps, m = [], 4
    for _ in range(rng.randint(1, 3)):
        a = rng.randint(1, min(2, max_n - m)) if max_n - m >= 1 else 0
        if a == 0:
            break
        X = rng.sample(range(m), a)
        rest = [v for v in range(m) if v not in X]
        Y = rng.sample(rest, rng.randint(0, min(3, len(rest))))
        steps.append((tuple(X), tuple(Y)))
        m += a
    return steps


def test_simple_vs_reduced_random():
    rng = random.Random(20261210)
    progs = [random_program(rng) for _ in range(12)]
    for prog in progs:
        for sym in (False, True):
            vals, bounds = [], []
            for form in ("simple", "reduced"):
                lp = C.build(prog, sym, None, form)
                r = C.solve(lp, "simplex")
                assert r.status == "Optimal"
                vals.append(r.value)
                if lp.n <= 7:
                    cert = certify(lp, res=r)
                    assert cert.optimum_proved
                    assert V.check(json.loads(json.dumps(certificate_dict(cert))))[0] == cert.bound
                    bounds.append(cert.bound)
            assert abs(vals[0] - vals[1]) < 1e-8, (prog, sym, vals)
            if bounds:
                assert bounds[0] == bounds[1]


def test_ipm_matches_simplex():
    lp = C.build("CD|AB; A|B,4", True, None, "reduced")
    assert abs(C.solve(lp, "simplex").value - C.solve(lp, "ipm").value) < 1e-7


def test_simple_vs_reduced_exchange_random():
    rng = random.Random(7)
    for prog in [random_program(rng) for _ in range(6)]:
        vals = [C.lp_value(prog, True, None, f, "ipm", exchange=True) for f in ("simple", "reduced")]
        assert abs(vals[0] - vals[1]) < 1e-8, (prog, vals)


# ------------------------------------------------------------------ literature targets (coordinator, 2026-12-10)
P = "rs=bd:ac; tu=cd:abs; v=b:acrst; w=b:crstv"
GR = "rs=bd:ac; t=c:abs; u=b:acrst"
LITERATURE = [
    ("", True, Fraction(1, 4)),
    ("r=c:ab", True, Fraction(1, 6)),
    ("rs=bd:ac", True, Fraction(1, 6)),
    ("rs=bd:ac; t=c:adr", True, Fraction(1, 6)),
    (GR, True, Fraction(3, 19)),
    (GR, False, Fraction(1, 5)),
    ("rs=bd:ac; tu=cd:abs; v=b:acrst", True, Fraction(5, 32)),
    (GR + "; v=b:acrstu", True, Fraction(11, 70)),
    (P, True, Fraction(19, 124)),
    (P, False, Fraction(3, 17)),
]


def test_parse_literature():
    assert C.parse_program("rs=bd:ac; t=c:abs") == [((1, 3), (0, 2)), ((2,), (0, 1, 5))]
    # tuple order matters for naming only: s is the copy of b (index 4) in "rs=db:ac"
    assert C.parse_program("rs=db:ac; t=c:abs") == [((3, 1), (0, 2)), ((2,), (0, 1, 4))]
    assert C.format_lit(C.parse_program(P)) == P


@pytest.mark.parametrize("program,sym,target", LITERATURE)
@pytest.mark.parametrize("formulation", ["simple", "reduced"])
def test_literature_values(program, sym, target, formulation):
    assert abs(C.lp_value(program, sym, None, formulation, "ipm") - float(target)) < 1e-9


@pytest.mark.parametrize("formulation", ["simple", "reduced"])
def test_P_exact_certificate(formulation, tmp_path):
    cert, d = cert_json(P, True, None, formulation)
    assert cert.bound == Fraction(19, 124) and cert.optimum_proved
    p = tmp_path / "P.json"
    p.write_text(json.dumps(d))
    out = subprocess.run([sys.executable, str(VERIFIER), str(p)], capture_output=True, text=True)
    assert out.returncode == 0 and out.stdout.startswith("PASS  bound = 19/124") and "exact LP optimum" in out.stdout
    # reported optimal base point
    h = {C.mask(s): Fraction(v) for s, v in d["primal"]}
    want = {A: "69/124", B: "69/124", Cc: "1/2", D: "1/2", A | B: "105/124",
            A | Cc: "193/248", A | D: "193/248", B | Cc: "193/248", B | D: "193/248"}
    assert all(h.get(m, 0) == Fraction(want.get(m, "1")) for m in range(1, 16))


def test_P_exchange_same_value():
    cert, d = cert_json(P, True, None, "reduced", exchange=True)
    assert cert.bound == Fraction(19, 124) and cert.optimum_proved
    assert d["exchange"] and V.check(d)[0] == Fraction(19, 124)
    assert abs(C.lp_value(P, True, None, "simple", "ipm", exchange=True) - 19 / 124) < 1e-9


def test_exchange_rows_need_flag():
    _, d = cert_json(P, True, None, "reduced", exchange=True)
    assert any(e["row"]["type"] == "copy_ex" for e in d["multipliers"])
    d["exchange"] = False
    expect_fail(d)


# ------------------------------------------------------------------ multi-block (phase 2)
def multi_cert(programs):
    import multiblock as MB
    lp = MB.build_multi(programs)
    cert = certify(lp, "ipm")
    return cert, json.loads(json.dumps(certificate_dict(cert)))


def test_multiblock_P_alone(tmp_path):
    cert, d = multi_cert([P])
    assert d["format"] == "copylp-certificate-v2" and cert.bound == Fraction(19, 124) and cert.optimum_proved
    out = run_cli(tmp_path, json.dumps(d))
    assert out.returncode == 0 and out.stdout.startswith("PASS  bound = 19/124") and "exact LP optimum" in out.stdout


def test_multiblock_two_copies_same_value():
    import multiblock as MB
    assert abs(MB.joint([GR, GR])[0] - 3 / 19) < 1e-9


@pytest.mark.parametrize("pair", [("r=c:ab", "rs=bd:ac"), ("CD|AB", "AB|CD"), (GR, "rs=bd:ac; tu=cd:abs; v=b:acrst")])
def test_multiblock_pair_at_most_each(pair):
    cert, d = multi_cert(list(pair))
    singles = [C.lp_value(p, True, None, "reduced", "ipm") for p in pair]
    assert float(cert.bound) <= min(singles) + 1e-9
    assert V.check(d)[0] == cert.bound and V.check(d)[3]


def test_verifier_rejects_row_moved_between_blocks():
    _, d = multi_cert(["CD|AB", "CD|AB; AB|CD"])
    for typ in ("copy_id", "copy_ci", "cmi"):
        for k, e in enumerate(d["multipliers"]):
            row = e["row"]
            touches_private = typ != "cmi" or any(v >= 4 for v in row["K"] + [row["i"], row["j"]])
            if row["type"] == typ and row["block"] == 0 and touches_private:
                bad = copy.deepcopy(d)
                bad["multipliers"][k]["row"]["block"] = 1  # same descriptor, other block's coordinates
                expect_fail(bad)
                break
    bad = copy.deepcopy(d)
    bad["multipliers"][0]["row"]["block"] = 2  # no such block
    expect_fail(bad)
    bad = copy.deepcopy(d)
    del bad["multipliers"][0]["row"]["block"]  # v2 rows must carry a block index
    expect_fail(bad)


# ------------------------------------------------------------------ mc (phase 3)
@pytest.fixture(scope="module")
def gr_mc():
    cert = certify(C.build(GR, True, None, "reduced", mc=True), "ipm")
    return cert, json.loads(json.dumps(certificate_dict(cert)))


def test_mc_value_and_label(gr_mc, tmp_path):
    cert, d = gr_mc
    assert cert.bound == Fraction(3, 19) and d["mc"] is True
    assert any(e["row"]["type"] == "mc" for e in d["multipliers"])
    out = run_cli(tmp_path, json.dumps(d))
    assert out.returncode == 0 and "USES mc ROWS" in out.stdout and "Matus-Csirmaz" in out.stdout
    assert abs(C.lp_value(GR, True, None, "simple", "ipm", mc=True) - 3 / 19) < 1e-9


def test_mc_rows_need_flag(gr_mc):
    d = copy.deepcopy(gr_mc[1])
    d["mc"] = False
    expect_fail(d)


@pytest.mark.parametrize("bad", [{"type": "mc", "kind": "tight", "i": 4}, {"type": "mc", "kind": "nope"}])
def test_mc_bad_descriptor(gr_mc, bad):
    d = copy.deepcopy(gr_mc[1])
    d["multipliers"].append({"m": "0", "row": bad})
    expect_fail(d)


def test_no_mc_label_without_mc_rows(good):
    assert "USES mc" not in V.check(good)[4]


# ------------------------------------------------------------------ cut pool (phase 3)
def test_cutpool_seed_reproduces_value():
    import cutpool as CP
    pool = CP.Pool()
    b = CP.Block(GR, pool)
    assert CP.block_cuts(b, pool) > 0
    assert abs(pool.master()[0] - 3 / 19) < 1e-9
    assert abs(CP.J(b, pool) - 3 / 19) < 1e-9  # J of the seed itself: no gain
    assert CP.J(CP.Block("r=c:ab", pool), pool) >= 3 / 19 - 1e-9  # a weaker program cannot gain


def test_cutpool_cuts_are_valid_for_their_block():
    import cutpool as CP
    pool = CP.Pool()
    b = CP.Block("rs=bd:ac; tu=cd:abs; v=b:acrst", pool)
    CP.block_cuts(b, pool)
    for a, _ in pool.cuts:
        assert b.maximise(c_base=-a)[0] <= 1e-8


# ------------------------------------------------------------------ sym -> four blocks (phase 4)
@pytest.fixture(scope="module")
def gr_blocks():
    import sym_to_blocks as SB
    _, one = cert_json(GR, True, None, "reduced")
    assert any(e["row"]["type"] == "sym" for e in one["multipliers"])
    return one, json.loads(json.dumps(SB.convert(one)))


def test_sym_to_blocks_gr(gr_blocks, tmp_path):
    _, four = gr_blocks
    assert four["sym"] is False and len(four["blocks"]) == 4
    assert not any(e["row"]["type"] == "sym" for e in four["multipliers"])
    bound, _, used_sym, exact, what, _ = V.check(four)
    assert bound == Fraction(3, 19) and not used_sym and exact and "Ingleton" in what
    out = run_cli(tmp_path, json.dumps(four))
    assert out.returncode == 0 and out.stdout.startswith("PASS  bound = 3/19") and "exact LP optimum" in out.stdout


def test_sym_to_blocks_from_v2_one_block():
    import multiblock as MB
    import sym_to_blocks as SB
    lp = MB.build_multi([GR])
    d = json.loads(json.dumps(certificate_dict(certify(lp, "ipm"))))
    four = SB.convert(d)
    assert V.check(json.loads(json.dumps(four)))[:4] == (Fraction(3, 19), 8, False, True)


def test_sym_to_blocks_tampered(gr_blocks):
    _, four = gr_blocks
    d = copy.deepcopy(four)
    k = next(i for i, e in enumerate(d["multipliers"]) if e["row"]["block"] == 2 and e["row"]["type"] == "cmi")
    d["multipliers"][k]["m"] = str(Fraction(d["multipliers"][k]["m"]) + Fraction(1, 1000))
    expect_fail(d)
    d = copy.deepcopy(four)
    d["sym"] = True  # flag alone changes nothing; the identity still holds without sym rows
    assert V.check(d)[0] == Fraction(3, 19)


# ------------------------------------------------------------------ pages (phase 5, float only)
def test_pages_structure_is_checked():
    for prog, pages in [("rs=bd:ac; t=c:abs; u=c:absr", [6, 7]),   # u is not copied over Z + t
                        ("r=c:ab; s=c:abr; t=d:ab", [4, 5]),        # pages are not the last steps
                        ("r=c:ab; s=d:abr", [4, 5])]:              # different copied variables
        with pytest.raises(ValueError):
            C.build(prog, True, None, "reduced", pages=pages)


def test_pages_values():
    prog = "rs=bd:ac; t=c:abs; u=c:abst"
    plain = C.lp_value(prog, True, None, "reduced", "ipm")
    vs = C.lp_value(prog, True, None, "simple", "ipm", pages=[6, 7])
    vr = C.lp_value(prog, True, None, "reduced", "ipm", pages=[6, 7])
    assert abs(vs - vr) < 1e-9 and vr <= plain + 1e-9


def test_pages_has_no_certificate():
    with pytest.raises(SystemExit):
        C.main(["--program", "r=c:ab; s=c:abr", "--sym", "--pages", "r,s", "--cert"])


def test_dense_exact_path(monkeypatch):
    import copylp_exact
    monkeypatch.setattr(copylp_exact, "_fast", lambda *a, **k: None)  # force the python-flint dense solve
    cert, d = cert_json(GR, True, None, "reduced")
    assert cert.bound == Fraction(3, 19) and cert.optimum_proved and V.check(d)[3]


def test_lazy_certificate():
    lp = C.build(GR, True, None, "reduced")
    cert = certify_any(lp, "lazy")
    assert cert.bound == Fraction(3, 19) and cert.optimum_proved
    assert V.check(json.loads(json.dumps(certificate_dict(cert))))[0] == Fraction(3, 19)


# ------------------------------------------------------------------ verifier rejects tampering
@pytest.fixture(scope="module")
def good():
    return cert_json("CD|AB", True, None, "reduced")[1]


def find(d, typ):
    return next(i for i, e in enumerate(d["multipliers"]) if e["row"]["type"] == typ)


def expect_fail(d):
    with pytest.raises(V.Bad):
        V.check(d)


def test_verifier_accepts(good):
    assert V.check(good)[0] == Fraction(good["bound"])


def test_tamper_bound(good):
    d = copy.deepcopy(good)
    d["bound"] = str(Fraction(d["bound"]) - Fraction(1, 1000))
    expect_fail(d)


def test_tamper_multiplier(good):
    d = copy.deepcopy(good)
    d["multipliers"][0]["m"] = str(Fraction(d["multipliers"][0]["m"]) * 2)
    expect_fail(d)


def test_tamper_drop_row(good):
    d = copy.deepcopy(good)
    del d["multipliers"][find(d, "cmi")]
    expect_fail(d)


def test_tamper_negative_inequality(good):
    d = copy.deepcopy(good)
    i = find(d, "cmi")
    d["multipliers"][i]["m"] = str(-Fraction(d["multipliers"][i]["m"]))
    expect_fail(d)


def test_negative_multiplier_rejected_even_if_identity_holds():
    # I(A;B) row with multiplier -1 plus the same row as +1 via a duplicate: identity unchanged, sign illegal
    _, d = cert_json("", False, None, "simple")
    row = {"type": "cmi", "i": 0, "j": 1, "K": []}
    d["multipliers"] += [{"m": "-1", "row": row}, {"m": "1", "row": row}]
    expect_fail(d)


@pytest.mark.parametrize("bad_row", [
    {"type": "cmi", "i": 0, "j": 1, "K": [0, 2]},        # K contains i
    {"type": "cmi", "i": 0, "j": 0, "K": [2]},           # i == j
    {"type": "cmi", "i": 0, "j": 9, "K": []},            # out of range
    {"type": "mono", "i": 7},                            # out of range
    {"type": "copy_id", "step": 0, "S": [0], "T": []},   # S not in X = CD
    {"type": "copy_id", "step": 0, "S": [2], "T": [3]},  # T not in Y = AB
    {"type": "copy_ci", "step": 0, "Sp": [4], "U": [0]},  # U meets Y
    {"type": "copy_ci", "step": 0, "Sp": [2], "U": [3]},  # Sp not new
    {"type": "copy_ci", "step": 1, "Sp": [4], "U": [2]},  # no step 1
    {"type": "sym", "sigma": [0, 2, 1, 3], "S": [1]},    # sigma not in G
    {"type": "sym", "sigma": [1, 0, 2, 3], "S": [4]},    # S not in ABCD
    {"type": "bogus"},
])
def test_tamper_illegal_descriptor(good, bad_row):
    d = copy.deepcopy(good)
    d["multipliers"].append({"m": "0", "row": bad_row})  # even with multiplier 0
    expect_fail(d)


def test_sym_rows_need_sym_flag(good):
    d = copy.deepcopy(good)
    assert any(e["row"]["type"] == "sym" for e in d["multipliers"])
    d["sym"] = False
    expect_fail(d)


def test_tamper_primal(good):
    d = copy.deepcopy(good)
    assert "primal" in d
    s, v = d["primal"][0]
    d["primal"][0] = [s, str(Fraction(v) + 1)]
    expect_fail(d)


def run_cli(tmp_path, text):
    p = tmp_path / "c.json"
    p.write_text(text)
    return subprocess.run([sys.executable, str(VERIFIER), str(p)], capture_output=True,
                          text=True)


def test_cli_rejects_duplicate_keys(good, tmp_path):
    text = json.dumps(good)
    text = text.replace('"bound": "1/6"', '"bound": "1/20", "bound": "1/6"', 1)
    assert '"1/20"' in text
    out = run_cli(tmp_path, text)
    assert out.returncode == 1 and out.stdout.startswith("FAIL") and "duplicate" in out.stdout


def test_cli_malformed_is_fail_not_crash(tmp_path):
    for text in ("[]", '{"format": "copylp-certificate-v1"}', "not json"):
        out = run_cli(tmp_path, text)
        assert out.returncode == 1 and out.stdout.startswith("FAIL")


def test_cli_linear_objective_is_labelled(tmp_path):
    d = {"format": "copylp-certificate-v1", "program": {"base": 4, "steps": []}, "n": 4, "sym": False,
         "objective": {"type": "linear", "terms": []}, "bound": "0", "multipliers": []}
    out = run_cli(tmp_path, json.dumps(d))
    assert out.returncode == 0 and "NOT the Ingleton score" in out.stdout


def test_number_format(good):
    d = copy.deepcopy(good)
    d["bound"] = "1e5"
    expect_fail(d)


def test_illegal_program(good):
    d = copy.deepcopy(good)
    d["program"]["steps"][0]["Y"] = [0, 2]  # Y meets X
    expect_fail(d)
