# Certificate formats

Two JSON formats: `copylp-certificate-v1` (one copy program) and `copylp-certificate-v2` (several copy programs, "blocks", sharing the base coordinates). A certificate states that `-Ing(h) <= bound * h(ABCD)` for every vector `h` that satisfies the rows of every block. It also proves it, by a linear identity with exact rational multipliers.

## Common conventions

- **Numbers.** Every number is a JSON string `"p"` or `"p/q"`, with decimal integers and an optional leading `-` (e.g. `"11/72"`, `"-3"`). The denominator is not zero. Arithmetic is exact.
- **Variables.** Variables are non-negative integers. `0, 1, 2, 3` are the base variables `A, B, C, D`.
- **Sets.** A set is a JSON list of distinct variable numbers. The order does not matter.
- **Coordinates.** `h(S)` is the coordinate of a non-empty set `S`. `h(∅) = 0`: a term on the empty set is dropped.
- **Copy program.** A program is a list of steps `{"X": [...], "Y": [...]}`, numbered `k = 0, 1, …`.
  - Before step `k` the variables are `W_k = {0, …, m_k - 1}`, with `m_0 = 4`.
  - `X_k` is non-empty, `X_k` and `Y_k` are subsets of `W_k`, and `X_k ∩ Y_k = ∅`.
  - The step creates the variables `m_k, …, m_k + |X_k| - 1`. The `t`-th of them (`t = 0, 1, …`) is the copy of the `t`-th smallest element of `X_k`. Then `m_{k+1} = m_k + |X_k|`.
  - The program has `n = 4 + Σ |X_k|` variables, and `N` denotes all of them.
  - For `S ⊆ X_k`, `S'` is the set of the copies of the elements of `S`.
- **Group `G`.** `G` is written as the four permutations of the base, `σ[i]` = image of `i`, and `σS = {σ[i] : i ∈ S}`: `[0,1,2,3]`, `[1,0,2,3]`, `[0,1,3,2]`, `[1,0,3,2]`. That is, `id`, `A↔B`, `C↔D`, and both.
- **Ingleton.** `Ing(h) = h(AB) + h(AC) + h(AD) + h(BC) + h(BD) - h(A) - h(B) - h(CD) - h(ABC) - h(ABD)`, which equals `I(A;B|C) + I(A;B|D) + I(C;D) - I(A;B)`.
- **JSON.** A file with a repeated key in any object is rejected.

## Format v1

| Field | Content |
|---|---|
| `format` | `"copylp-certificate-v1"` |
| `program` | `{"base": 4, "steps": [...], "text": ...}`. `base` must be 4 (default 4); `text` is informative. |
| `n` | Number of variables; must equal `4 + Σ |X_k|`. |
| `sym`, `exchange`, `mc` | Booleans; absent means `false`. They allow the row types below. |
| `objective` | `{"type": "ingleton"}`: the maximised form is `-Ing`. Or `{"type": "linear", "terms": [[set, number], ...]}`: the maximised form is `Σ number·h(set)` (sets of the program's variables). |
| `bound` | The number `v`. |
| `multipliers` | List of `{"m": number, "row": descriptor}`. A descriptor may carry `"block": 0`. |
| `primal` | Optional. List of `[set, number]`, giving the non-zero coordinates of one point; every other coordinate is 0. Sets are non-empty and not repeated. |

All other fields (`statement`, `bound_float`, `lp_value_float`, `optimum_proved`, `meta`) are informative and are not checked.

## Format v2

| Field | Content |
|---|---|
| `format` | `"copylp-certificate-v2"` |
| `blocks` | Non-empty list of `{"steps": [...], "n": ..., "text": ...}`, one copy program per block, numbered `0, 1, …`; `n` as in v1. |
| `sym`, `exchange`, `mc`, `bound` | As in v1. |
| `objective` | As in v1. A `"linear"` objective may use base sets only. |
| `multipliers` | List of `{"m": number, "row": descriptor}`. Every descriptor carries `"block": i`, a valid block index. |
| `primal` | Optional. `{"base": [[set, number], ...], "blocks": [list_0, list_1, ...]}` with one list per block. `base` sets are subsets of `{0,1,2,3}`; `list_i` holds `[set, number]` with sets of block `i` that are **not** subsets of `{0,1,2,3}`. Missing coordinates are 0. |

**Base and private coordinates.** A row of block `i` is written in the variables of block `i`. Its term on a set `S` is a term on:

- the **shared base coordinate** `h(S)` if `S ⊆ {0,1,2,3}` — the same unknown for all blocks;
- the **private coordinate** `h_i(S)` of block `i` otherwise.

Variable numbers `≥ 4` of different blocks are unrelated. A v1 certificate is the case of one block.

## Row descriptors

Each descriptor stands for a linear form `row(h)` in the coordinates of its block. Fields of a descriptor other than `block` and those listed below are ignored. Ineligible descriptors make the certificate invalid, even with multiplier 0.

| `type` | Fields | Linear form `row(h)` | Conditions | Multiplier |
|---|---|---|---|---|
| `mono` | `i` | `h(N) - h(N \ {i})` | `0 <= i < n` | `>= 0` |
| `cmi` | `i`, `j`, `K` | `h(K∪{i}) + h(K∪{j}) - h(K∪{i,j}) - h(K)` | `i ≠ j`, both `< n`; `K ⊆ N`, `i, j ∉ K` | `>= 0` |
| `copy_id` | `step`, `S`, `T` | `h(S'∪T) - h(S∪T)` | `S ⊆ X_step`, `S` non-empty; `T ⊆ Y_step` | any sign |
| `copy_ci` | `step`, `Sp`, `U` | `h(Sp∪Y∪U) - h(Sp∪Y) - h(Y∪U) + h(Y)`, with `Y = Y_step` | `Sp` non-empty subset of the variables created by `step`; `U ⊆ W_step \ Y_step` | any sign |
| `sym` | `sigma`, `S` | `h(σS) - h(S)` | only if `sym` is true; `sigma` one of the four lists of `G` (integers); `S ⊆ {0,1,2,3}` | any sign |

What the rows say:

- `mono` and `cmi` are the elemental Shannon inequalities (`row(h) >= 0`).
- `copy_id` says that `(S', T)` has the joint entropies of `(S, T)` (copy lemma).
- `copy_ci` says `I(Sp; U | Y) = 0`, a consequence of `I(X'; W∖Y | Y) = 0` (copy lemma).
- `sym` says that `h` is invariant under `σ`.

Two switches exist in the code but are not used by the certificates of this package:

- `exchange` allows `copy_ex` rows: `h(S'∪R∪T) - h(S∪R'∪T)` for `S, R ⊆ X_step`, `T ⊆ Y_step`. They state that X and its copy are exchangeable given Y.
- `mc` allows `mc` rows on the base: tightness, `I(C;D) = 0` and `I(A;B|CD) = 0`, after Matúš–Csirmaz. These are not Shannon or copy-lemma rows.

## What is checked

1. Every block's program is legal, and every descriptor is legal for its block.
2. Every `mono` or `cmi` multiplier is `>= 0`.
3. **Identity.** Coefficient by coefficient over all coordinates (shared base coordinates summed over the blocks, private coordinates per block):

        Σ_rows  m · row(h)  =  bound · h(ABCD)  −  objective(h)

   For `"ingleton"` the right-hand side is `bound · h(ABCD) + Ing(h)`.
4. If any `sym` row is listed, the objective must involve base sets only and be invariant under `G`.

**Meaning.** Let `h` satisfy every `mono`/`cmi` row as `>= 0` and every other used row as `= 0`. Then the left side is `>= 0`, so `objective(h) <= bound · h(ABCD)`.

**From this to M.** Take any distribution of `(A, B, C, D)` and apply the copy lemma step by step, in each block separately. The entropy functions of the extensions agree on the shared base coordinates and satisfy all rows above. Hence `-Ing <= bound · H(ABCD)` for all distributions, i.e. `M <= bound`.

With `sym` rows the identity gives the inequality for `G`-invariant points only. Such a certificate is turned into one without `sym` rows by applying the four relabellings of `G` to the identity and averaging (`proof.md` §5, `code/sym_to_blocks.py`). Certificates without `sym` rows need no such step.

## Primal check

If `primal` is present, the checker builds the point (absent coordinates are 0) and verifies:

- `h(ABCD) = 1`;
- in every block, **every** row the program allows holds. The rows are generated from the programs, not read from the certificate:
  - `row >= 0` for all `mono` and `cmi` rows;
  - `row = 0` for all `copy_id` and `copy_ci` rows of every step;
  - `row = 0` for all `sym` rows if `sym` is true (likewise `copy_ex` / `mc` if enabled);
- `objective(h) = bound`.

Then `bound` is attained, so it is the exact optimum of the linear programme "maximise `objective` subject to `h(ABCD) = 1` and all rows of all blocks". This says nothing about `M` beyond the upper bound.
