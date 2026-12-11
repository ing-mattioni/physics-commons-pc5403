# Searches

All LPs: one copy program per block, symmetry A↔B, C↔D on the base, maximise -Ing with h(ABCD) = 1, interior point with crossover (HiGHS). "Float" means a floating-point LP value or test, not a proof.

| What | How many | Outcome | Float or exact |
|---|---:|---|---|
| Fifth step on Chang's P: one variable copied over Z, Z non-empty, at least one variable left out (`fifth_steps.csv`) | 5,100 programs (all) | 32 below 19/124: 11/72 (1), 15/98 (3), 49/320 (18), 17/111 (10); 5,068 equal 19/124 | values float; the 32 values exact (certificates checked) |
| Sixth step on the 11/72 program (one variable over Z, 2 to 6 left out), then pair steps on P (`sixth_steps.csv`) | 2,109 of 10,872 programs | below 11/72: 2 programs (all at 185/1212); running | float; 185/1212 exact (certificates checked) |
| Third and fourth copies of A over the same set (`z=a:bctvwxy`, `q=a:bctvwxyz`) and four other seventh steps | 6 programs (n = 13, 14) | all 185/1212 | float |
| Page symmetry: h(πS) = h(S) for permutations π of the copies x, y (, z) of A | 2 programs (n = 12, 13) | no change: 185/1212 | float |
| J(Q) with valid cuts that reproduce 185/1212 (does Q cut off the 185/1212 optimum?): the fifth-step programs and the candidates of the earlier screen | 4,377 of 9,239 programs | none below 185/1212; running | float |
| Intersection of the 32 fifth-step programs (joint LP, blocks sharing the base) | 31 extension tests at the 11/72 optimum | the 11/72 optimum extends to all of them | float |
| P's first three steps (R) plus one step copying two variables over any non-empty Z | 4,572 programs (all) | none below 19/124; best 19/124 (19 programs); 139 below 5/32 | float |
| Catalogued inequalities at the 11/72 optimum, 24 relabellings each (DFZ list of 214 and the 435-entry Csirmaz 2013 list) | 649 inequalities | none violated | exact |
| Local search over programs with at most 10 variables (steps copying 1 or 2 variables), values cached up to A↔B, C↔D | 34,150 programs | none below 19/124; 36 equal 19/124 (variants of P); 198 below 5/32, all with R's first two steps | float |
| J(Q) = LP value of Q with valid cuts that reproduce 11/72 (does Q cut off the 11/72 optimum?) | 4,170 programs | none below 11/72 | float |
| Matúš–Csirmaz equalities added on the base (tightness, I(C;D) = 0, I(A;B|CD) = 0) | P, the 11/72 program | no change | exact certificates |
