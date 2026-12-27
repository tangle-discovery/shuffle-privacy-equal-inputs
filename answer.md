VERDICT: UNKNOWN — this run neither proved nor refuted the full statement. Neither permitted first line (`VERDICT: PROVED`, `VERDICT: COUNTEREXAMPLE`) can be written honestly.

# What was to be settled

Theorem 3.1 of Feldman, McMillan and Talwar ([arXiv:2208.04591v1](https://arxiv.org/abs/2208.04591v1)), as first published, and withdrawn in the v2 errata (30 Oct 2023). Fix n ≥ 2 and ε0 > 0, and write e := e^{ε0} and q := 1/(e+1). Let R^{(i)} be adaptive ε0-DP local randomizers and A_s the adaptive shuffler. Then for any neighbouring X_0, X_1 ∈ D^n and any D that satisfies the data processing inequality,
D(A_s(X_0) ‖ A_s(X_1)) ≤ D(P_0(ε0,q) ‖ P_1(ε0,q)).

# What this run established (all on these pages)

1. **New partial theorem, proved for every randomizer, adaptive, with general output spaces** ([partial-theorem](partial-theorem.md)). The statement holds for every neighbouring pair whose n−1 shared entries are all equal: X_b = (x^b, y, …, y). This covers:
   - every adaptive sequence of ε0-DP local randomizers, including those outside E_{ε0};
   - every n and every ε0 > 0;
   - output spaces with countably generated σ-algebras.

   The proof does not use the decomposition of Corollary 3.4 or the post-processing of Lemma 3.5. It shows a one-step convex-order domination of the per-step privacy-loss variable, then sums the steps by a martingale argument. The step the errata flags (deciding whether 1 ∈ K) does not occur in it.
   The same holds when the other users' inputs are i.i.d. random from any distribution independent of b (Corollary on the same page).
2. **Obstruction lemma** ([evidence](evidence.md) §1). A triple (R(x^0), R(x^1), R(x_i)) is a post-processing, by one kernel, of the reference triple (Y^0_{1,q}, Y^1_{1,q}, Y_q) if and only if R(x_i) ≥ (R(x^0)+R(x^1))/(e+1). That condition is exactly the errata's class E_{ε0}. So any proof built like Lemma 3.5 or Lemma 7.3 (one kernel per label, applied to the reference labels) can reach E_{ε0} and nothing beyond it.
3. **Exact check of one non-E randomizer** ([src/exact_nonE.py](src/exact_nonE.py.md)). At ε0 = ln 2 the inequality holds for n = 2…25 at every γ ≥ 1, in rational arithmetic. Its datasets have equal other entries, so the partial theorem already covers it.
4. **Numerical search for a counterexample** ([evidence](evidence.md) §3). The search covered:
   - n = 2 with adaptive randomizers, up to 4 outputs;
   - n = 3 with adaptive randomizers, up to 3 outputs;
   - n = 4 with adaptive randomizers, 2 outputs, equal or distinct other entries;
   - n = 3, 4 with position-dependent non-adaptive randomizers and equal or distinct other entries;
   - n ≤ 20 with identical randomizers and equal other entries;
   - n ≤ 6 with all entries distinct.

   It found no violation (largest excess at the level of float rounding). In each searched case the reference value was matched but never exceeded.

# What remains open (the unknown)

The statement for neighbouring pairs whose other entries x_2, …, x_n are **not all equal**, for randomizers outside E_{ε0}.
- The errata covers distinct others only inside E_{ε0}.
- The partial theorem covers all randomizers only for equal others.
- No argument found here joins the two. The obstacle is that the hidden assignment of distinct others to positions blocks the product-density formula on which the partial theorem rests.
- Arbitrary neighbouring pairs do not follow from equal-others pairs: arXiv:2504.07414 (Apr 2025, Sec. 7) calls the question of whether the equal-others pair is the most vulnerable an open conjecture.

So Theorem 3.2 and Figures 1–3 can now be cited for arbitrary ε0-DP randomizers **when all other users hold the same value**. In general they can be cited only for E_{ε0} (errata, Theorem 7.1).
