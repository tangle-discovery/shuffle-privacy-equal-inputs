---
kind: evidence
---
# Theorem 3.1 holds for every adaptive ε0-DP randomizer sequence when the other n−1 users hold equal values

**Scope.** This proves the originally published Theorem 3.1 of FMT ([arXiv:2208.04591v1](https://arxiv.org/abs/2208.04591v1)) for every neighbouring pair of the form
X_0 = (x^0, y, …, y), X_1 = (x^1, y, …, y)
(the changed entry may sit at any index, since A_s shuffles). It covers every n ≥ 2, every ε0 > 0, every adaptive sequence of ε0-DP local randomizers (inside or outside E_{ε0}) and every D that satisfies the data processing inequality. Pairs whose other entries are not all equal are **not** covered. The full statement remains open (see [answer](answer.md)).

**Notation.** e := e^{ε0}, q := 1/(e+1). For a test function φ with values in [0,1] and γ ≥ 0, the hockey-stick divergence is E_γ(P‖Q) := sup_φ (Pφ − γQφ) = sup_S (P(S) − γQ(S)).

**Measurability assumption.**
- Each S^{(t)} is a measurable space with a countably generated σ-algebra (for example any standard Borel space).
- Each R^{(t)} is a Markov kernel from S^{(1)}×…×S^{(t−1)}×D to S^{(t)}. ε0-DP means R^{(t)}(h,x)(B) ≤ e·R^{(t)}(h,x')(B) for all h, x, x' and measurable B.

This assumption is only used to get jointly measurable density versions (Step 2). It loses nothing for any output space used in practice (finite, countable, ℝ^d, Polish). The input domain D needs no structure, since only the three points x^0, x^1, y enter.

## Step 0: reduction to hockey-stick divergences with γ ∈ [1, e]

The trade-off function T(P,Q) is determined by the values E_γ(Q‖P), γ ≥ 0. Indeed sup{Qφ : Pφ ≤ α} = inf_{γ≥0} [E_γ(Q‖P) + γα], by Lagrange duality on the closed convex set {(Pφ, Qφ) : φ a test}. If E_γ(A_1‖A_0) ≤ E_γ(P_1‖P_0) for all γ ≥ 0, then T(A_0,A_1) ≥ T(P_0,P_1). Blackwell's theorem ([Dong, Roth, Su, *Gaussian Differential Privacy*, JRSS-B 2022; arXiv:1905.02383, Theorem 2.10](https://arxiv.org/pdf/1905.02383#page=12), citing Blackwell 1950) then gives a randomized map f with f(P_b) = A_s(X_b) for b = 0, 1. DPI gives D(A_s(X_0)‖A_s(X_1)) ≤ D(P_0‖P_1) for every such D.

So it suffices to show E_γ(A_s(X_0)‖A_s(X_1)) ≤ E_γ(P_0‖P_1) for all γ ≥ 0, and the same with both pairs swapped.
- **Swapped pairs.** (X_1, X_0) is again an equal-others pair with x^0 and x^1 exchanged. The reference is symmetric: (n_0,n_1) ↦ (n_1,n_0) maps P_0 to P_1 and P_1 to P_0. So one direction suffices.
- **γ ∈ [0,1).** Use E_γ(P‖Q) = 1 − γ + γ·E_{1/γ}(Q‖P) (take complements of S). This reduces to γ > 1 for the swapped pair.
- **γ ≥ e.** The left side is 0, because A_s(X_0) ≤ e·A_s(X_1): each fixed-π law changes one kernel factor by at most a factor e, and A_s is a mixture over π.

So fix γ ∈ [1, e].

## Step 1: the one-step convex-order lemma (new)

**Lemma 1.** Let μ_0, μ_1, ν be probability measures on a common space such that all three pairs satisfy ε0-DP (ratios of probabilities of every event lie in [1/e, e]). Let L_b := dμ_b/dν (these exist because μ_b ≤ eν), Z ~ ν and V := L_0(Z) − γ L_1(Z). Let V* be the law with
- atom e−γ with probability q,
- atom 0 with probability (e−1)q,
- atom 1−γe with probability q.

Then V ≤_cx V*: E g(V) ≤ E g(V*) for every convex g.

V* is the law of (ℓ_0 − γℓ_1)(Y_q) in the reference experiment: ℓ_b = dY^b_{1,q}/dY_q takes the value (e,1) on label 0, (1,e) on label 1 and (0,0) on label 2.

*Proof.*
- **Where L lives.** DP gives, ν-a.e., L = (L_0,L_1) ∈ K := {1/e ≤ l_0, l_1 ≤ e, l_1/e ≤ l_0 ≤ e·l_1}. K is the hexagon with vertices (1/e,1/e), (1,1/e), (e,1), (e,e), (1,e), (1/e,1). E L_0 = E L_1 = 1, so E V = 1−γ = E V*.
- **Range of V.** On K, V lies between a := 1−γe (at (1,e)) and b := e−γ (at (e,1)). Check the six vertices: a/e ≥ a; e(1−γ) ≥ a; (1−γ)/e ≥ a; 1−γ/e ≤ b; γ ≤ e.
- **Reduction to call and put prices.** For two real variables with equal means, convex order is equivalent to E(V−k)_+ ≤ E(V*−k)_+ for every k. By put–call parity this can be checked with calls for k ≥ 0 and with puts (k−V)_+ for k ≤ 0.
- **Calls, k ∈ [0,b].** Let h(l) := (e·l_0 − l_1)/(e²−1). Then (l_0 − γl_1 − k)_+ ≤ (b−k)·h(l) on K. The left side is convex in l and the right side is affine, so checking the vertices is enough:
  - (e,1): b−k ≤ (b−k)·1.
  - (1,1/e): V = b/e, and (b/e − k)_+ ≤ (b−k)/e because k ≥ 0.
  - The other four vertices have V ≤ 0 ≤ k and h ≥ 0 (h is 0 at (1,e) and (1/e,1)).

  Taking expectations, E(V−k)_+ ≤ (b−k)·E h(L) = (b−k)(e−1)/(e²−1) = q(b−k) = E(V*−k)_+.
- **Calls, k ≥ b.** Both sides are 0.
- **Puts, k ∈ [a,0].** Let h'(l) := (e·l_1 − l_0)/(e²−1). Then (k − V)_+ ≤ (k−a)·h'(l) on K. Again check the vertices:
  - (1,e): equality.
  - (1/e,1): V = a/e, and (k − a/e)_+ ≤ (k−a)/e because k ≤ 0.
  - (e,e): h' = e/(e+1), V = e(1−γ). The worst case is k = 0, where the inequality reads (e+1)(1−γ) ≥ 1−γe, i.e. γ ≤ e.
  - (1/e,1/e): h' = 1/(e(e+1)), V = (1−γ)/e. The same inequality γ ≤ e appears.
  - (e,1) and (1,1/e): V ≥ 0 ≥ k and h' = 0.

  So E(k−V)_+ ≤ (k−a)·E h'(L) = q(k−a) = E(k−V*)_+.
- **Puts, k ≤ a.** Both sides are 0. ∎

Remark: Lemma 1 needs **no** decomposition of the randomizer and no E_{ε0} condition. It holds for every ε0-DP triple, including triples that are not post-processings of the reference triple (see [evidence](evidence.md) §1). [src/cxlp.py](src/cxlp.py.md) re-checks it numerically as a linear program over laws on the hexagon's vertices (worst excess 1e−11, the LP tolerance).

## Step 2: densities of the shuffled laws

Write h_t = z_{1:t−1}, μ_{b,t}(h_t) = R^{(t)}(h_t, x^b) and ν_t(h_t) = R^{(t)}(h_t, y). Let N be the law of z_{1:n} when every user holds y (z_t ~ ν_t(h_t) sequentially). Let L_{b,t}(h_t, z_t) be a jointly measurable version of dμ_{b,t}(h_t)/dν_t(h_t), with values in [1/e, e].

**How the version is built.** Fix finite partitions 𝒫_m that increase and generate S^{(t)}. Put L^m(h,z) = Σ_{B∈𝒫_m} 1_B(z)·μ(h,B)/ν(h,B), with 0/0 := 1. Each L^m is jointly measurable. For fixed h it is a ν(h)-martingale that converges ν(h)-a.s. to the density (martingale convergence). Then L := limsup_m L^m, clipped to [1/e,e], is jointly measurable.

Under X_b the position τ of user 1 is uniform on [n], and every other position runs R^{(t)}(·, y). The law given τ = τ_0 therefore has N-density L_{b,τ_0}(h_{τ_0}, z_{τ_0}), since all other kernel factors coincide with those of N. Hence

  A_s(X_b)(dz) = (1/n) Σ_{τ=1}^n L_{b,τ}(h_τ, z_τ) · N(dz),

and, with V_τ := L_{0,τ}(h_τ,z_τ) − γ·L_{1,τ}(h_τ,z_τ),

  E_γ(A_s(X_0)‖A_s(X_1)) = E_N[ ( (1/n) Σ_τ V_τ )_+ ].        (★)

**The reference has the same form.** P_b is the count statistic of the non-adaptive shuffle in which user 1 draws Y^b_{1,q} and the others draw Y_q. The likelihood ratio between b = 0 and b = 1 is a function of the counts, so passing to counts loses nothing, and

  E_γ(P_0‖P_1) = E[ ( (1/n) Σ_τ V*_τ )_+ ]  with V*_1, …, V*_n i.i.d. ~ V*.

## Step 3: summing adapted convex-order-dominated increments

**Lemma 2.** Let V_1, …, V_n be bounded and adapted to a filtration (F_t). Suppose the conditional law of V_t given F_{t−1} is a.s. ≤_cx a fixed law V*. Then E g(V_1+…+V_n) ≤ E g(V*_1+…+V*_n) for every convex g, where the V*_t are i.i.d. copies of V*.

*Proof.* Induct on n.
- Put g_1(s) := E g(s + V*). It is convex.
- Conditional convex order gives E[g(S_{n−1} + V_n) | F_{n−1}] ≤ g_1(S_{n−1}), because S_{n−1} is F_{n−1}-measurable.
- The induction hypothesis applied to g_1 gives E g_1(S_{n−1}) ≤ E g_1(S*_{n−1}) = E g(S*_n). ∎

Under N, the conditional law of z_t given h_t is ν_t(h_t). The triple (μ_{0,t}(h_t), μ_{1,t}(h_t), ν_t(h_t)) is ε0-DP because R^{(t)}(h_t,·) is an ε0-DP local randomizer. Lemma 1 therefore applies to the conditional law of V_t. Use the convex function g(s) = (s/n)_+ in Lemma 2 and combine with (★):

  E_γ(A_s(X_0)‖A_s(X_1)) ≤ E_γ(P_0(ε0,q)‖P_1(ε0,q)),  γ ∈ [1,e].

Step 0 extends this to all γ ≥ 0, to both directions and to every D that satisfies DPI. ∎

## Where this departs from the original proof of Lemma 3.5, and why the errata's objection does not apply

1. **No mixture decomposition.** There is no decomposition (Corollary 3.4), no p_R ≤ p*, and no relabelling map g(·, p). The errata's error lives entirely in the constructive post-processing f of Algorithm 1, specifically in sampling whether 1 ∈ K with a b-independent probability α. No post-processing f is constructed here. The existence of f comes from Blackwell's theorem after the inequality has been proved for all hockey-stick divergences.
2. **Per-step domination is convex order, not Blackwell dominance.** Lemma 3.5's method needs each step's triple to be a post-processing of the reference triple. That holds only on E_{ε0} ([evidence](evidence.md) §1). Lemma 1 asks only for convex-order domination of the scalar privacy-loss increment V. Every ε0-DP triple satisfies it.
3. **Adaptivity.** It is handled by the conditional form of Lemma 2, applied under the all-y reference law N. No uniform p* across histories is needed.
4. **Where equal others is used.** Only in Step 2: the density of A_s(X_b) with respect to one product-type law N is an average of single-step ratios. With distinct x_2, …, x_n, the density is a ratio of permanents (the others' positions are hidden too), and (★) fails. That is exactly the open part.

## Corollary: other users with i.i.d. random inputs

Let ρ be a probability distribution on D that does not depend on b. To keep measurability trivial, take ρ finitely supported, or assume x ↦ R^{(t)}(h,x)(B) is measurable. Let the other users' inputs Y_2, …, Y_n be i.i.d. ~ ρ, unknown to the adversary, and let A_b := law of A_s(x^b, Y_2, …, Y_n) with the Y_i integrated out. Then E_γ(A_0‖A_1) ≤ E_γ(P_0‖P_1) for all γ ≥ 0, and the same domination holds for every D that satisfies DPI.

*Proof.* Condition on the position τ of user 1 and on h_t. The user at a position t ≠ τ has an input that has influenced no earlier output, so the input is still ~ ρ. Its output kernel is therefore the mixture ν̄_t(h_t) := ∫ R^{(t)}(h_t,x) ρ(dx). Each R^{(t)}(h_t,x) is within a factor e of μ_{b,t}(h_t), so the triple (μ_{0,t}, μ_{1,t}, ν̄_t) is ε0-DP. Steps 2 and 3 then run verbatim with ν_t replaced by ν̄_t, and Step 0 applies unchanged. ∎

This does **not** settle the case of fixed distinct x_2, …, x_n. There, the others' inputs form a uniformly random permutation of a fixed multiset (sampling without replacement). The conditional input law at position t then depends on τ and on the history, which breaks (★).

## Why distinct fixed others resist this method (record of failed reductions)

1. **Posterior-weight form.** Take N := A_s(w, x_2, …, x_n). Then dA_b/dN = Σ_τ P_N(T=τ | z)·L_{b,τ}. The weights are uniform only when all others share one kernel. The N-martingale D_t = Λ_0 − γΛ_1 has increments that also re-weight past positions, so Lemma 2 does not apply directly.
2. **Index emulation.** Equal-others users could publicly draw a fresh index and emulate x_j. This is ε0-DP, and with the indices revealed the result has product form, so the theorem applies. But user 1 also consumes an index, so the emulated dataset is a mixture over the displaced index J, not X_b.
3. **Phantom-slot coupling.** Draw π as a uniform labelling plus one phantom label, and let user 1 displace a uniformly random label. Revealing the labelling gives a density that is a sum of products of **two** one-step ratios (at τ and at the phantom slot), which Lemma 2 does not cover.
4. **Joint convexity of E_γ in a b-independent mixture.** It bounds averages of experiments, and so points the wrong way for a fixed dataset.
5. **Mode revelation (blanket or clone style).** Split each other user's kernel as ν_i = λc + (1−λ)p_i with a common c, and reveal the modes. With λ = 2q, matching the reference, the conditions needed are exactly ν_i ≥ (μ_0+μ_1)/(e+1), i.e. E_{ε0} again. Any argument that hides user 1 among revealed common-mode users therefore reproduces the errata's restriction. The convex-order argument avoids this only because, with equal others, nothing has to be revealed.
