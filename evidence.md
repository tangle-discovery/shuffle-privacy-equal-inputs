---
kind: evidence
---
# Evidence: obstruction lemma, n = 2 closed form, exact non-E check, counterexample searches

## 1. Obstruction lemma: slot-wise post-processing reaches exactly E_{ε0}

**Lemma.** Let e = e^{ε0} > 1 and q = 1/(e+1), and let (μ_0, μ_1, ν) be an ε0-DP triple. A Markov kernel K from {0,1,2} to S with K∘Y^0_{1,q} = μ_0, K∘Y^1_{1,q} = μ_1 and K∘Y_q = ν exists **iff** ν ≥ (μ_0+μ_1)/(e+1) setwise.

*Proof.* Write K_j := K(j,·).
- The first two equations are e·q·K_0 + q·K_1 = μ_0 and q·K_0 + e·q·K_1 = μ_1. They force K_0 = (eμ_0 − μ_1)/(e−1) and K_1 = (eμ_1 − μ_0)/(e−1). Both are ≥ 0 by DP and have mass 1.
- Then K_0 + K_1 = μ_0 + μ_1, and the third equation reads ν = (μ_0+μ_1)/(e+1) + ((e−1)/(e+1))·K_2.
- So K_2 = ((e+1)ν − μ_0 − μ_1)/(e−1), which has mass 1. It is a probability measure iff it is nonnegative. ∎

This condition is the errata's decomposition (7), so E_{ε0} is exactly the class of randomizers each of whose triples is a post-processing of the reference single-user triple. Lemma 3.5 (at p = p*) and Lemma 7.3 (at (p*, q*) = (q, 0)) both sample every slot from a kernel indexed by its label. They therefore need this condition at every step, and that kind of proof cannot get beyond E_{ε0}.

**Example outside E_{ε0}** (ε0 = ln 2):
- R(x^0) = (2/5, 1/5, 2/5)
- R(x^1) = (1/5, 2/5, 2/5)
- R(y) = (2/5, 2/5, 1/5)

At the third output, 1/5 < 4/15 = (2/5 + 2/5)/3.

## 2. n = 2 closed form of the reference

For 1 ≤ γ ≤ e: E_γ(P_0‖P_1) = e(e−γ)/(e+1)².

## 3. Exact and numerical checks (scripts are under src/)

| check | script | result |
|---|---|---|
| Example above, X_b = (x^b, y, …, y), n = 2…25, every breakpoint γ ∈ [1,e], **exact rationals** | [src/exact_nonE.py](src/exact_nonE.py.md) | no violation. At γ = 1 and n = 2, LHS 0.12 vs RHS 0.2222; at n = 25, 0.03564 vs 0.06499. Output: [src/exact_nonE.out](src/exact_nonE.out.md) |
| Lemma 1 (convex order) as an LP over laws on the hexagon's vertices: 60 ε0 values in [0.05,5] × 40 γ values × 80 k values | [src/cxlp.py](src/cxlp.py.md) | worst excess 1.0e−11 (LP tolerance) |
| n = 2, **adaptive**, k ≤ 4 outputs, alternating LP (randomizers and set), 30 restarts per (k, γ), ε0 ∈ {0.5,1,2,3} | [src/opt2.py](src/opt2.py.md) | best equals the reference to 1e−16, never above |
| n = 3, 4, non-adaptive and position-dependent, equal or distinct others, k ≤ 4 | [src/optn.py](src/optn.py.md) | max excess ≤ 2.8e−16 |
| n = 3, **adaptive**, k ≤ 3, equal or distinct others | [src/optad.py](src/optad.py.md) | max excess ≤ 2.8e−16 |
| n = 4, **adaptive**, k = 2, equal or distinct others (15 history-dependent randomizers); k = 3, distinct others (40 randomizers) | [src/optad.py](src/optad.py.md) | max excess ≤ 2.8e−16 |
| n = 7, identical randomizer, all entries distinct, k = 3 (Nelder–Mead, 6 restarts) | [src/scan_distinct.py](src/scan_distinct.py.md) | no excess, but the optimiser clearly under-converged (best −0.11 at γ = 1), so this case is weak evidence |
| n = 5, 8, 10, 20, identical randomizer, equal others, k = 3, 4, Nelder–Mead | [src/scan_counts.py](src/scan_counts.py.md) | strict DP: max excess 6e−16. An earlier run allowed a 1e−9 DP tolerance; that gave +2.6e−10, traced to a ratio of e·(1+1e−9) and so an artefact. |
| n = 4, 5, 6, identical randomizer, **all entries distinct**, k = 3, 4 | [src/scan_distinct.py](src/scan_distinct.py.md) | all below the reference (best −1.8e−3) |
| fixed-p family (P_0(p), P_1(p)) vs p*, n ≤ 11 | [src/explore.py](src/explore.py.md) | no violation, so the monotonicity in p claimed by Lemma 3.5 holds numerically |

**How to read these.** The searches are local (alternating LP or Nelder–Mead, with restarts) over small alphabets. They are evidence that no small counterexample exists, not a proof. Distinct-others cases with randomizers outside E, for n ≥ 7 or with larger alphabets, were not searched.

## 4. Status of the problem (sources checked 2026-12-14)

- FMT v2 errata ([arXiv:2208.04591v2](https://arxiv.org/abs/2208.04591v2), p. 2 and §7): the general statement is a conjecture.
- arXiv:2504.07414 (Apr 2025), §1 and §3.3: describes the "stronger clone" general bound as flawed and unproven. §7 states as an open conjecture that the most vulnerable pair has all other entries equal.

We did not find the equal-others theorem proved above in these sources. We did not run a wider literature search, so whether it is new is **unknown**.
