# Two engines: the 2026 proofs of RH for ζ, side by side

This note rebuilds the two 2026 proofs of the Riemann hypothesis for ζ in the language of analytic number theory. One proof is
OpenAI's ERH manuscript (11 December 2026); the other is the Alpöge–Claude proof (November 2026), in the form explained for ζ by
the guide prepared for M. O. Rubinstein. We check their working parts ourselves and look for where a shorter analytic proof could
come from. The proofs belong to their authors. The checks are ours (`rh_two_engines_check.py`, Section 7), as is the Lean replay
of OpenAI's proof in `lean_replay/`.

## 1. The answer in brief

* **Neither proof is computational.** Both are conceptual arguments in the line of Stepanov's method for curves over finite
  fields, carried over to the integers. The machine work shows in their length and in the Lean formalizations, not in the method.
* **The analysis in both is short and classical.** Each needs one criterion that turns a one-sided bound for a smoothed prime sum
  into the absence of zeros. In the guide that is a page; in OpenAI's manuscript it is about 5% of the text. All the length
  is in one arithmetic object: it must be divisible by many primes to high multiplicity, and its size must be known precisely.
* **Human compression is already far along for Alpöge's route.** Luke Sernau and colleagues compressed the 175,187-module Lean
  development to about 76,000 lines and then to a readable edition. Liu wrote out a complete 698-page proof from Sernau's
  arrangement, citing only published literature. Banks's exposition is 39 pages. Part I of the guide explains the proof for ζ
  in about 23 pages. OpenAI's manuscript is 145 pages and relies on three companion tensor-geometry preprints; its arithmetic
  inputs are elementary. In Lean, Sernau's compact edition (about 76,000 lines) is shorter than OpenAI's (about 200,000).
* **A purely analytic route exists, and it stopped at 7/8.** OpenAI's earlier quasi-RH paper (30 September 2026, 199 pages)
  uses cubic theta series, Poisson summation, a sextic large sieve and a zero detector built from Möbius-weighted Dirichlet
  polynomials. It proves that no zeros lie in Re s > 7/8. Both RH proofs needed multiplicity to reach 1/2.
* **So a leg up from analysis, if there is one, is not in the criterion.** Section 6 names four specific places where it could
  be.

## 2. What exists to read

| Document | Route | Size | Status |
|---|---|---|---|
| OpenAI, *The extended Riemann hypothesis for Dedekind zeta functions* (11 Dec 2026) | Stepanov–Bombieri over ℤ, rank replaced by tensor functionals | 145 pp; companion preprints *Arithmetic tensor geometry* (104 pp), *Euclidean geometry in the asymptotic spectrum of tensors*, *Adelic comparison for tensors and Hodge filtrations* | complete; Lean, 1083 modules, about 200,000 lines, replayed here (`lean_replay/`). Its §§1–2 are a 15-page sketch for ℚ |
| Alpöge–Claude Lean development (20 Nov 2026) and announcement | chains of theta lifts | 175,187 modules (about 17 million lines); announcement 4 pp | formal; checked by Rubinstein |
| Sernau and colleagues, compact edition (25 Nov) and readable rewrite `lsernau/abc-lean` (18 Dec) | the same construction, rearranged | about 76,000 lines (794 modules); the RH part of the rewrite is 542 modules | formal; both checked by Rubinstein |
| B. Liu, arXiv 2611.38136 v2 | Sernau's arrangement | 698 pp | complete written proof of GRH for Dirichlet L-functions, citing only the literature |
| Guide for ζ, prepared for M. O. Rubinstein (draft, 21 Nov) | Alpöge–Claude, ζ only | 164 pp; Part I is about 23 pp | the reduction to the main inequality (M) is proved; (M) is quoted from Lean |
| W. D. Banks, arXiv 2612.09198 | Alpöge–Claude | 39 pp | expository |
| M. Planat, arXiv 2612.05457 | theta-lift approach | 40 pp | worked examples for conductors 3, 4, 5, 8, with exact-arithmetic checkers |
| OpenAI, *The quasi-Riemann hypothesis* (30 Sep 2026) | analytic: cubic theta, large sieve | 199 pp | proves no zeros in Re s > 7/8 |

## 3. One skeleton

Chebyshev bounded primes with one integer. In Erdős's form: C(2n, n) is divisible by every prime in (n, 2n] and is at
most 4ⁿ, so Σ_{n<p≤2n} log p ≤ n log 4. In general, a nonzero integer Δ divisible by p^{e_p} for each p in some set satisfies

  Σ_p e_p log p ≤ log |Δ|.  (divisibility ≤ size)

This inequality always bounds primes from above, and an upper bound is exactly what the criterion needs. Stepanov's method on a
curve is the same comparison with multiplicity: a nonzero function vanishing to order r at N points, with poles of total degree
D, satisfies rN ≤ D. Both proofs are this comparison with a better object. The table extends the comparison table that closes
OpenAI's outline.

| | Curve over 𝔽_Q (Stepanov–Bombieri) | OpenAI, K = ℚ | Alpöge–Claude, ζ (guide) |
|---|---|---|---|
| What is counted | rational points P ≠ P_∞ | primes p with sp/X ∈ E, weight d_p log p, d_p = (p−1)/p² | prime powers n with the ramp weight (x/n − 1)₊, sorted into residue-class cells |
| Auxiliary object | a rational function f ≠ 0 | a tensor T with 0/1 entries, built from base-q digits | the matrix of a chain of m theta lifts between definite unitary groups |
| Source of divisibility | v(P)^Q = v(P) | z^p ≡ z (mod p), corrected as in Dwork's splitting function: valuation ≥ j d_p in degree j | at a prime inert in the CM field the formal group has height 2: an a-th derivative gains a(1/p + 1/p³ + …) |
| Source of multiplicity | f = (Σ u_i v_i^r)^r, since r is a power of the characteristic | b^m ≡ b (mod q) for a digit b, with m a power of the auxiliary prime q | composing m lifts multiplies the matrices, so the exponents add |
| Multiplicity | r = √Q | m ≍ X^{1/2−δ} | m ≈ √x |
| Size bound | pole degree ≤ ar + bQ | log of an output ≤ m log q + o(log m) | squared Gaussian norm ‖z^a‖² = a!, with the term linear in a computed exactly (Kronecker–Chowla–Selberg, Siegel's mass formula, Weyl's dimension formula) |
| What replaces f ≢ 0 | a nonzero element of Φ(ker Ψ) | the excess per output e(T) ≥ c₀A − o(A) for one admissible family | an injective lattice map whose images fill the target (trace formula) and whose denominators are controlled (Galois cohomology) |
| Divisibility ≤ size, in the form used | rN ≤ D | 0 ≤ Σ_p (H(U) − B_p(U)) ≤ log ‖U‖₂ for tensors | e log p ≤ log ‖T‖ + μ_max(M) − μ(L) for a map of lattices |

## 4. The ζ case of each proof, step by step

### 4.1 Alpöge–Claude, as explained by the guide

1. **The statistic.** G(x) = Σ_{n≤x} Λ(n)(x/n − 1) − x log x + (1+γ)x. Its Mellin transform is
   −ζ′/ζ(s)/(s(s−1)) − 1/(s−1)² + (1+γ)/(s−1), and the explicit formula reads
   G(x) = log 2π − Σ_ρ x^ρ/(ρ(ρ−1)) + O(x⁻²). This sum converges absolutely; that is the point of the smoothing. If every zero is on
   the line, then |G(x) − log 2π| ≤ (2 + γ − log 4π)√x = 0.0462√x. We reproduce the guide's values exactly (Section 7, A1).
2. **The criterion.** Suppose that for arbitrarily large Y, G(x) ≤ x^θ for all x ∈ [Y, Y^{3/2}]. Then ζ has no zero with
   Re s > θ. This is Landau's theorem on Mellin transforms of functions of one sign, localized to intervals; the guide proves it
   in one page (Part II §1).
3. **Why Chebyshev stalls.** log n! = Σ_r Λ(r)⌊n/r⌋. The fractional parts hide all information about ψ(n) − n. A useful object
   needs exponents that are smooth in p, and a size known to within x^{−1/2} of its linear term.
4. **Smooth exponents.** These come from derivatives of functions with complex multiplication. At an inert prime p, an a-th
   derivative is divisible by p to the power a(1/p + 1/p³ + …) − O(log a). Subtracting weights w attached to the places reached by
   Frobenius gives Σ_{h odd} (a/p^h − w)₊, and (a/p^h − w)₊ = w(x/p^h − 1)₊ with x = a/w. This is exactly the ramp of G. We check
   the model case on the lemniscate numbers (Section 7, A2).
5. **The table and (M).** The places form a table of 2 rows and n columns; each prime power falls in a cell by its residue class
   modulo N = 4n and the quadratic symbol χ_q. The divisibility side P is compared with its main term M, averaged over translates
   of the distinguished cells:
   (1/n) Σ_u Σ_t Σ_j (P − M) ≤ E,  with E/B ≤ x^{Cε}(x/m + xm/k + m + k/n²).
   The guide quotes this inequality from Lean. We reproduce its worked example exactly (Section 7, A3).
6. **From the table to G.** Averaging over translates leaves (δb/2) R_{q,d}(x), with
   R_{q,d} = G + G_{χ_q} − G_{χ_d} − G_{χ_qχ_d}. The auxiliary primes q and d are astronomically large (log q ≍ Y^{ε/5}). Chosen
   well, they make the three twisted sums at most x^{1/2+ε} (zero density and mean squares over the modulus) and make the cells
   at the enormous scale negligible (the classical zero-free region). This gives G(x) ≤ x^{1/2+Cε} on [Y, Y^{3/2}], hence RH.

**Where the length is.** All of it is in (M). Divisibility needs the integrality of the theta kernels in suitable coordinates.
Size needs Gaussian norms together with the period, mass and dimension formulas. Rank needs a relative trace formula, so that
the images of many maps fill the target. Denominators need a bound, by √b, on the logarithm of the product of certain
Galois-cohomology orders; the guide reports that its Lean proof uses μ = 0 (Ferrero–Washington), statements named after Kato's
Euler systems, and modularity lifting. In Liu's written version these become orbital integrals, Selmer bounds and crystalline
local calculations, over 698 pages.

### 4.2 OpenAI, for K = ℚ (their §§1–2)

1. **The prime sum.** S(X, s; E) = Σ_{sp/X∈E} d_p log p with d_p = (p−1)/p². Here E is a union of intervals of logarithmic
   measure log q, for a fixed large prime q, so the main term is log q.
2. **The criterion.** If RH fails, Gaussian smoothing on the log scale isolates a dominant conjugate pair of zeros. Choosing each
   piece of E at random among its translates by powers of q gives S(X, s; E) ≥ log q + m^{−1+ξ} for every s in a range of
   dilations. Here m is a power of q of order X^{1/2−δ}, and ξ = δ/1000.
3. **One determinant for all primes.** In the Vandermonde det(y_i^j), replacing Y^{kp+s} by Y^s(Y^p − Y)^k makes column j
   divisible by p^{⌊j/p⌋}, for every p at once. This multiplicity-one case gives Mertens' bound; we checked it exactly in
   `rh_tensor_geometry_check.py`.
4. **Multiplicity from Frobenius at q.** Since b^m ≡ b (mod q) when m is a power of q, one can write
   y = q^m(v − b^m) + (qb)^m. Then w = q^m(v − b^m) mod q^{m+1} still determines only c = (v − b) mod q, so the full increase in
   rank, from one to q, survives. This is their replacement for f ≢ 0 (Section 7, B1–B2).
5. **Tensor functionals and the product formula.** Rank is replaced by a geometric functional H on tensors whose indices sit at
   points of a plane; an index copied to several points costs log q times half the perimeter of their convex hull. Local
   functionals at each p satisfy 0 ≤ Σ_p (H(U) − B_p(U)) ≤ log ‖U‖₂. At p, Dwork's congruence gives valuation at least j d_p in
   degree j; we check numerically that d_p is the sharp rate (Section 7, B3). If RH fails, the excess per output satisfies
   e(T) ≤ o(1) for every admissible family.
6. **The lower bound.** With A = ⌊√(log m)⌋ extra digits, one admissible family has e(T) ≥ c₀A − o(A). Since A → ∞, this
   contradicts step 5.

**Where the length is.** About 70% of the manuscript is the tensor-functional analysis and the construction of one admissible
family: pressures and masks for symmetric algebras, probes, the activation inequality, reflection, filtered powers and the
angular clock for the high digits. The companion preprints add more. The arithmetic inputs are only Fermat's congruence, Dwork's
splitting function and the product formula.

## 5. Why the exponent is one half

* **Curve.** r(N + 1) ≤ rQ + (2g + 1)Q with r = √Q gives N + 1 − Q ≤ (2g + 1)√Q.
* **OpenAI.** A zero with real part β produces an excess of order X^{β−1}, and the argument needs m·X^{β−1} → ∞. In the height
  estimate, each of the m factors costs a factor of order m, so m² = o(X) is needed. Then m ≍ X^{1/2−δ} works exactly when
  β > 1/2 + δ.
* **Alpöge–Claude.** The errors are x/m, made once at the ends of the chain, and m, accumulated over the steps. They balance at
  m ≈ √x, which gives G ≤ x^{1/2+ε}. If the accumulated cost were m², balance would come at m = x^{1/3}, and the same analysis
  would give only Re s > 2/3. This is the guide's §I.8, and step 14 of the announcement: "one would stop at 2/3".

In every case the square root comes from the same balance as Stepanov's r = √Q.

## 6. Where a shorter analytic proof could come from

The criterion is not the place to look: it is classical and already short. Our Möbius Green energy is Beurling-blind (filter 2
of `RH_ROUTES.md`), and every method that succeeded in 2026 uses the ring structure of ℤ, addition as well as multiplication,
which Beurling's generalized integers lack. OpenAI's RH proof uses Fermat's and Dwork's congruences. Alpöge–Claude uses CM
formal groups and theta series. The quasi-RH paper uses cubic theta series and the additive large sieve. Any shortcut must carry
that structure. Four openings, all open:

* **T1 (OpenAI ℚ case: compute the functionals).** The arithmetic is elementary, and the length is the evaluation of tensor
  functionals: pressures, slopes, masks, probes. That is convex analysis. If the functional values the proof needs had closed
  variational formulas, Parts II–V could shrink to a computation. Quantum functionals already have such a formula: a maximum of
  entropy over a moment polytope. This is the opening that fits "an analytic formulation gives a leg up" most directly. First
  step: compute H and J exactly on the small tensors of their outline (label ranks, the unit triangle, matrix multiplication),
  then on the smallest admissible families.
* **T2 (Alpöge–Claude: a lighter (M)).** The guide notes that with accumulated cost m² in place of m the same machine gives
  Re s > 2/3, and leaves open whether such a weaker (M) can be proved without the Galois-cohomology bound. If it can, that would
  be a possibly much shorter proof of a fixed half-plane that beats 7/8.
* **T3 (the analytic route: improve 7/8).** The quasi-RH zero detector is built from Möbius-weighted Dirichlet polynomials and
  their mean values, which is the natural home of our Möbius tools. Moving its boundary from 7/8 is a classical-style problem.
* **T4 (Alpöge's early sign route).** Steps 3–6 of the announcement describe a different idea. One step proves W(1_S) ≥ 0 by a
  determinant. Another writes qN = M_k + R with the path quadric x₁x₂ + … + x_{k−1}x_k and iterated Parseval, which the
  announcement calls a sign-only proof of the Weil bound over function fields. The guide found no trace of this route in the Lean
  development. It is the one place where Weil positivity, and with it our `weil_window` tools, meets their work. First step:
  reconstruct the function-field version and test it on hyperelliptic curves over small primes.

## 7. Our checks

`rh_two_engines_check.py` (mpmath, numpy; 3 minutes, almost all of it spent computing 1000 zeros; writes
`data/two_engines_check.json`, with the printed output in `data/two_engines_check.txt`):

| Check | Result |
|---|---|
| A1. G(x) at the guide's points | G(10⁴) = 1.7493, G(10⁵) = 3.6715, G(10⁶) = 11.0404, G(2·10⁶) = −12.2678; the guide gives 1.749, 3.671, 11.040, −12.268. The explicit formula cut at the first 1000 zeros gives 1.7489, 3.6729, 11.0362, −12.2807, well inside the truncation bound (0.14 to 2.0). All four satisfy \|G − log 2π\| ≤ 0.0462√x |
| A1. Σ_ρ 1/(ρ(1−ρ)) | 0.044752262 over 1000 zeros, plus a tail of about 1.44·10⁻³, gives 0.046191995, against 2 + γ − log 4π = 0.046191418 |
| A2. Lemniscate numbers A_n = sl^{(n)}(0) | A_1, A_5, A_9, A_13, A_17 = 1, −12, 3024, −4390848, 21224560896, and A_n = 0 unless n ≡ 1 (mod 4). For the inert primes 3, 7, 11, 19, 23, 31 and n ≤ 201, v_p(A_n) ≥ np/(p²−1) − 1, with the largest excess over np/(p²−1) equal to 1.646 (at p = 23). The split primes 5, 13, 17, 29 divide no A_n, and 157 divides A_101, all as in the guide |
| A3. The table, q = 3, d = 23, N = 16, x = 1000, b = 10, a = 10⁴ | L′/L(1, χ₂₃) = −0.422120948, from digamma values and Stieltjes constants, matching partial sums to 2·10⁶; L(1, χ₂₃)√23/π = 3, the class number. P = 95461.616 and M = 95444.464. The four excesses are 17.152, 368.208, −129.255, −204.653, with mean 12.863 = 8.680 + 4.183: the distinguished part (δb/2)R_{q,d}(x) plus the large-scale cells. Every figure is the guide's, which confirms our reading of the averaging step |
| B1. Label ranks | Giving c = v leaves rank q^{m+1}; giving c = (v − b) mod q gives q^{m+2}; exact for (q, m) = (2,1), (2,2), (3,1), (3,2), (5,1) |
| B2. Digit power | q^m(v − b^m) ≡ q^m((v − b) mod q) (mod q^{m+1}) for every digit, q = 2, 3, 5, 7, m = q, q² |
| B3. Dwork's weight | For p = 2, 3, 5, 7, 11, 13 and j ≤ 400, ord_p [z^j] exp(π(z − z^p)) ≥ j(p−1)/p² holds with slack ≥ 0. On j ∈ [200, 400], min ord/j is 0.2539, 0.2243, 0.1620, 0.1229, 0.0835, 0.0715, against d_p = 0.2500, 0.2222, 0.1600, 0.1224, 0.0826, 0.0710. The ratio approaches d_p from above, so the weight d_p is sharp in this range |

## 8. Next

The two tracks continue as T1 for OpenAI's ℚ case and T4 then T2 for Alpöge–Claude. In each, the target is a short written
account in which every step is either proved here or cited to a published statement, with each conjectural step labelled.

## Sources

OpenAI Math Release preprints, github.com/openai/math: the ERH manuscript (11 Dec 2026), *Arithmetic tensor geometry* and
*Adelic comparison for tensors and Hodge filtrations* (11 Dec), *Euclidean geometry in the asymptotic spectrum of tensors*
(24 Nov), *The quasi-Riemann hypothesis* (30 Sep). L. Alpöge, announcement, alpo.ge/remark.pdf. *The Alpöge–Claude proof of the
Riemann hypothesis explained for the Riemann zeta function*, working draft of 21 Nov 2026, prepared for M. O. Rubinstein. W. D.
Banks, arXiv 2612.09198. B. Liu, arXiv 2611.38136. M. Planat, arXiv 2612.05457. M. Rubinstein's check pages,
mrubinst.github.io: grh-lean-verification, grh-lean-compact-check, sernau-erh-lean-check, openai-erh-lean-check. Stepanov,
Math. USSR-Izv. 3 (1969); Bombieri, Sém. Bourbaki 430 (1974); Dwork, Driebergen 1966; Strassen, J. Reine Angew. Math. 384 (1988).
