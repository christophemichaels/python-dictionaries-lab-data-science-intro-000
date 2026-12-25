# Arithmetic tensor geometry, and how close this program came

2026-12-25. On the request "look up arithmetic tensor geometry, how close were we to this". Every source is from
November–December 2026 and is listed in Section 9 with what was read. Script `rh_tensor_geometry_check.py`
(data `data/tensor_geometry_check.json`) runs the two checks of Section 4.5. Labels: **[source]** stated in the cited
manuscript; **[reported]** stated by a third party about a check; **[derived]** proved here; **[finite]** computed here
on a finite range. The manuscripts below were read in their introductions, outlines and main statements; their proofs
were not checked line by line here, and no Lean toolchain was run in this session.

## 1. The answer in brief

Close in target, criterion and bookkeeping; not close in mechanism.

* **Same ground.** The claimed proof of the Riemann hypothesis that uses arithmetic tensor geometry starts from an
  explicit-formula criterion of the same kind as ours, works on fixed-ratio windows under dilation, and keeps its books
  on the circle ℝ₊^*/q^ℤ, the Connes–Consani orbit we folded the Möbius potential onto in GLOBAL_CLOSURE.md.
* **Absent, and load-bearing.** Its engine is a congruence (Fermat's a^p ≡ a mod p at every counted prime, Frobenius
  at one auxiliary prime q for multiplicity), paid for by the product formula (gains at the primes cost size), with a
  rank-type tensor invariant standing in for "the auxiliary function is not zero". None of these four appears in our
  working notes.
* **The one place we touched it.** RH_ROUTES.md (2026-09-29), route 61, lists the Bombieri–Stepanov polynomial method
  at tier [C] with the blocker "it uses Frobenius, and there is no analogue of x ↦ x^q over ℤ". The manuscript's first
  move is exactly an arithmetic shadow of Frobenius. We named the route and set it aside on the obstruction it removes.

## 2. What arithmetic tensor geometry is

**Origin [source].** OpenAI's mathematics release (github.com/openai/math, manuscripts produced by an internal model,
described by the release as "raw research data"): *Euclidean geometry in the asymptotic spectrum of tensors*
(24 November 2026), then *Arithmetic tensor geometry* and *Adelic comparison for tensors and Hodge filtrations*
(11 December 2026). The release history says the Euclidean geometry of tensors "developed into a theory of arithmetic
tensor geometry that turned out to be useful for studying transcendence".

**Placed tensors and prices [source].** Each tensor factor sits at a point of a plane. A *tensor restriction* applies a
separate linear map at each point. *Spectral functionals* are points of Strassen's asymptotic spectrum of tensors:
monotone under restriction, multiplicative under tensor products, additive on direct sums. A *geometric tensor
functional* H is in addition homogeneous of degree one under dilation of the placement. Their values on shared indices
are fixed by the geometry: a d-valued index shared by the points of I costs Δ(I) log d, where Δ(I) is half the
perimeter of the convex hull of I (its normalized mean width). A wire, an index on two points, costs distance × log d,
so for a matrix with its indices a unit apart H = log rank. Sharing one bit among the corners of a unit equilateral
triangle costs 3/2, not the 2 of a spanning tree.

**The arithmetic step [source].** Prices are made stable under two simultaneous errors, one archimedean and one 2-adic.
For a product of shared indices Y = Z + G + L, with Z dyadic (b fractional bits), G ≡ 0 mod 2^q entrywise and L small
in Frobenius norm,

    (1 − α − β)(𝒫(Y) − 𝒫(Z)) ≤ (α + β) diam(S) log D_Y + Δ(S) log 3,   α = log(1 + 3‖L‖/‖Y‖),  β = b/(b + q),

so asymptotically no approximation of Y^{⊗n} saves price: sharing n bits on the triangle needs 3n/2 − o(n) bits of wire
in some summand. The companion *adelic comparison* extends the product formula to tensors: local functionals 𝒫 at each
finite place v with 𝒫(T) ≤ H(T) + λ log F_v(T), and

    0 ≤ Σ_{v finite} n_v (B_v(T) − H(T)) + λ Σ_{v | ∞} n_v log F_v(T),

which for a nonzero integer reduces to Σ_p v_p(n) log p ≤ log |n|. Read together this is a Liouville inequality for
tensors: a tensor cannot be both small at the infinite places and highly divisible at the finite ones without paying
in price. That is what the field-trace arguments for transcendence, heights, abc and Beal use.

## 3. How it is used in the claimed proof of the Riemann hypothesis

*The extended Riemann hypothesis for Dedekind zeta functions* (OpenAI, 11 December 2026) states that every zero of every
ζ_K in 0 < Re s < 1 has real part 1/2, the case K = ℚ being RH [source]. Its outline:

1. **Model: Stepanov's method in Bombieri's form** for curves over 𝔽_Q. An auxiliary function vanishing to order r at
   the N rational points with pole degree D gives rN ≤ D; Frobenius enters twice, once as v(P)^Q = v(P) on the points
   and once to make the auxiliary function an r-th power [source].
2. **Arithmetic analogue.** A nonzero integer n with p^r | n for all p ≤ M and log |n| ≤ D gives r Σ_{p≤M} log p ≤ D,
   by the product formula [source].
3. **One determinant for all primes.** In the Vandermonde determinant det(y_i^j), replacing Y^{kp+s} by Y^s(Y^p − Y)^k is
   unipotent, and by Fermat p^k then divides column j, for every prime at once. Bounding |n| once gives
   Σ_{p≤M} Σ_{j≤M} ⌊j/p⌋ log p ≤ log |n| ≤ binom(M+1, 2) log H, which is Mertens' bound: the multiplicity-one case [source;
   checked in Section 4.5].
4. **Criterion.** An off-line zero is equivalent to a persistent excess of a Frobenius-class weighted prime sum
   S_C(X, s; E) = Σ_{sp/X∈E} d_p log p F_C(Frob_p), d_p = (p−1)/p², over a band E of logarithmic measure b, at least
   b/d + m^{−1+ξ} uniformly for s in an interval of dilations, with m ≍ X^{1/2−δ} and ξ = δ/1000; under RH the excess
   is O(X^{−1/2} m^ξ). The bands are built from fundamental domains L for multiplication by q^ℤ, |L|_log = log q,
   chosen by Gaussian smoothing of the explicit formula so that the dominant conjugate pair of zeros contributes with a
   positive sign [source].
5. **Multiplicity and non-vanishing.** m = q^u is a power of an auxiliary prime q, so b^m ≡ b mod q (the "shadow of
   Frobenius at q") supplies the m-th powers; A = ⌊√log m⌋ extra base-q digits play the role of the extra degree. The
   analogue of "the auxiliary function is not zero" is an *increase in a rank-type tensor functional* when exact values
   are copied, measured with the geometric functional H and its reduction J at q. Placing indices in the plane is what
   distinguishes having two summands together from having them separately [source].
6. **Two bounds.** If the excess holds, every admissible family has excess per output e(T) ≤ o(1) (arithmetic bound,
   through Fermat at the counted primes and the tensor product formula). A geometric construction gives one admissible
   family with e(T) ≥ (Δ log q/100) A − o(A), Δ = ½ ∫_2^3 dt/(1+t²)^{3/2} > 0. Letting A → ∞ contradicts the excess
   [source].

The multiplicity lives at the square-root scale, m ≍ X^{1/2−δ}, as in Bombieri's r = √Q. Levent Alpöge's announcement
of a separate proof with Claude (November 2026) describes a different multiplicity mechanism, chains of theta lifts of
length √X, and also calls the argument "a descendant of Stepanov's"; its timeline lists "W(1_S) ≥ 0 via a determinant,
interpret as Stepanov with multiplicity one again; bootstrap!!" [source: alpo.ge/remark.pdf]. The description of the
Alpöge–Anonymous–Claude Lean files hosted by M. Rubinstein says all forty-one theorems rest on one construction whose
basic rule is Σ_{p∈S} k_p log p ≤ log |z|, "gains at the primes are paid for by size", with Weil's proof for curves
becoming a one-sided inequality for sums over prime powers [reported]. Two independent claimed proofs therefore share
the Stepanov–Bombieri skeleton and the product formula, and differ in how they buy multiplicity.

## 4. How close this program came

### 4.1 Same ground

| Ingredient of the claimed proof | Where it is in this repository | How it compares |
|---|---|---|
| An explicit-formula criterion equivalent to an off-line zero (step 4) | THE_FIELD.md §7: R(N) = O(N^ε) ⟺ RH; damped energies; H_record; the odd-sector Weil floor λ(a) (weil_window.tex); PROGRAM.md names this "the equivalence family" | Same kind of equivalence. Ours are quadratic (energies, Weil forms); theirs is linear and robust under a whole interval of dilations, which is what feeds the construction. Section 4.5 makes the link exact. |
| Fixed-ratio windows and dilations | CUBE_MOVES.md: Δ₆R(N) = R(N) − R(⌊N/6⌋); mobius_residue_experiment, Section 9B: windows [X, 6X] of the prime discrepancy | Same scale geometry. We measured energies on the windows; they require a signed excess that persists under dilation. |
| The circle ℝ₊^*/q^ℤ | GLOBAL_CLOSURE.md, Theorem 2: the fold Σ_k V_N(p^k x) onto C_p = ℝ₊^*/p^ℤ | Same object. We summed over the orbit and found that it carries a degree ledger and no energy. They choose one representative per orbit point, weighted by the zero's oscillation, and the period log q matches the size of one base-q digit. |
| A product over all primes in one object | THE_HORIZON_MAP.md: Ψ = ⊗_p (\|0⟩ − p^{−1}\|1⟩)/√(1+p^{−2}); the complete prime packets; "one projection for all division-by-six moves" (CUBE_MOVES.md) | Same ambition, one object for every prime. Ours is a Hilbert-space state with a quadratic energy; theirs is one integer determinant that every small prime divides. |
| Archimedean size and 2-adic structure side by side | mobius_residue_experiment: the residue register n mod 2^r beside the Green metric, Q_{N,r} = Σ_{m≡n (2^r)} a(m)a(n)/max(m,n) | The closest formal rhyme. Our register reads the low binary digits of the *index* as a bookkeeping lift; their two-error bound concerns errors in the *values* divisible by 2^q. No product formula connects our two structures. |
| A shared index realizing a kernel | mobius_residue_experiment: ⟨g_m\|g_n⟩ = 1/max(m,n) through the feature index k; the cumulative form Σ_k A(k)²/(k(k+1)) | A factorization through a shared index, never priced. The rank-type measure that ATG puts on such indices does not appear. |

### 4.2 Adjacent, but pointed the other way

* **Weil positivity.** weil_window.tex studies the floor λ(a) of the odd-sector Weil form over *all* test functions of
  support [−a, a], whose positivity for every a is RH. Alpöge's step reads positivity for *particular* test functions,
  certified by a determinant, as Stepanov with multiplicity one, and then raises the multiplicity. We studied the
  infimum, which is the whole problem; the claimed proofs prove special cases and amplify them.
* **Energy against excess.** Our window energy P(X) = X^{−2} ∫_X^{6X} (ψ − t)² is the quadratic functional of the same
  window function whose linear functional is their prime excess (Section 4.5). The quadratic version cannot be
  amplified by multiplicity; the linear one can, because counting each prime m times multiplies a linear excess by m.
* **Tensor products.** Ours are tensor products of Hilbert spaces. Energies on them are neither monotone under local
  maps nor multiplicative: the complete packets {2}, {3}, {2, 3} have Green energies 1/2, 2/3, 2/3, and 1/2 · 2/3 ≠ 2/3.
  ATG's functionals are multiplicative under ⊗ and monotone under restriction by definition.

### 4.3 Absent, and load-bearing

| Ingredient | Role in the claimed proof | In this repository |
|---|---|---|
| Fermat's congruence a^p ≡ a (mod p) | makes one determinant divisible by every counted prime | absent (no occurrence of Fermat, of the little theorem, or of x^p in any working note) |
| Frobenius at an auxiliary prime | supplies multiplicity m = q^u through b^m ≡ b (mod q) | absent; ruled out explicitly in route 61 |
| The product formula as an inequality | converts divisibility into a lower bound for size (log \|n\| ≥ Σ v_p(n) log p), and its tensor form | absent from the working notes; route 88 lists the Freund–Witten product formula as speculative [C] |
| Multiplicity | counts each prime m ≍ √X times so that a small excess becomes a contradiction | absent; no amplification mechanism in any note |
| Rank-type monotone invariants | asymptotic spectrum points, priced by convex-hull geometry, stable under archimedean and 2-adic errors | absent (no Strassen, asymptotic spectrum, tensor rank or border rank) |
| An auxiliary object | the Vandermonde determinant, then placed tensors with digits | absent; every object we built was an exact reformulation of R(N) or of the Weil form |

### 4.4 The route we listed and set aside

RH_ROUTES.md (2026-09-29) passed every route through seven filters. The Bombieri–Stepanov method would have passed the
Euler-product filter (it uses Fermat at each prime, so it uses the arithmetic of ℤ and not only positions of prime
powers) and the function-field filter (it *is* the function-field proof). We placed it in tier [C] for one reason, the
missing Frobenius. The claimed proof's answer is that Frobenius over ℤ splits into two shadows: Fermat at every counted
prime, which gives vanishing, and Frobenius at one auxiliary prime q, which gives multiplicity, with tensor geometry
keeping the auxiliary object "nonzero" across the digit bookkeeping. The equivalence filter (filter 6) in the same file
warned that restating RH is progress only with a proved partial case; every reduction in our later notes (SUBPOWER_CLOSURE,
HORIZON_ROUND_TRIP, BOUNDARY_CARRY, COLORS_AND_DESCENT, PARITY_DECAY, CUBE_MOVES, GLOBAL_CLOSURE, BALL_SHAPE) stayed
inside the equivalence family, and the claimed proofs leave it at their first step by importing a congruence.

Dates, for the record: our route list, 29 September; OpenAI's quasi-RH (zero-free Re s > 7/8, by cubic theta series and a
sextic large sieve, a different method), 30 September; Alpöge's timeline entry "Stepanov determinant", 6 October, the
day of our GLOBAL_CLOSURE fold onto C_p; OpenAI's ERH manuscript, 11 December.

### 4.5 Two exact checks

`rh_tensor_geometry_check.py`, about 3 s.

**(1) One determinant for all primes [finite].** For y = 0, …, M the determinant is n = Π_{k≤M} k!, and the three
quantities of step 3 satisfy L ≤ log n ≤ U at every tested M, with the valuation inequality v_p(n) ≥ Σ_j ⌊j/p⌋ checked
exactly for every prime when M ≤ 1000:

| M | L = Σ_p Σ_j ⌊j/p⌋ log p | log n | U = binom(M+1,2) log M | implied bound on Σ_{p≤M} (log p)/p | actual |
|---|---|---|---|---|---|
| 10 | 52.86 | 64.07 | 126.64 | 3.275 | 1.313 |
| 1000 | 2.370·10⁶ | 2.711·10⁶ | 3.457·10⁶ | 8.818 | 5.610 |
| 100000 | 4.632·10¹⁰ | 5.007·10¹⁰ | 5.757·10¹⁰ | 13.507 | 10.184 |

The implied bound is log M + (M/d)θ(M), within a bounded distance of log M + E (E = −1.3326, Mertens' constant). This is
the multiplicity-one inequality; raising n to a power multiplies both sides by the same factor and gains nothing, which
is why the multiplicity has to come from elsewhere.

**(2) Their criterion against our window energy [derived, then finite].** With e(t) = ψ(t) − t right-continuous,
integration by parts gives the exact identity

    Σ_{X<n≤6X} Λ(n)/n − log 6 = e(6X)/(6X) − e(X)/X + ∫_X^{6X} e(t) t^{−2} dt,

and Cauchy–Schwarz gives |∫_X^{6X} e t^{−2} dt| ≤ c₆ √P(X) X^{−1/2}, c₆ = √((1 − 6^{−3})/3) = 0.5760. So the window
energy P(X) of mobius_residue_experiment Section 9B controls the integral part of their linear excess at exactly the
scale X^{−1/2} that separates RH from an off-line zero. For X = 2³, …, 2²²: the identity holds to 6.6·10⁻¹³; the
Cauchy–Schwarz ratio is at most 0.547; P(X) lies between 0.57 and 2.93; and their sum over E = (1, 6] at s = 1 sits below
log 6, with X^{1/2}(S − log 6) between −1.218 and −0.349 (primes only with weight d_p, so the prime squares contribute a
deficit of order 0.59 X^{−1/2}). Their decisive threshold m^{−1+ξ} ≍ X^{−1/2+δ+O(ξ)} lies a power above this scale, so
no finite computation of either quantity decides the criterion. The two programs measured the same window function; the
claimed proof's step is to amplify the linear functional, which the quadratic one does not allow.

## 5. Status of the claims

* **Lean statement [source, read here].** The comparator statement for classical RH is
  `theorem riemannHypothesis : RiemannHypothesis`, using Mathlib's existing definition
  (∀ s, riemannZeta s = 0 → (¬∃ n, s = −2(n+1)) → s ≠ 1 → s.re = 1/2), with permitted axioms propext, Quot.sound and
  Classical.choice (`lean/ComparatorChallenges/ExtendedRiemannHypothesis.lean` and `.json`). For classical RH the
  question whether the formal statement matches the conjecture therefore reduces to Mathlib's definitions.
* **Replays [reported].** M. Rubinstein's page reports independent checks, on his group's hardware, of Statement 1
  (RH, GRH, ERH) in L. Sernau's edition of the Alpöge files: standard axioms only, `lake comparator --paranoid`, six
  kernels; it lists earlier checks of the Alpöge–Claude RH/GRH proof and of OpenAI's ERH proof. The Wikipedia article on
  arithmetic tensor geometry reports that A. Sutherland replayed OpenAI's formalizations for abc, Schanuel and ERH, and
  notes his caution that the checks do not establish whether the formal statements match the preprints' claims.
* **Human review [reported].** No peer review has concluded; the release calls its manuscripts raw research data, and
  three manuscripts of the release were withdrawn in October for a sign error in an unrelated family.
* **Not done here.** No Lean build or kernel check was run in this session, and the manuscripts' proofs were not
  checked line by line.

## 6. The circle and the stones in this light

Our circle-and-stones idea has two layers in this repository, and the claimed proofs bear on them differently.

**The logical layer** (RH_GODEL_THEOREM.tex, RESEARCH_GODEL_NOTE.tex). Stones are the instances of RH, each a finite
computation provable in Robinson arithmetic; the circle is RH itself, a Π⁰₁ sentence.
* **Unaffected, because they are theorems that do not depend on whether RH is true:** adding every true Σ⁰₁ fact to a
  theory proves nothing new, Th(T + V) = Th(T); a counterexample would be a stone with an explicit witness;
  PA ⊢ ρ ↔ Con(RA + ρ); the trichotomy; the Löb corollary. Both claimed proofs are consistent with them: neither
  accumulates instances, and both are uniform arguments over all scales.
* **Borne out in spirit:** the informal statement that a proof needs "a framework capable of explaining why the entire
  pattern holds". Both proofs are such frameworks (Stepanov–Bombieri over ℤ, with tensor prices or with theta lifts).
* **Refuted if the proofs are correct:** the Michaels Conjecture, that no proof lies within set theory, and its
  consequences (independence of ZFC; the equivalence family, including subpower Möbius energy, unprovable in ZFC). The
  trichotomy would land in its first case. The formal proofs use only propext, Quot.sound and Classical.choice. One
  technical gap remains: Lean's foundation, with its universe hierarchy, is somewhat stronger than ZFC, and a Π⁰₁
  sentence can in principle need such strength. For arguments of this kind nobody expects it to matter, and the written
  proofs are ordinary mathematics.
* **Open, and now concrete:** whether the arguments run inside Peano arithmetic. If they do, the theorem of
  RH_GODEL_THEOREM.tex that assumes PA ⊬ ρ is vacuous; if they do not, that theorem says exactly what the principle beyond
  PA must look like (unprovable in PA, not equivalent to any Σ⁰₁ sentence, proving Con(RA + ρ)).

**The mathematical layer** (THE_HORN.md, THE_OTHER_END.md, FUNCTION_FIELD_CONE.md, atlas_potential_set.tex). Stones are
the prime powers at log n on the prime line; rings are the zeros; the cone closes over a curve at half-width a = g log q
and never over ℤ; the potential sets satisfy ∩_a 𝒫(a) = {ν_ζ} exactly under RH.
* **Valid and consistent with the proofs:** the potential-set proposition says no finite support decides RH. Neither
  proof uses one window: both run over every scale X → ∞, with multiplicity growing like √X. In THE_OTHER_END.md's terms
  they run the forward direction (an off-line zero forces a persistent excess on the stones, Section 3, step 4) and then
  show that the stones cannot carry that excess.
* **The circle survives as bookkeeping:** their bands are fundamental domains of ℝ₊^*/q^ℤ, one turn per base-q digit.
  The horn of rings, the zeros drawn as circles, plays no role in either proof.
* **Where the picture stops:** it records the stones' positions and weights, log n and Λ(n). Our own Beurling filter
  (RH_ROUTES.md, filter 2) says that data alone cannot prove RH, since Beurling generalized primes share it while the
  analogue of RH fails for them. The claimed proofs take their decisive input from what the picture leaves out, namely how
  each stone acts on the integers: Fermat's congruence a^p ≡ a (mod p), base-q digits with Frobenius at q, Frobenius
  classes in Galois groups, determinants of actual integers, and the product formula that makes divisibility cost size.
  In the coda's terms, the border was not crossed by placing more stones. It was crossed by a law that every stone obeys
  and that the picture never wrote down.

## 7. Their Lean proof, replayed on this machine

On 2026-12-25 we compiled and checked OpenAI's Lean proof of RH here; the kit is `lean_replay/` (README, script,
closure list, check file, outputs). The proof is theirs; the check is ours.

| Check | Result |
|---|---|
| Release commit | openai/math `25d68c071b4859f800ddbe07a3d51f37830104d2` |
| Toolchain and library | Lean v4.34.1; Mathlib `d13f23b7` as their manifest pins, from Mathlib's prebuilt cache |
| What the proof needs | the import closure of `OAI.NumberTheory.ExtendedRiemannHypothesis.FormalConjectures`: 1082 modules, about 200,000 lines, importing only Lean and Mathlib |
| Static scan | no sorry, admit, axiom, native_decide, implemented_by, extern, unsafe, ofReduceBool, run_cmd, initialize, #eval, IO.Process, IO.FS, addDecl, csimp or skipKernelTC in any of the 1082 files |
| Build | 1082 of 1082 modules, 0 errors, 17 min 37 s on 4 cores; the kernel checks every declaration as it is added |
| Statement | `theorem our_check_RH : RiemannHypothesis := OAI.NumberTheory.ExtendedRiemannHypothesis.riemannHypothesis` compiles, so their theorem has exactly the type of Mathlib's own `RiemannHypothesis` |
| Axioms | RH, GRH and ERH each depend only on propext, Classical.choice, Quot.sound |
| Kernel replay of everything imported, from scratch | `leanchecker --fresh` on the RH module re-added every declaration of the module and of all its imports, Mathlib included, through Lean's kernel: exit status 0, 34 min 24 s |

This is a formal fact about Lean, Mathlib and the three standard axioms: they accept a proof of Mathlib's statement of
RH. It relies on Lean's kernel and on Mathlib's definition of `riemannZeta`, and says nothing about whether anyone
understands the argument.

## 8. Where analysis sits in the two proofs

* **In OpenAI's proof, analysis is the criterion and little else.** By size of the LaTeX source, the section that turns an
  off-line zero into a persistent prime excess (explicit formula, Gaussian smoothing, Chebotarev) is about 5% of the
  manuscript. The tensor functionals and product formula, the multiplicity at the auxiliary prime and the digit
  construction are the other 95%.
* **Analysis was never the obstacle.** The criterion is the kind of equivalence our program also had in many forms. What
  neither analysis of the primes' positions nor our Green energy can supply is the decisive inequality: our own Beurling
  filter shows that any argument using only the primes' positions and weights would also prove statements that are false
  for Beurling's generalized primes. The Möbius Green energy is such an argument's raw material, so by itself it cannot
  carry the decisive step.
* **The analytic route exists, and it is automorphic.** Alpöge's proof with Claude is the analytic one: theta lifts, the
  Weil explicit formula, trace formulas. Its analysis brings in the additive structure of ℤ through quadratic forms and
  theta functions, which the multiplicative analysis of our program never had. Its base step, positivity of the Weil
  functional on particular test functions proved by a determinant and read as Stepanov with multiplicity one, is the one
  place where our Weil-window tools meet a working proof.

## 9. Sources

Read directly (raw files or pages fetched in this session):
OpenAI mathematics release, README, CONTENTS (families 003, 379, 382–385), history, and `lean/docs/003.md`, `382.md`,
`384.md`, `385.md`, `lean/formalization.yaml` — https://github.com/openai/math;
*Arithmetic tensor geometry* (11 Dec 2026), LaTeX source: introduction, Theorem 1.1, Corollary 1.2 —
https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf;
*The extended Riemann hypothesis for Dedekind zeta functions* (11 Dec 2026), LaTeX source: introduction, outline, the
criterion (one interval of dilations), the prime-excess lemma, regular data, the adelic comparison theorem, the
arithmetic bound, the geometric construction, admissibility —
https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf;
*The quasi-Riemann hypothesis: a zero-free half-plane Re s > 7/8* (30 Sep 2026), PDF: abstract, contents, introduction —
https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf;
Lean comparator statement `lean/ComparatorChallenges/ExtendedRiemannHypothesis.lean` and its configuration;
L. Alpöge, announcement of work with Claude on RH and GRH (November 2026) — https://alpo.ge/remark.pdf;
M. Rubinstein, description and checks of the Alpöge–Anonymous–Claude Lean files —
https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/;
P. Feng, *Arithmetic tensor geometry and the cost of sharing information*, arXiv:2612.21913 (abstract page);
B. Liu, *On the extended Riemann hypothesis for totally real and CM fields*, arXiv:2612.00545 (abstract page).
Read through a fetch summary: https://en.wikipedia.org/wiki/Arithmetic_tensor_geometry (oldid 1393276331);
https://seoulinside.substack.com/p/what-is-arithmetic-tensor-geometry (17 Dec 2026).
