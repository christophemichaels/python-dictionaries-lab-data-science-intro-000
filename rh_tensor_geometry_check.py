"""Two exact checks for ARITHMETIC_TENSOR_GEOMETRY.md.

(1) The one-determinant toy model of the ERH manuscript (OpenAI, 11 Dec 2026, Section 2.1): the Vandermonde
    determinant n = prod_{0<=i<j<=M} (j - i) = prod_{k<=M} k!. By Fermat's congruence, column j of det(y_i^j)
    becomes divisible by p^floor(j/p) after a unipotent change of basis, for every prime p at once, so
        L(M) = sum_{p<=M} sum_{j<=M} floor(j/p) log p  <=  log n  <=  binom(M+1,2) log M = U(M).
    Dividing by binom(M+1,2) gives Mertens' upper bound sum_{p<=M} (log p)/p <= log M + O(1).
    This is the multiplicity-one case; the check is exact (integer valuations) plus float logs.
(2) Their window criterion against our window energy (mobius_residue_experiment, Section 9B, ratio a = 6).
    With e(t) = psi(t) - t (right-continuous), the prime-power window excess is a linear functional of e:
        sum_{X<n<=6X} Lambda(n)/n - log 6 = e(6X)/(6X) - e(X)/X + int_X^{6X} e(t)/t^2 dt,
    and Cauchy-Schwarz bounds the integral by c6 sqrt(P(X)) X^(-1/2), c6 = sqrt((1 - 6^-3)/3), where
    P(X) = X^-2 int_X^{6X} e^2 is our window energy. Their sum S(X) = sum_{X<p<=6X} d_p log p, d_p = (p-1)/p^2
    (primes only), is compared with log 6 at the scale X^(-1/2).
Usage: python3 rh_tensor_geometry_check.py   (writes data/tensor_geometry_check.json; about 20 s)"""
import math, json
import numpy as np

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for p in range(2, int(n**0.5) + 1):
        if s[p]: s[p*p::p] = False
    return np.nonzero(s)[0]

out = {}
# ---------------------------------------------------------------- (1) one determinant for all primes
print("== (1) one Vandermonde determinant for all primes: L(M) <= log n <= U(M) ==")
rows1 = []
MERTENS_E = -1.332582275733220881765828776071027748838                      # sum_{p<=x} log p/p = log x + E + o(1)
for M in (10, 100, 1000, 10000, 100000):
    P = primes_upto(M); d = M*(M + 1)//2
    j = np.arange(1, M + 1)
    logn = float(np.sum((M + 1 - j)*np.log(j)))                              # log prod_{k<=M} k! = sum_j (M+1-j) log j
    c = np.array([int(np.sum(j//p)) for p in P])                            # sum_{j<=M} floor(j/p)
    L = float(np.sum(c*np.log(P))); U = d*math.log(M)
    # exact valuation check v_p(n) = sum_j (M+1-j) v_p(j) >= sum_j floor(j/p)  (spot-check every prime for M <= 1000)
    ok_val = True
    if M <= 1000:
        for p, cp in zip(P, c):
            v = 0; q = int(p)
            while q <= M:
                v += int(np.sum((M + 1 - j)[j % q == 0])); q *= int(p)
            ok_val &= (v >= cp)
    mert = float(np.sum(np.log(P)/P)); bound = math.log(M) + float(np.sum(np.log(P)))*M/d   # c_p/d >= 1/p - M/d
    rows1.append(dict(M=M, L=L, log_n=logn, U=U, L_le_logn=bool(L <= logn), logn_le_U=bool(logn <= U), valuations_ok=bool(ok_val),
                      L_over_d=L/d, log_M=math.log(M), mertens_sum=mert, implied_upper=bound, mertens_true=math.log(M) + MERTENS_E))
    print(f"   M = {M:6d}: L = {L:.6e} <= log n = {logn:.6e} <= U = {U:.6e} ({L <= logn <= U}); valuations {'checked' if M <= 1000 else 'n/a'} {ok_val};"
          f" sum (log p)/p = {mert:.4f} <= log M + (M/d) theta(M) = {bound:.4f} (log M + E = {math.log(M) + MERTENS_E:.4f})")
out['one_determinant'] = rows1
# ---------------------------------------------------------------- (2) window criterion vs window energy
print("== (2) window excess (their criterion, ratio 6) against window energy P(X) (our 9B) ==")
K = 22; Nmax = 6*2**K + 2
Pr = primes_upto(Nmax)
Lam = np.zeros(Nmax + 1)
for p in Pr:
    q = int(p); lp = math.log(p)
    if q*q > Nmax: break
    while q <= Nmax: Lam[q] = lp; q *= int(p)
big = Pr[Pr*Pr > Nmax]; Lam[big] = np.log(big)
psi = np.cumsum(Lam); n_ = np.arange(Nmax + 1, dtype=float); n_[0] = 1.0
LamOverN = np.cumsum(Lam/n_)
isprime = np.zeros(Nmax + 1, dtype=bool); isprime[Pr] = True
dS = np.where(isprime, (n_ - 1)/n_**2*np.log(np.maximum(n_, 1)), 0.0); Scum = np.cumsum(dS)
jumps_all = np.nonzero(Lam)[0]
c6 = math.sqrt((1 - 6.0**-3)/3)
rows2 = []
for k in range(3, K + 1):
    X = 2**k; Y = 6*X
    J = jumps_all[(jumps_all > X) & (jumps_all < Y)]
    b = np.concatenate([[X], J]).astype(float); cc = np.concatenate([J, [Y]]).astype(float); s = psi[b.astype(np.int64)]
    D = cc - b
    P = float(np.sum(D*((s - (b + cc)/2)**2 + D*D/12)))/(X*X)                  # our window energy, exact in the staircase weights
    I_lin = float(np.sum(s*(1/b - 1/cc) - np.log(cc/b)))                       # int_X^{6X} e(t)/t^2 dt, exact
    eX = psi[X] - X; eY = psi[Y] - Y; bnd = eY/Y - eX/X
    eps_L = float(LamOverN[Y] - LamOverN[X]) - math.log(6)                      # prime-power window excess
    eps_S = float(Scum[Y] - Scum[X]) - math.log(6)                              # their sum S(X; (1,6]) minus log 6
    ident = eps_L - (bnd + I_lin)
    cs = c6*math.sqrt(P)/math.sqrt(X)
    rows2.append(dict(X=X, P_window_energy=P, eps_primepowers=eps_L, eps_their_S=eps_S, boundary=bnd, integral=I_lin, identity_error=ident,
                      cs_bound=cs, cs_ratio=abs(I_lin)/cs, sqrtX_eps_S=math.sqrt(X)*eps_S, sqrtX_eps_L=math.sqrt(X)*eps_L))
    print(f"   X = 2^{k:2d}: P = {P:8.5f}  sqrtX*eps(their S) = {math.sqrt(X)*eps_S:+8.4f}  sqrtX*eps(Lambda) = {math.sqrt(X)*eps_L:+8.4f}"
          f"  = sqrtX*[boundary {math.sqrt(X)*bnd:+7.4f} + integral {math.sqrt(X)*I_lin:+7.4f}] (identity err {ident:.1e});  |integral| / (c6 sqrt(P/X)) = {abs(I_lin)/cs:.3f}")
out['window'] = rows2
print(f"   max identity error {max(abs(r['identity_error']) for r in rows2):.1e}; max CS ratio {max(r['cs_ratio'] for r in rows2):.3f} (<= 1 by Cauchy-Schwarz);"
      f" range of sqrtX*eps(their S) over X = 2^3..2^{K}: [{min(r['sqrtX_eps_S'] for r in rows2):+.3f}, {max(r['sqrtX_eps_S'] for r in rows2):+.3f}]")
json.dump(out, open('data/tensor_geometry_check.json', 'w'), indent=1)
print("wrote data/tensor_geometry_check.json")
