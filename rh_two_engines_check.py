"""Exact checks for TWO_ENGINES.md: the working parts of the two 2026 proofs of RH, specialised to zeta.

A. The Alpoge-Claude engine, as explained for zeta in the guide "The Alpoge-Claude proof of the Riemann hypothesis
   explained for the Riemann zeta function" (working draft, 21 Nov 2026, prepared for M. O. Rubinstein), Part I.
   A1. The statistic G(x) = sum_{n<=x} Lambda(n)(x/n - 1) - x log x + (1+gamma) x at the guide's four points, against the
       explicit formula G(x) = log 2pi + sum_rho x^rho/(rho(1-rho)) + O(x^-2) cut at K zeros, the envelope
       |G - log 2pi| <= 0.0462 sqrt(x) that holds when all zeros are on the line, and sum_rho 1/(rho(1-rho)) = 2 + gamma - log 4pi.
   A2. Divisibility at inert primes (guide I.3): the lemniscate numbers A_n = sl^(n)(0), sl'' = -2 sl^3, are integers;
       for inert p (p = 3 mod 4) v_p(A_n) >= n p/(p^2-1) - 1; split primes are not forced to divide.
   A3. The table that comes out (guide I.5, example (I.27)): q = 3, d = 23, N = 16, x = 1000, b = 10, a = 10^4. The
       divisibility side P, its main term M = a(log a - 1 - gamma + L'/L(1, chi_d) - <log w>), and the excess P - M for the four
       translates of the distinguished cell.
B. The OpenAI engine (The extended Riemann hypothesis for Dedekind zeta functions, 11 Dec 2026, Sections 1-2, K = Q).
   B1. The label ranks of their table (label-ranks): giving c = v leaves rank q^{m+1}; giving c = (v - b) mod q gives q^{m+2}.
   B2. The digit power: for m a power of q, b^m = b mod q, so q^m (v - b^m) = q^m ((v - b) mod q) mod q^{m+1}.
   B3. The weight d_p = (p-1)/p^2 of their prime sum: Dwork's splitting function exp(pi (z - z^p)), pi^(p-1) = -p, has
       ord_p of its z^j coefficient >= j (p-1)/p^2.
Usage: python3 rh_two_engines_check.py [K_zeros]   (needs mpmath, numpy; writes data/two_engines_check.json; about 3 min for 1000 zeros)"""
import sys, math, json, time
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp

K_ZEROS = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
EULER = 0.57721566490153286060651209008240243104215933593992
out = {}

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for p in range(2, int(n**0.5) + 1):
        if s[p]: s[p*p::p] = False
    return np.nonzero(s)[0]

def prime_powers(n):
    """list of (r, p, h) with r = p^h <= n"""
    res = []
    for p in sieve(n).tolist():
        r, h = p, 1
        while r <= n:
            res.append((r, p, h)); r *= p; h += 1
    return res

def vp(n, p):
    if n == 0: return math.inf
    n = abs(n); v = 0
    while n % p == 0: n //= p; v += 1
    return v

# ---------------------------------------------------------------- A1. the statistic G(x)
print("== A1. G(x) = sum Lambda(n)(x/n - 1) - x log x + (1+gamma) x  (Alpoge-Claude, zeta guide I.1) ==")
t0 = time.time()
XS = [10**4, 10**5, 10**6, 2*10**6]
GUIDE_G = {10**4: 1.749, 10**5: 3.671, 10**6: 11.040, 2*10**6: -12.268}
PP = prime_powers(max(XS))
mp.mp.dps = 20
zeros = [mp.zetazero(k) for k in range(1, K_ZEROS + 1)]
gam = [float(z.imag) for z in zeros]
T = gam[-1]
inv = math.fsum(2.0/(0.25 + g*g) for g in gam)                                 # sum over rho and conj of 1/(rho(1-rho))
tail = (math.log(T/(2*math.pi)) + 1)/(math.pi*T)                               # approx sum_{gamma > T} 2/gamma^2 (zeros on the line)
target = 2 + EULER - math.log(4*math.pi)
print(f"   sum_rho 1/(rho(1-rho)) over {K_ZEROS} zeros: {inv:.9f}, + tail ~{tail:.2e} = {inv + tail:.9f};  2 + gamma - log 4 pi = {target:.9f}")
rows = []
for x in XS:
    terms = [(math.log(p), r) for (r, p, h) in PP if r <= x]
    S = x*math.fsum(l/r for l, r in terms) - math.fsum(l for l, r in terms)      # S(x) = x sum Lambda(n)/n - psi(x)
    G = S - x*math.log(x) + (1 + EULER)*x
    L = math.log(x)
    zsum = math.fsum(2*math.sqrt(x)*math.cos(g*L)/(0.25 + g*g) for g in gam)   # zeros on the line: x^rho/(rho(1-rho)) + conj
    triv = -math.fsum(x**(-2*n)/(2*n*(2*n + 1)) for n in range(1, 6))
    Gef = math.log(2*math.pi) + zsum + triv
    env = target*math.sqrt(x)
    rows.append(dict(x=x, G=G, guide=GUIDE_G[x], explicit_K=Gef, tail_bound=math.sqrt(x)*tail, envelope=env,
                     within_envelope=bool(abs(G - math.log(2*math.pi)) <= env)))
    print(f"   x = {x:8d}: G = {G:10.4f} (guide {GUIDE_G[x]:8.3f});  log 2pi + sum over {K_ZEROS} zeros = {Gef:10.4f}"
          f" (tail <~ {math.sqrt(x)*tail:.3f});  |G - log 2pi| = {abs(G - math.log(2*math.pi)):7.3f} <= 0.0462 sqrt(x) = {env:6.2f}")
out['A1'] = dict(K=K_ZEROS, height=T, inv_sum=inv, inv_tail=tail, target=target, rows=rows)
print(f"   ({time.time() - t0:.1f} s)")

# ---------------------------------------------------------------- A2. lemniscate numbers and inert primes
print("== A2. lemniscate numbers A_n = sl^(n)(0): exponents at inert primes vs n p/(p^2-1)  (zeta guide I.3) ==")
t0 = time.time()
NMAX = 201
A = [0, 1]                                       # A_0, A_1
B = []                                           # B_m = (sl^2)^(m)(0)
binom = [[1]]
for n in range(1, NMAX + 1):
    row = [1]*(n + 1)
    for i in range(1, n): row[i] = binom[n - 1][i - 1] + binom[n - 1][i]
    binom.append(row)
for n in range(0, NMAX - 1):                     # A_{n+2} = -2 (sl^3)^(n)(0)
    m = n
    B.append(sum(binom[m][i]*A[i]*A[m - i] for i in range(m + 1)))
    C = sum(binom[n][j]*B[j]*A[n - j] for j in range(n + 1))
    A.append(-2*C)
listed = {1: 1, 5: -12, 9: 3024, 13: -4390848, 17: 21224560896}
ok_listed = all(A[k] == v for k, v in listed.items())
ok_zero = all(A[k] == 0 for k in range(NMAX + 1) if k % 4 != 1)
inert, split = [3, 7, 11, 19, 23, 31], [5, 13, 17, 29]
worst_low, worst_high = {}, {}
ok_inert = True
for p in inert:
    lo, hi = math.inf, -math.inf
    for n in range(1, NMAX + 1, 4):
        e = vp(A[n], p); f = n*p/(p*p - 1)
        ok_inert &= (e >= f - 1); lo = min(lo, e - f); hi = max(hi, e - f)
    worst_low[p], worst_high[p] = lo, hi
split_div = {p: [n for n in range(1, NMAX + 1, 4) if A[n] % p == 0] for p in split}
d157 = (A[101] % 157 == 0)
table = {n: {p: vp(A[n], p) for p in (3, 7, 11, 5, 13)} for n in (17, 49, 101, 201)}
print(f"   A_1, A_5, ..., A_17 as listed: {ok_listed};  A_n = 0 unless n = 1 mod 4: {ok_zero}")
print(f"   v_p(A_n) >= n p/(p^2-1) - 1 for inert p in {inert}, n <= {NMAX}: {ok_inert};  max excess over n p/(p^2-1): "
      + ", ".join(f"{p}: {worst_high[p]:.3f}" for p in inert))
print(f"   split primes {split} dividing some A_n (n <= {NMAX}): " + ", ".join(f"{p}: {split_div[p] or 'none'}" for p in split)
      + f";  157 | A_101: {d157}")
for n, v in table.items():
    print(f"   n = {n:3d}: v_3 = {v[3]:3d} (3n/8 = {3*n/8:6.1f}), v_7 = {v[7]:3d} (7n/48 = {7*n/48:5.1f}), v_11 = {v[11]:3d} (11n/120 = {11*n/120:5.1f}),"
          f" v_5 = {v[5]}, v_13 = {v[13]}")
out['A2'] = dict(nmax=NMAX, listed_ok=ok_listed, zero_pattern_ok=ok_zero, inert_bound_ok=ok_inert,
                 max_excess={str(p): worst_high[p] for p in inert}, min_excess={str(p): worst_low[p] for p in inert},
                 split_dividing={str(p): split_div[p] for p in split}, p157_divides_A101=d157,
                 table={str(n): {str(p): e for p, e in v.items()} for n, v in table.items()})
print(f"   ({time.time() - t0:.1f} s)")

# ---------------------------------------------------------------- A3. the table: P, M and the excess
print("== A3. the table (zeta guide I.5, (I.27)): q = 3, d = 23, N = 16, x = 1000, b = 10, a = 10^4 ==")
t0 = time.time()
q, d, Nmod, a, b = 3, 23, 16, 10**4, 10.0
def leg(r, m):
    r %= m
    if r == 0: return 0
    return 1 if pow(r, (m - 1)//2, m) == 1 else -1
cols = [1, 3, 5, 7]
def col(r):
    c = r % Nmod
    return min(c, Nmod - c)                      # r and -r identified
small = 0.05
mp.mp.dps = 30
# L(s, chi) = d^-s sum_a chi(a) zeta(s, a/d); with zeta(s, al) = 1/(s-1) - psi(al) - gamma_1(al)(s-1) + ... and sum_a chi(a) = 0:
#   L(1, chi) = -(1/d) sum_a chi(a) psi(a/d),   L'(1, chi) = -log d L(1, chi) - (1/d) sum_a chi(a) gamma_1(a/d)
def L_and_Lp_at_1(ch, f):
    """L(1, chi) and L'(1, chi) for a nonprincipal character ch(k) of modulus f"""
    L1 = -mp.fsum(ch(k)*mp.digamma(mp.mpf(k)/f) for k in range(1, f))/f
    L1p = -mp.log(f)*L1 - mp.fsum(ch(k)*mp.stieltjes(1, mp.mpf(k)/f) for k in range(1, f))/f
    return L1, L1p
L1, L1p = L_and_Lp_at_1(lambda k: leg(k, d), d)
Lp_over_L = float(L1p/L1)
Lq, Lqp = L_and_Lp_at_1(lambda k: leg(k, q), q)
Lqd, Lqdp = L_and_Lp_at_1(lambda k: leg(k, q)*leg(k, d), q*d)
LL_q, LL_qd = float(Lqp/Lq), float(Lqdp/Lqd)
h_check = float(L1*mp.sqrt(d)/mp.pi)                                           # class number h(-23) = 3
direct = -math.fsum(leg(n, d)*math.log(n)/n for n in range(2, 2*10**6))/math.fsum(leg(n, d)/n for n in range(1, 2*10**6))
print(f"   L(1, chi_23) sqrt(23)/pi = {h_check:.12f} (class number 3);  L'/L(1, chi_23) = {Lp_over_L:.9f}"
      f" (partial sums to 2e6: {direct:.6f})")
PPa = prime_powers(int(a/small) + 1)
def P_and_parts(u):
    """distinguished cell (row 1, column u) has weight b, the other 7 cells weight 0.05"""
    tot = []; dist = []
    for (r, p, h) in PPa:
        if p in (2, q): continue
        coef = (1 - leg(r, d))*math.log(p)
        if coef == 0: continue
        row = (1 + leg(r, q))//2
        w = b if (row == 1 and col(r) == u) else small
        val = coef*max(a/r - w, 0.0)
        if val > 0:
            tot.append(val)
            if w == b: dist.append(val)
    return math.fsum(tot), math.fsum(dist)
weights = [b] + [small]*7
mean_logw = math.fsum(math.log(w) for w in weights)/8
M = a*(math.log(a) - 1 - EULER + Lp_over_L - mean_logw)
Mdist = (a/8)*(math.log(a/b) - 1 - EULER + Lp_over_L)                          # main term of the distinguished cell alone
cells = {}
for u in cols:
    Pu, Pd = P_and_parts(u)
    cells[u] = dict(P=Pu, excess=Pu - M, dist_excess=Pd - Mdist, rest_excess=(Pu - Pd) - (M - Mdist))
ex = [cells[u]['excess'] for u in cols]
print(f"   L'/L(1, chi_23) = {Lp_over_L:.9f};  <log w> = {mean_logw:.6f};  M = {M:.3f}")
for u in cols:
    c = cells[u]
    print(f"   distinguished cell (1,[{u}]): P = {c['P']:.3f}, P - M = {c['excess']:9.3f}  (distinguished part {c['dist_excess']:9.3f},"
          f" large-scale cells {c['rest_excess']:7.3f})")
print(f"   mean excess over the four translates = {np.mean(ex):.3f};  its split: distinguished {np.mean([cells[u]['dist_excess'] for u in cols]):.3f},"
      f" large-scale {np.mean([cells[u]['rest_excess'] for u in cols]):.3f}")
# the guide's split (I.28)-(I.29): averaged over translates, the distinguished cells give (delta b/2) R_{q,d}(x), with
# R_{q,d} = G + G_chi_q - G_chi_d - G_chi_q chi_d, i.e. the main term of sum Lambda (1+chi_q)(1-chi_d)(x/r-1)_+ includes the
# constants -L'/L(1,chi_q) + L'/L(1,chi_q chi_d) besides those in M
xq = a/b; delta = 1/len(cols)
mean_dist_cell = float(np.mean([cells[u]['dist_excess'] for u in cols]))
guide_dist = mean_dist_cell - (delta*b/2)*xq*(-LL_q + LL_qd)
print(f"   L'/L(1, chi_3) = {LL_q:.9f}, L'/L(1, chi_3 chi_23) = {LL_qd:.9f};  guide-style split of the mean: distinguished"
      f" (delta b/2) R_q,d(x) = {guide_dist:.3f}, large-scale cells = {float(np.mean(ex)) - guide_dist:.3f}")
print("   guide: P = 95461.616, M = 95444.464, excesses 17.152, 368.21, -129.25, -204.65, mean 12.86 = 8.68 + 4.18")
out['A3'] = dict(Lp_over_L=Lp_over_L, Lp_over_L_chi_q=LL_q, Lp_over_L_chi_qd=LL_qd, M=M, cells={str(u): v for u, v in cells.items()},
                 mean_excess=float(np.mean(ex)), split_distinguished=guide_dist, split_large_scale=float(np.mean(ex)) - guide_dist)
print(f"   ({time.time() - t0:.1f} s)")

# ---------------------------------------------------------------- B1, B2. labels and the digit power
print("== B1. label ranks (OpenAI outline, table label-ranks): rows (u, v, b), u < q^m, v, b < q ==")
b1 = []
for qq, m in ((2, 1), (2, 2), (3, 1), (3, 2), (5, 1)):
    Q = qq**m
    rowsL = [(u, v, bb) for u in range(Q) for v in range(qq) for bb in range(qq)]
    r = {}
    for name, cf in (("c=v", lambda u, v, bb: v), ("c=(v-b)", lambda u, v, bb: (v - bb) % qq)):
        r[name] = (len({u for u, v, bb in rowsL}), len({(u, cf(u, v, bb)) for u, v, bb in rowsL}),
                   len({(u, cf(u, v, bb), u + Q*v) for u, v, bb in rowsL}))
    ok = r["c=v"] == (Q, Q*qq, Q*qq) and r["c=(v-b)"] == (Q, Q*qq, Q*qq*qq)
    b1.append(dict(q=qq, m=m, ranks=r, ok=ok))
    print(f"   q = {qq}, m = {m}: c = v gives ranks {r['c=v']};  c = (v-b) mod q gives {r['c=(v-b)']};  as stated: {ok}")
out['B1'] = b1
print("== B2. the digit power: m a power of q, b^m = b mod q, so q^m (v - b^m) = q^m ((v - b) mod q) mod q^{m+1} ==")
b2 = []
for qq in (2, 3, 5, 7):
    for m in (qq, qq*qq):
        Q = qq**m
        ok = all((Q*(v - bb**m)) % (Q*qq) == (Q*((v - bb) % qq)) % (Q*qq) for v in range(qq) for bb in range(qq))
        b2.append(dict(q=qq, m=m, ok=ok))
print("   " + ", ".join(f"q = {r['q']}, m = {r['m']}: {r['ok']}" for r in b2))
out['B2'] = b2

# ---------------------------------------------------------------- B3. Dwork's splitting function and d_p
print("== B3. Dwork: ord_p [z^j] exp(pi(z - z^p)) >= j (p-1)/p^2 = j d_p, pi^(p-1) = -p  (OpenAI outline, 'Multiplicity at a prime') ==")
t0 = time.time()
JMAX = 400
fact = [1]
for k in range(1, JMAX + 1): fact.append(fact[-1]*k)
b3 = []
for p in (2, 3, 5, 7, 11, 13):
    dp = Fr(p - 1, p*p)
    worst = None; ratios = []
    for j in range(1, JMAX + 1):
        rj = sum(Fr(1, p**bb*fact[j - p*bb]*fact[bb]) for bb in range(j//p + 1))      # [z^j] = pi^j r_j
        ordj = Fr(j, p - 1) + (vp(rj.numerator, p) - vp(rj.denominator, p))
        slack = ordj - j*dp
        if worst is None or slack < worst[0]: worst = (slack, j)
        ratios.append(float(ordj)/j)
    tail_min = min(ratios[JMAX//2:])
    b3.append(dict(p=p, d_p=float(dp), min_slack=float(worst[0]), at_j=worst[1], min_ratio_upper_half=tail_min, ok=bool(worst[0] >= 0)))
    print(f"   p = {p:2d}: min_j (ord - j d_p) = {float(worst[0]):7.4f} at j = {worst[1]:3d} (>= 0: {worst[0] >= 0});"
          f"  min ord/j over j in [{JMAX//2}, {JMAX}] = {tail_min:.5f} vs d_p = {float(dp):.5f}")
out['B3'] = b3
print(f"   ({time.time() - t0:.1f} s)")

json.dump(out, open('data/two_engines_check.json', 'w'), indent=1, default=float)
print("wrote data/two_engines_check.json")
