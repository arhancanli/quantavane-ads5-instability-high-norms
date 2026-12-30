# Certificate for Proposition 5.1 of the paper, statements (S1) to (S7). Ball arithmetic (python-flint, Arb), 600 bits.
# Coefficients G: Gauss-Legendre quadrature with balls (all integrands are polynomials of degree at most 459, so the rule is exact), compared with exact fractions.
# Every line "OK" or "FAILED" is a certified inequality; lines "info" are not used. The bounds are proved in Section 7 of the paper.
import os, sys, time
from operator import mul
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coefficients_a import *
from flint import arb, arb_mat, arb_poly, ctx
ctx.prec = 600
t0 = time.time(); allok = True; ITEMS = {}
def say(name, ok, txt=''):
    global allok
    allok = allok and bool(ok); key = name[:2] if name[0] == 'S' and name[1].isdigit() else 'bounds and tails'; ITEMS[key] = ITEMS.get(key, True) and bool(ok); print(('OK   ' if ok else 'FAILED ') + name, txt, '[%.0fs]' % (time.time() - t0), flush=True)
def up(x): return float(arb(x).abs_upper()) * (1 + 1e-12) + 1e-300
def ps(p, i): return p[i].str(6) if p else 'elimination stopped (pivot not separated from 0)'
UP = 1 + 1e-9
KAP = {}
def kap(n):
    if n not in KAP: KAP[n] = (1 / arb(hn(n))).sqrt()
    return KAP[n]
def kapcr(n): return (om(n) * (n+1)*(n+2)*(n+3)**2*(n+4)*(n+5) / 18.0) ** .5 * UP
# ---------- G by quadrature
NQ = 230; NODE = [arb.legendre_p_root(NQ, i, weight=True) for i in range(NQ)]
zq = [(1 + a)/2 for a, _ in NODE]; wq = [w/2 for _, w in NODE]; mw = [w*z/(2*(1 - z)**2) for w, z in zip(wq, zq)]; yq = [1 - 2*z for z in zq]
def dot(a, b): return sum(map(mul, a, b), arb(0))
JAC = {}
def jac(al, be, n):  # normalised Jacobi polynomial (value 1 at z=0) at the nodes
    L = JAC.setdefault((al, be), [[arb(1)]*NQ, [((al + 1) + (al + be + 2)*(y - 1)/2) for y in yq]])
    while len(L) <= n:
        m = len(L) - 1; s = 2*m + al + be; c0 = 2*(m + 1)*(m + al + be + 1)*s; c1 = (s + 1)*(s + 2)*s; c2 = (s + 1)*(al*al - be*be); c3 = 2*(m + al)*(m + be)*(s + 2)
        L.append([((c1*y + c2)*p - c3*q)/c0 for y, p, q in zip(yq, L[m], L[m - 1])])
    return [p/comb(n + al, al) for p in L[n]]
@lru_cache(None)
def ev(n): r = jac(3, 2, n); k = kap(n); return [k*z*(1 - z)**2*p for z, p in zip(zq, r)]
@lru_cache(None)
def eoz(n): return [e/z for e, z in zip(ev(n), zq)]
@lru_cache(None)
def Fv(n):  # e_n' = 2 s c F_n
    r = jac(3, 2, n); d = jac(4, 3, n - 1) if n else [arb(0)]*NQ; k = kap(n); q = arb(n*(n + 6))/4
    return [k*(1 - z)*((1 - 3*z)*p - z*(1 - z)*q*t) for z, p, t in zip(zq, r, d)]
@lru_cache(1500)
def pe(a, b): return [m*x*y for m, x, y in zip(mw, ev(a), ev(b))]
@lru_cache(1500)
def pF(a, b): return [4*m*z*(1 - z)*x*y for m, z, x, y in zip(mw, zq, Fv(a), Fv(b))]
@lru_cache(1500)
def sF(a, b): return [2*z*(1 - z)*x*y for z, x, y in zip(zq, Fv(a), ev(b))]
@lru_cache(None)
def g3(a, b, m): return dot(pe(a, b), eoz(m))
@lru_cache(300)
def lowp(j, k):
    u, v = (j, -1), (k, 1); w = KK(u, v); q = w.integral(); D = O*q(fmpq(1)) - q; Q = 2*exq(Y*Y*W(u, v), Z) + D; c = kap(j)*kap(k); Q, D = arb_poly(Q), arb_poly(D)
    return [c*Q(z) for z in zq], [4*c*D(z)/z for z in zq]
def Xq(u, su, v, sv, p, sp, q, sq):
    n_ = sp*om(p) + sq*om(q); a = pF(u, v); b_ = pe(u, v); s = su*sv*om(u)*om(v); c, d = sF(p, q), sF(q, p); f, g = sq*om(q), sp*om(p)
    return -sum(((x - s*y)*(f*r + g*t) for x, y, r, t in zip(a, b_, c, d)), arb(0))/n_
def XJq(a, b_, c, d, nu_):
    lo = max(abs(a - b_), abs(c - d)) - 2; hi = min(a + b_, c + d) + 2; s = arb(0)
    for m in range(max(0, lo), hi + 1): s += g3(a, b_, m)*g3(c, d, m)/(om(m)**2 - nu_**2)
    return -800*s
GC = {}
def G(n, j, k, l):
    a, b_ = tuple(sorted((n, j), reverse=True)), tuple(sorted((k, l), reverse=True)); key = (a, b_) if a >= b_ else (b_, a)
    if key in GC: return GC[key]
    (n, j), (l, k) = key; assert 2*(n + j) + 14 <= 2*NQ - 1
    if n == k: GC[key] = -arb(K(n, n, n, n))/(4*arb(om(n)**4*hn(n)**4).sqrt()); return GC[key]
    p = tuple(sorted((j, k))); Q, D4 = lowp(*p); wn, wj, wk, wl = om(n), om(j), om(k), om(l)
    r = 168*sum((x*y*z for x, y, z in zip(pe(n, l), ev(j), eoz(k))), arb(0))
    r += -sum(((x + wn*wl*y)*q for x, y, q in zip(pF(n, l), pe(n, l), Q)), arb(0))/2 - dot(pe(n, l), D4)
    r += Xq(n, -1, k, 1, j, -1, l, 1) + Xq(j, -1, l, 1, n, -1, k, 1) + Xq(n, -1, j, -1, k, 1, l, 1) + Xq(k, 1, l, 1, n, -1, j, -1)
    r += 2*XJq(n, l, j, k, wn - wl) + 2*XJq(n, k, j, l, wn - wk) + 2*XJq(n, j, k, l, wn + wj)
    GC[key] = -r/(4*arb(wn*wj*wk*wl).sqrt()); return GC[key]
# ---------- sup norms of polynomials on [0,1] (Ehlich-Zeller: N Chebyshev points, degree d: sup <= max / cos(pi d/2N))
NODES = {}
def nodes(N):
    if N not in NODES: NODES[N] = [(1 - (arb.pi() * (2*i+1) / (2*N)).cos()) / 2 for i in range(N)]
    return NODES[N]
def sup(p):
    if p == 0: return 0.0
    d = p.degree(); N = 64 * ((4*d + 8 + 63) // 64); q = arb_poly(p)
    m = max(up(q(x)) for x in nodes(N)); return m / up_low(d, N) * UP
def up_low(d, N): return float((arb.pi() * d / (2*N)).cos().abs_lower()) * (1 - 1e-12)
def cheb(p):  # upper bounds of |q_m|, p(z) = sum q_m T_m(1-2z)
    d = p.degree(); N = d + 1; q = arb_poly(p); v = [q(x) for x in nodes(N)]; out = []
    for m in range(d + 1):
        s = sum((v[i] * (arb.pi() * m * (2*i+1) / (2*N)).cos() for i in range(N)), arb(0)) * (2 if m else 1) / N; out.append(up(s))
    return out
def Apoly(n): return exq(dE(n), Y)
# ---------- table for low pairs (j,k), both = 0 mod 3, (j+k)/3 <= MT
MT = 12; TAB = {}
def tab(j, k):
    key = (min(j, k), max(j, k))
    if key in TAB: return TAB[key]
    j, k = key; u, v = (j, -1), (k, 1); kk = up(kap(j) * kap(k)); w = KK(u, v); q = w.integral(); D = O*q(fmpq(1)) - q
    hW = exq(Y*Y*W(u, v), Z); Q = 2*hW + D; hwz = exq(hW, Z)
    Qdd = (O*8 - 4*Z)*Q.derivative() + 4*Z*Y*Q.derivative().derivative()
    f = nu(u, v); g = fmpq_poly([0])
    for m, c in enumerate(J(j, k)):
        if c != 0: g += P(m) * (c / hn(m) / (om(m)**2 - f*f))
    TAB[key] = dict(ch=[x*kk*UP for x in cheb(Q)], hwz=sup(hwz)*kk, qdd=sup(Qdd)*kk, g1=sup(Y*Y*g)*kk, p=sup(Z*Y**4*P(j)*P(k))*kk, tt=sup(Y*Y*P(j))*sup(Y*Y*P(k))*kk)
    return TAB[key]
AVT = {}
def avt(j):  # non-negative polynomials (sc e_j')^2, (sc om e_j)^2, e_j'^2, om^2 e_j^2
    if j not in AVT:
        A = Apoly(j); p = P(j); kk = up(kap(j)**2); w2 = om(j)**2; out = []
        for f in (4*Z**2*Y**4*A*A, w2*Z**3*Y**5*p*p, 4*Z*Y**3*A*A, w2*Z**2*Y**4*p*p):
            fd = (O*8 - 4*Z)*f.derivative() + 4*Z*Y*f.derivative().derivative(); out.append(([x*kk*UP for x in cheb(f)], sup(fd)*kk))
        AVT[j] = out
    return AVT[j]
@lru_cache(None)
def avs(j, n):  # sqrt-sums of the averages against e_m^2, e_m'^2/om^2, m >= n
    r = []
    for ch, dd in avt(j):
        t = .5*dd/om(n)**2
        for m, c in enumerate(ch): t += c*(min(1.0, (1.0 if m == 0 else 0.0) + m*m*dlt(n - m)) if n >= m + 1 else 1.0)
        r.append(t**.5*UP)
    return r[0] + r[1], r[2] + r[3]
def Seff(j, k, n):
    a, b_ = avs(j, n), avs(k, n); return min(a[0]*b_[1], a[1]*b_[0])*UP
def dlt(n):  # bound for the norm of Y-Y0 on rows >= n
    if n < 1: return 9.0
    x = 25.0 / (2*n + 5)**2; return (2 * x/4 * (1 + x) + 5.0 / ((2*n + 5)*(2*n + 7))) * UP
@lru_cache(None)
def GBt(n, j, k, l):  # bound of |G|, high pair (n,l), low pair (j,k) in the table, n != k
    T = tab(j, k); s = abs(j - k); qe = 0.0; lo = min(n, l)
    for m, c in enumerate(T['ch']):
        base = (1.0 if m == 0 else .5) if m == s else 0.0
        qe += c * (min(1.0, base + m*m*dlt(lo - m)) if lo >= m + 1 else 1.0)
    wn, wl, wj, wk = om(n), om(l), om(j), om(k); O2 = float(wn*wl)
    X = (wn + wl)**2 / 4 * qe + 8*T['hwz'] + .25*T['qdd'] + 1600*T['g1'] + O2*Seff(j, k, lo)*(1.0/abs(n - k) + 2.0/(wn + wj)) + 168*T['p'] + 160*T['tt']
    return X / (4 * (O2 * wj * wk)**.5) * UP
# universal crude bound |G| <= CB*sqrt(om_n om_l)*b_j*b_k, b = om^7.5 (paper, Section 7); needs n != k, or all four equal
CB = 1.5e-9
def b(n): return float(om(n))**7.5
def GBc(n, j, k, l): return CB * (om(n)*om(l))**.5 * b(j) * b(k) * UP
@lru_cache(None)
def GB(n, j, k, l):
    if n == j == k == l and n <= 72: return up(G(n, n, n, n))*UP      # the crude bound is useless when all four are equal
    best = None
    for (a, c, d, e) in ((n, j, k, l), (n, j, l, k), (j, n, k, l), (j, n, l, k)):   # high (a,e), low (c,d)
        if a == d and not (n == j == k == l): continue
        r = GBc(a, c, d, e)
        if c % 3 == 0 and d % 3 == 0 and c + d <= 3*MT and a != d: r = min(r, GBt(a, c, d, e))
        best = r if best is None else min(best, r)
    return best
# checks: quadrature against exact fractions; bounds against values
TQ = ((9,0,3,6),(12,0,0,12),(21,0,3,18),(30,3,3,30),(24,6,9,21),(13,0,3,10),(20,3,0,23),(7,2,3,6),(16,3,6,13),(28,0,6,22),(33,0,0,33),(9,9,9,9),(4,4,4,4))
ex = [-arb(K(*q))/(4*arb(om(q[0])*om(q[1])*om(q[2])*om(q[3])*hn(q[0])*hn(q[1])*hn(q[2])*hn(q[3])).sqrt()) for q in TQ]
say('quadrature agrees with exact fractions of coefficients_a.py on 13 coefficients', all(up(G(*q) - e) < 1e-40 for q, e in zip(TQ, ex)))
TB = TQ + ((90,0,3,87),(100,3,3,100),(100,0,6,94),(100,6,3,103),(101,0,0,101),(100,0,3,97),(100,9,9,100))
rt = [(q, GB(*q)/up(G(*q))) for q in TB]
say('bounds of |G| hold on %d test cases' % len(TB), all(r >= 1 for _, r in rt), 'bound/value: ' + ' '.join('%s:%.1f' % (','.join(map(str, q)), r) for q, r in rt[11:]))
# self-test: known values
say('selftest: G_0000 = 88456/9009, v_00 = 593/128, 4G_3003 = 2G_0000 + 6 v_00 + 12.9508, one +++- coefficient zero', T(0,0) == fmpq(-88456,9009) and Va(0) == fmpq(593,128) and K4((6,-1),(0,1),(0,1),(0,1)) == 0 and abs(float((4*G(3,0,0,3) - 2*G(0,0,0,0) - 6*arb(fmpq(593,128))).mid()) - 12.9508) < 1e-4)
# ---------- stationary wave: unknown X = (lam, omg, A_6, A_9, ...), A_0 = 1, A_3 = r0 + d, |d| <= DEL
M0 = 24; C0 = [3*m for m in range(M0 + 1)]; eta = 0.8; DEL = arb('1e-7')
def wt_(m): return (1.0 + m)**8 * eta**(-m)
def trip():
    out = []
    for n in C0:
        for j in C0:
            for k in C0:
                l = n + j - k
                if 0 <= l <= C0[-1]: out.append((n, j, k, l))
    return out
TR = trip(); GT = [G(*q) for q in TR]
print('info exact coefficients class 0:', len(GC), '%.0fs' % (time.time() - t0), flush=True)
def Nl(A):
    s = {n: 0 * A[0] for n in C0}
    AA = {(j, k): A[j]*A[k] for j in C0 for k in C0}
    for (n, j, k, l), g in zip(TR, GT): s[n] = s[n] + (AA[j, k] * A[l]) * g
    return {n: 2 * s[n] for n in C0}
def DN(A):
    Mx = {}; Px = {}
    for (n, j, k, l), g in zip(TR, GT):
        Mx[n, l] = Mx.get((n, l), arb(0)) + 4*g*A[j]*A[k]; Px[n, j] = Px.get((n, j), arb(0)) + 2*g*A[k]*A[l]
    return Mx, Px
def DF(A, lam, omg):
    Mx, Px = DN(A); R = []
    for n in C0:
        row = [-A[n], -n*A[n]]
        for l in C0[2:]: row.append(Mx[n, l] + Px[n, l] - ((lam + n*omg) if n == l else 0))
        R.append(row)
    return arb_mat(R)
def mid(x): return arb(x).mid()
def solve0(r):
    A = {n: arb(0) for n in C0}; A[0] = arb(1); A[3] = r; lam = 2*G(0,0,0,0); omg = (4*G(3,0,0,3) - lam)/3
    for it in range(12):
        N = Nl(A); F = arb_mat([[mid(N[n] - (lam + n*omg)*A[n])] for n in C0]); Dm = DF(A, lam, omg)
        dx = arb_mat([[mid(Dm[a, c]) for c in range(M0 + 1)] for a in range(M0 + 1)]).solve(F)
        lam = mid(lam - dx[0, 0]); omg = mid(omg - dx[1, 0])
        for a, n in enumerate(C0[2:]): A[n] = mid(A[n] - dx[2 + a, 0])
        if max(up(dx[a, 0]) for a in range(M0 + 1)) < 1e-40: break
    return A, lam, omg
# ---------- ray rotation
VC = {}
def vv(j, k):
    key = (min(j, k), max(j, k))
    if key not in VC: j, k = key; VC[key] = arb(Vp(j, k)) / (2 * arb(om(j)*om(k)*hn(j)*hn(k)).sqrt())
    return VC[key]
def vcr(j, k):
    j, k = min(j, k), max(j, k); return kapcr(j) / om(j)**.5 * (4*(.0321*om(j)**2 + .0946*om(j))*om(k)**.5 + 2.48) * UP
EX = 20; EXP = 24; EXV = 12     # exact coefficients up to these index sums (in units of 3) for M, P, V
def fourier(A, atail=0.0):  # cos-coefficients of V_A: V = X_0 + sum_s 2 X_s cos(s phi) (s in units of 3), balls
    X = [arb(0)] * (M0 + 1)
    for s in range(M0 + 1):
        for m in range(M0 + 1 - s):
            j, k = 3*m, 3*(m + s); a = A[j]*A[k]
            X[s] = X[s] + (vv(j, k)*a if 2*m + s <= EXV else arb(0, up(a)*vcr(j, k)))
        X[s] = X[s] + arb(0, atail)
    return X
def rot(X, omg, atail=0.0):
    W0 = 2*X[0] - omg; x = {}
    for s in range(1, M0 + 1): x[s] = 2*X[s]/W0; x[-s] = x[s]
    sx = (sum(up(x[s]) for s in x) + 4*atail/float(W0.abs_lower()))*UP; pw = dict(x); mean = arb(1); sg = -1
    for p in range(2, 7):
        nw = {}
        for a in pw:
            for c in x:
                nw[a + c] = nw.get(a + c, arb(0)) + pw[a]*x[c]
        pw = nw; sg = -sg; mean = mean + sg*pw.get(0, arb(0))
    mean = mean + arb(0, (sx**7/(1 - sx) + 20*atail/float(W0.abs_lower()))*UP)     # truncation of the series and of the harmonics
    return W0 / mean, W0, sx
# ---------- matrices of class (1,2) and tails
N1 = 38; I1 = [1 + 3*m for m in range(N1)]; I2 = [2 + 3*m for m in range(N1)]
class Enc: pass
def amp(E, m): return E.a[m] if m <= M0 else E.rho/wt_(m)
def Ment(E, n, l):
    s = (l - n)//3; r = arb(0); er = 0.0
    for k in range(max(0, -s), 60):
        j = k + s
        if j <= M0 and k <= M0 and j + k <= EX: r += 4*G(n, 3*j, 3*k, l)*E.A[3*j]*E.A[3*k]
        else: er += 4*GB(n, 3*j, 3*k, l)*amp(E, j)*amp(E, k)
    return r + arb(0, er*UP + 1e-30)     # floor covers k >= 60 (about 1e-38)
def Pent(E, n, j):
    S = (n + j)//3; r = arb(0); er = 0.0
    for k in range(S + 1):
        l = S - k
        if S <= EXP and max(k, l) <= M0: r += 2*G(n, j, 3*k, 3*l)*E.A[3*k]*E.A[3*l]
        else: er += 2*GB(n, j, 3*k, 3*l)*amp(E, k)*amp(E, l)
    return r + arb(0, er*UP)
def Mb(E, n, m):
    s = (m - n)//3; t = 0.0
    for k in range(max(0, -s), 40):
        j = k + s
        if j + k <= MT or k <= 3 or n == 3*k: t += 4*GB(n, 3*j, 3*k, m)*amp(E, j)*amp(E, k)
        else: t += 4*GBc(n, 3*j, 3*k, m)*amp(E, j)*amp(E, k)
    return t*UP
def Pb(E, n, m):
    S = (n + m)//3; return sum(2*GBc(max(n, m), min(n, m), 3*min(k, S - k), 3*max(k, S - k))*amp(E, k)*amp(E, S - k) for k in range(S + 1))*UP
def ell(E, n, extra):  # lower bound of lam + n omg - M_nn - extra for a tail row n
    MM = 4*GBt(n, 0, 0, n) + sum(4*GB(n, 3*k, 3*k, n)*amp(E, k)**2 for k in range(1, 40))
    return float((E.lam + n*E.omg).abs_lower()) - MM - extra
def tailinfo(E, fin, tl, extra, NT=26):
    # fin: finite indices, tl: list of first tail indices per class; returns theta and coupling vector
    rows = sorted(tl + [t + 3*i for t in tl for i in range(1, NT)])
    L = {m: ell(E, m, extra) for m in rows}; 
    if min(L.values()) <= 0: return 9.9, {n: 1e3 for n in fin}, {m: 1.0 for m in rows}
    BA = sum(b(3*k)*amp(E, k) for k in range(60)); rem = 4*CB*BA*6**7.5*(E.rho + 1e-30)*eta**NT/(1 - eta)    # shifts >= NT
    th = 0.0
    for n in tl:     # first rows are the worst: every normalised bound decreases with n (paper, Section 7)
        t = 0.0
        for m in rows:
            if m == n: continue
            if (m - n) % 3 == 0: t += Mb(E, n, m)/(L[n]*L[m])**.5
        # shifts downwards from later rows, and P part
        t2 = sum(Mb(E, n + 3*i, n)/(L[n + 3*i]*L[n])**.5 for i in range(1, NT))
        t3 = sum(Pb(E, n, m)/(L[n]*L[m])**.5 for m in rows if (n + m) % 3 == 0)
        th = max(th, 2*max(t, t2) + t3 + 4*rem)
    bv = {}
    for n in fin:
        t = 0.0
        for m in rows:
            x = 0.0
            if (m - n) % 3 == 0: x += Mb(E, n, m)
            if (m + n) % 3 == 0: x += Pb(E, n, m)
            t += x*x/L[m]
        bv[n] = (t + 100*om(n)*rem**2 + 1e-24)**.5
    return th, bv, L
def ldl(Mx, nn):  # elimination in the given order, returns pivots and the matrix rows
    a = [[Mx[i][j] for j in range(nn)] for i in range(nn)]; piv = []
    for i in range(nn):
        piv.append(a[i][i])
        if i == nn - 1: break
        if not (a[i][i] > 0 or a[i][i] < 0): print('info elimination stopped at position', i, 'of', nn, 'pivot', a[i][i].str(5), 'original diagonal', Mx[i][i].str(5)); return None, None
        for r in range(i + 1, nn):
            f = a[r][i]/a[i][i]
            for c in range(i + 1, nn): a[r][c] = a[r][c] - f*a[i][c]
    return piv, a
def Smat(E, chi, order, tinfo, base):
    th, bv, L = tinfo; f = abs(1/(1 - th))
    nn = len(order); Mx = [[None]*nn for _ in range(nn)]
    for a, n in enumerate(order):
        for c, l in enumerate(order):
            x = base[n, l]
            if n == l: x = x - (chi if n % 3 == 1 else -chi)
            Mx[a][c] = x + arb(0, f*bv[n]*bv[l]*UP)
    return Mx
def base12(E):
    B = {}
    for A_ in (I1, I2):
        for n in A_:
            for l in A_:
                if l >= n: B[n, l] = B[l, n] = Ment(E, n, l) - ((E.lam + n*E.omg) if n == l else 0)
    for n in I1:
        for j in I2: B[n, j] = B[j, n] = Pent(E, n, j)
    return B
def eigvec(Mx, order, dlast=None):  # kernel vector, last component 1
    nn = len(order); sub = arb_mat([[Mx[i][j] for j in range(nn - 1)] for i in range(nn - 1)]); rhs = arb_mat([[-Mx[i][nn - 1]] for i in range(nn - 1)])
    try: x = sub.solve(rhs)
    except ZeroDivisionError: return {n: arb(0, 1e9) for n in order}
    d = {order[i]: x[i, 0] for i in range(nn - 1)}; d[order[-1]] = arb(1); return d
order4 = [n for n in I2[::-1]] + [n for n in I1[::-1] if n != 4] + [4]
# ---------- find r0 (not rigorous, midpoints)
def simple(r):
    A, lam, omg = solve0(r); E = Enc(); E.A = A; E.lam = lam; E.omg = omg; E.rho = 0.0; E.a = [up(A[n]) for n in C0]
    B = {}
    J8 = [n for n in I1 + I2 if n <= 20]
    for n in J8:
        for l in J8:
            if (n - l) % 3 == 0: B[n, l] = sum((4*G(n, 3*(k + (l-n)//3), 3*k, l)*A[3*(k + (l-n)//3)]*A[3*k] for k in range(max(0, (n-l)//3), 5)), arb(0)) - ((lam + n*omg) if n == l else 0)
            else: B[n, l] = sum((2*G(n, l, 3*k, n+l-3*k)*A[3*k]*A[n+l-3*k] for k in range((n+l)//3 + 1)), arb(0)) if n + l <= 27 else arb(0)
    rh = rot(fourier(A), omg)[0]; od = [n for n in order4 if n <= 20]
    Mx = [[mid(B[n, l] - ((rh if n % 3 == 1 else -rh) if n == l else 0)) for l in od] for n in od]
    return mid(ldl(Mx, len(od))[0][-1]), rh
r1, r2 = arb('0.0813'), arb('0.08131'); p1, _ = simple(r1); p2, _ = simple(r2)
for it in range(6):
    r3 = mid(r2 - p2*(r2 - r1)/(p2 - p1)); r1, p1 = r2, p2; r2 = r3; p2, rh2 = simple(r2)
    if up(p2) < 1e-25: break
r0 = arb(r2.str(25, radius=False)).mid()
print('info r0 =', r0.str(18, radius=False), 'rho', rh2.str(12, radius=False), '%.0fs' % (time.time() - t0), flush=True)
c1_, _ = simple(arb('0.0600')); c2_, _ = simple(arb('0.060002')); d1_, _ = simple(r0 - arb('1e-6')); d2_, _ = simple(r0 + arb('1e-6'))
say('control: no sign change of the last pivot at r = 0.0600 +- 1e-6 (must fail there), sign change at r0', float(c1_)*float(c2_) > 0 and float(d1_)*float(d2_) < 0, 'p(0.06) %s, p(r0-) %s, p(r0+) %s' % (c1_.str(5, radius=False), d1_.str(5, radius=False), d2_.str(5, radius=False)))
# ---------- Newton-Kantorovich for all |d| <= DEL; approximate solution with modes <= 3 M0, finite block with modes <= 3 MF
A0, l0, g0 = solve0(r0); ns = M0 + 1
Dm = DF(A0, l0, g0); As = arb_mat([[mid(Dm[a, c]) for c in range(ns)] for a in range(ns)]).inv()
Mx0, Px0 = DN(A0); dr = arb_mat([[Mx0[n, 3] + Px0[n, 3] - ((l0 + 3*g0) if n == 3 else 0)] for n in C0]); X1 = As*dr
A1 = {n: arb(0) for n in C0}; A1[3] = arb(1); l1 = -mid(X1[0, 0]); g1 = -mid(X1[1, 0])
for a, n in enumerate(C0[2:]): A1[n] = -mid(X1[2 + a, 0])
def poly3(A2, l2, g2):
    Ap = {n: arb_poly([A0[n], A1[n], A2[n]]) for n in C0}; Np = Nl(Ap); lp = arb_poly([l0, l1, l2]); gp = arb_poly([g0, g1, g2])
    return {n: Np[n] - (lp + n*gp)*Ap[n] for n in C0}
zero = {n: arb(0) for n in C0}; F = poly3(zero, arb(0), arb(0)); X2 = As*arb_mat([[F[n][2]] for n in C0])
A2 = dict(zero); l2 = -mid(X2[0, 0]); g2 = -mid(X2[1, 0])
for a, n in enumerate(C0[2:]): A2[n] = -mid(X2[2 + a, 0])
F = poly3(A2, l2, g2); fd = float(DEL)*(1 + 1e-9)
rng = arb(0, fd)
def at(d): return {n: A0[n] + d*A1[n] + d*d*A2[n] for n in C0}, l0 + d*l1 + d*d*l2, g0 + d*g1 + d*d*g2
Ab, lb, gb = at(rng); ab = [up(Ab[n]) for n in C0]; ad = [up(A1[n] + 2*rng*A2[n]) for n in C0]
MF = 40; CF = [3*m for m in range(MF + 1)]; n1 = MF + 1
W_ = [1.0, 1.0] + [wt_(m) for m in range(2, n1)]
Eb = Enc(); Eb.A = Ab; Eb.lam = lb; Eb.omg = gb; Eb.a = ab; Eb.rho = 0.0
def blk(E):
    R = []
    for n in CF:
        an = E.A[n] if n in E.A else arb(0); row = [-an, -n*an]
        for l in CF[2:]: row.append(Ment(E, n, l) + Pent(E, n, l) - ((E.lam + n*E.omg) if n == l else 0))
        R.append(row)
    return arb_mat(R)
Df = blk(Eb); print('info block', n1, 'coefficients', len(GC), '%.0fs' % (time.time() - t0), flush=True)
Ai = arb_mat([[mid(Df[a, c]) for c in range(n1)] for a in range(n1)]).inv(); Ai = arb_mat([[mid(Ai[a, c]) for c in range(n1)] for a in range(n1)])
def ell_plain(n): return float((lb + n*gb).abs_lower()) - 4*GBt(n, 0, 0, n)
mt = MF + 1; Lm = {m: ell_plain(3*m) for m in range(mt, mt + 3*M0 + 5)}
def lowtriples(m):
    for j in range(M0 + 1):
        for k in range(M0 + 1):
            l = m + j - k
            if k <= l <= M0: yield j, k, l
tres = {}; tder = {}
for m in range(M0 + 1, 2*M0 + 1):
    tres[m] = sum((2 if k != l else 1)*2*GB(3*m, 3*j, 3*k, 3*l)*ab[j]*ab[k]*ab[l] for j, k, l in lowtriples(m))*UP
    tder[m] = sum((2 if k != l else 1)*2*GB(3*m, 3*j, 3*k, 3*l)*(ad[j]*ab[k]*ab[l] + ab[j]*ad[k]*ab[l] + ab[j]*ab[k]*ad[l]) for j, k, l in lowtriples(m))*UP
Fb = [arb(0, sum(up(F[3*m][i])*fd**i for i in range(7))) if m <= M0 else arb(0, tres.get(m, 0.0)) for m in range(n1)]
AF = Ai*arb_mat([[x] for x in Fb]); Yf = sum(up(AF[a, 0])*W_[a] for a in range(n1)); Yt = sum(t*wt_(m)/Lm[m] for m, t in tres.items() if m > MF)
Y0 = (Yf + Yt)*UP
De = Ai*Df
def dfb(n, l):  # bound |DF_{3n,3l}| (diagonal (0,0)-part removed); the approximate solution has modes <= 3 M0
    s = l - n; t = 0.0
    for k in range(max(0, -s), M0 + 1):
        j = k + s
        if j <= M0 and not (n == l and j == 0): t += 4*GB(3*n, 3*j, 3*k, 3*l)*ab[j]*ab[k]
    for k in range(max(0, n + l - M0), min(M0, n + l) + 1): t += 2*GB(3*n, 3*l, 3*k, 3*(n + l - k))*ab[k]*ab[n + l - k]
    return t
zc = []
for c in range(n1):
    t = sum(up(De[a, c] - (1 if a == c else 0))*W_[a] for a in range(n1))
    if c >= 2: t += sum(dfb(m, c)*wt_(m)/Lm[m] for m in range(mt, max(c + M0, 2*M0) + 1))
    zc.append(t/W_[c])
AiW = [sum(up(Ai[a, c])*W_[a] for a in range(n1)) for c in range(n1)]; zt = 0.0
for l in range(mt, mt + M0 + 2):
    t = sum(AiW[c]*dfb(c, l) for c in range(n1)) + sum(dfb(n, l)*max(wt_(n), wt_(l)*eta**(l - n))/Lm[n] for n in range(mt, l + M0 + 1))   # downward shifts: limit of w_n/w_l, since this ratio grows with l
    zt = max(zt, t/wt_(l))
Z1 = max(max(zc), zt)*UP
Astar = max(max(AiW[c]*om(3*c)/wt_(c) for c in range(n1)), om(3*mt)/Lm[mt])
nA = sum(ab[m]*wt_(m) for m in range(M0 + 1)); Gam = CB*6.0**15*256*UP
Z2 = Astar*(6*Gam*(2*nA + 1e-6) + 2)*UP     # times the radius
rh_ = 2.0*Y0/(1 - Z1) if Z1 < 1 else 1.0
print('info Y0 %.2e (finite %.1e tail %.1e) Z1 %.4f (finite %.3f, tail %.3f) Z2 %.2e |Abar|_w %.1f |A*| %.1f L_tail/n %.3f' % (Y0, Yf, Yt, Z1, max(zc), zt, Z2, nA, Astar, Lm[mt]/(3*mt)))
Aw = dict(A0); Aw[6] = A0[6]*arb('1.001'); Nw = Nl(Aw); bw = As*arb_mat([[Nw[n] - (l0 + n*g0)*Aw[n]] for n in C0]); Yw = sum(up(bw[a, 0])*W_[a] for a in range(ns))
say('control: a wave with A_6 changed by 0.1 percent is rejected by the same test', 4*Z2*Yw > 1, 'its residual %.2e, allowed %.1e' % (Yw, (1 - Z1)**2/(4*Z2)))
say('S1 stationary wave exists and is unique in the ball, all |d| <= %s (contraction)' % DEL.str(3, radius=False), Z1 < 1 and rh_ < 1e-6 and Z1 + Z2*rh_ < 1 and Y0 + (Z1 + Z2*rh_)*rh_ <= rh_, 'radius %.2e, contraction %.4f' % (rh_, Z1 + Z2*rh_))
ct = min(Z1 + Z2*rh_, .999999)
nX1 = (sum(ad[m]*wt_(m) for m in range(M0 + 1)) + up(l1 + 2*rng*l2) + up(g1 + 2*rng*g2))
r1b = (2*fd*(sum(up(A2[n])*wt_(n//3) for n in C0) + up(l2) + up(g2)) + (sum(sum(up(F[n][i])*i*fd**(i - 1) for i in range(1, 7))*Astar*wt_(n//3)/om(n) for n in C0) + sum(t*Astar*wt_(m)/om(3*m) for m, t in tder.items()) + Z2*rh_*nX1)/(1 - ct))*1.01
def enc(d):
    A, lam, omg = at(d); E = Enc(); E.A = {n: A[n] + (arb(0, rh_/wt_(n//3)) if n >= 6 else 0) for n in C0}
    E.lam = lam + arb(0, rh_); E.omg = omg + arb(0, rh_); E.rho = rh_; E.a = [up(E.A[n]) for n in C0]; return E
Eall, Em, Ep = enc(rng), enc(-DEL), enc(DEL)
vt = 2*sum(sum(vcr(3*j, 3*m)*amp(Eall, j)*amp(Eall, m) for j in range(0, 80)) for m in range(M0 + 1, 80))*UP + 1e-20
ro = {}
for nm, E in (('all', Eall), ('-', Em), ('+', Ep)): ro[nm] = rot(fourier(E.A, vt), E.omg, vt)
rh, W0, sx = ro['all']
say('S2 W < 0', W0 < 0 and float(W0.rad()) < 1e-2 and sx < .1, 'W0 %s, relative oscillation <= %.5f, rho %s' % (W0.str(8), sx, rh.str(10)))
tl = [I1[-1] + 3, I2[-1] + 3]; ti = tailinfo(Eall, I1 + I2, tl, 20.0)
say('tail of class (1,2) diagonally dominant', ti[0] < .8, 'theta %.3f, coupling of mode 4 %.1e, of the last modes %.1e' % (ti[0], ti[1][4], ti[1][I1[-1]]))
Bs = {nm: base12(E) for nm, E in (('all', Eall), ('-', Em), ('+', Ep))}; nn = len(order4)
order12 = [n for n in order4 if n not in (1, 2)] + [2, 1]
pv, _ = ldl(Smat(Eall, arb(0), order12, ti, Bs['all']), nn)
say('S4a Q has exactly two positive squares', pv is not None and all(x < 0 for x in pv[:-2]) and pv[-1] > 0 and pv[-2] > 0, 'last pivots %s %s' % (ps(pv, -2), ps(pv, -1)))
# S5: sign change of the last pivot at chi = rho(r)
MA = Smat(Eall, rh, order4, ti, Bs['all']); pa, _ = ldl(MA, nn); pm, _ = ldl(Smat(Em, ro['-'][0], order4, ti, Bs['-']), nn); pp, _ = ldl(Smat(Ep, ro['+'][0], order4, ti, Bs['+']), nn)
say('S5 other pivots nonzero for all |d|, last pivot changes sign', pa is not None and all((x > 0) or (x < 0) for x in pa[:-1]) and pm is not None and pp is not None and ((pm[-1] < 0 and pp[-1] > 0) or (pm[-1] > 0 and pp[-1] < 0)), 'p(-) %s p(+) %s' % (ps(pm, -1), ps(pp, -1)))
x4 = eigvec(MA, order4)
jx = sum((x4[n]*x4[n]*(1 if n % 3 == 1 else -1) for n in order4), arb(0)); nx = sum(up(x4[n])**2 for n in order4)
xt = (sum(ti[1][n]*up(x4[n]) for n in order4)/(1 - ti[0]))   # bound of |L^{1/2} x_tail|
say('S5b <x,Jx> != 0 (simple eigenvalue)', jx - arb(0, xt**2/min(ti[2].values())) > 0, '<x,Jx> %s, w_2 %s, u_1 %s' % (jx.str(6), x4[2].str(6), x4[1].str(6)))

o6 = [n for n in order4 if n != 5] + [5]; p6b, _ = ldl(Smat(Eall, -2*rh, o6, ti, Bs['all']), nn)
say('S6 -2chi is not an eigenvalue', p6b is not None and all((x > 0) or (x < 0) for x in p6b), 'last pivot (mode 5) %s' % ps(p6b, -1))
# S4b: eigenvalues of modes 1 and 2
for md, sgn in ((1, 1), (2, -1)):
    od = [n for n in order4 if n != md] + [md]; f = lambda c: mid(ldl([[mid(x) for x in row] for row in Smat(Eall, c, od, ti, Bs['all'])], nn)[0][-1])
    c1 = mid(Bs['all'][md, md])*sgn; c2 = c1 + arb('0.01')
    y1, y2 = f(c1), f(c2)
    for _ in range(30):
        if up(y2 - y1) == 0 or up(c2 - c1) < 1e-20: break
        c3 = mid(c2 - y2*(c2 - c1)/(y2 - y1)); c1, y1, c2, y2 = c2, y2, c3, f(c3)
    e = arb('1e-3'); lo, _ = ldl(Smat(Eall, c2 - e, od, ti, Bs['all']), nn); hi, _ = ldl(Smat(Eall, c2 + e, od, ti, Bs['all']), nn); Mi = Smat(Eall, c2 + arb(0, .00101), od, ti, Bs['all']); al, _ = ldl(Mi, nn)
    ok = al is not None and all((x > 0) or (x < 0) for x in al[:-1]) and ((lo[-1] > 0 and hi[-1] < 0) or (lo[-1] < 0 and hi[-1] > 0))
    xv = eigvec(Mi, od); j_ = sum((xv[n]*xv[n]*(1 if n % 3 == 1 else -1) for n in od), arb(0)); xt_ = sum(ti[1][n]*up(xv[n]) for n in od)/(1 - ti[0]); j_ = j_ + arb(0, xt_**2/min(ti[2].values()))
    say('S4b mode %d: real simple eigenvalue of positive type' % md, ok and (c2 + arb(0, .00101))*j_ > 0, 'chi %s, <x,Jx> %s' % (c2.str(8, radius=False), j_.str(5)))
# S7
def S1c():
    s = arb(0)
    for n in I1:
        if n - 1 <= 27: s += vv(n - 1, n)*Eall.A[n - 1]*x4[n]
        else: s += arb(0, vcr(n - 1, n)*amp(Eall, (n - 1)//3)*up(x4[n]))
    for n in I2:
        if n + 1 <= 27: s += vv(n, n + 1)*Eall.A[n + 1]*x4[n]
        else: s += arb(0, vcr(n, n + 1)*amp(Eall, (n + 1)//3)*up(x4[n]))
    return s
Ltm = min(ti[2].values()); tailx = xt/Ltm**.5
S1 = S1c() + arb(0, 1e-12 + sum(vcr(3*m, 3*m + 1)*amp(Eall, m) for m in range(N1, 60))*2*tailx)
# L2 norm of S by the triangle inequality over the background index
S2n = 0.0
for m in range(0, 60):
    j = 3*m; a = amp(Eall, m)
    if m <= 5: t = sum(up(vv(j, n)*x4[n])**2 for n in I1 if n <= 22)**.5 + sum(up(vv(n, j)*x4[n])**2 for n in I2 if n <= 23)**.5 + sum((vcr(j, n)*up(x4[n]))**2 for n in I1 + I2 if n > 22)**.5
    else: t = 2*sum((vcr(j, n)*up(x4[n]))**2 for n in I1 + I2)**.5
    q = kapcr(j)/om(j)**.5*(4*(.0321*om(j)**2 + .0946*om(j)) + 2.48)     # vcr <= q sqrt(om_k)
    S2n += 1e-10 + a*(t + 2*q*xt*max(om(n)/ti[2][n] for n in ti[2])**.5)
eH = (1/(1 - sx)**2*(1 + sx)**2 - 1) + 4*sx     # |(rho/W)^2 e^{iH} - e^{i phi}|
c7 = 2*S1 + arb(0, 2*S2n*eH*UP)
say('S7 coupling c != 0', c7 > 0 or c7 < 0, 'c %s (2*S_1 = %s, |S|_2 <= %.2f, eH %.4f)' % (c7.str(5), (2*S1).str(8), S2n, eH))
# S3 class 0
I0 = [3*m for m in range(2, 41)]; ti0 = tailinfo(Eall, [0, 3] + I0, [3*41], 0.0); Abl = {n: Eall.A[n] if n in Eall.A else arb(0, amp(Eall, n//3)) for n in I0}
def cls0(sign):
    B = {}
    for n in [0, 3] + I0:
        for l in [0, 3] + I0:
            if l >= n:
                B[n, l] = B[l, n] = Ment(Eall, n, l) - ((Eall.lam + n*Eall.omg) if n == l else 0) + sign*Pent(Eall, n, l)
    return B
Bm, Bp = cls0(-1), cls0(1); f0 = 1/(1 - ti0[0]); od = I0[::-1]
def add(n, l): return arb(0, f0*ti0[1][n]*ti0[1][l]*UP)
pmn, _ = ldl([[Bm[n, l] + add(n, l) for l in od] for n in od], len(od))
say('S3a L- negative on modes >= 6 (kernel exactly A, nA)', ti0[0] < .8 and pmn is not None and all(x < 0 for x in pmn), 'theta %.3f' % ti0[0])
r_ = Eall.A[3]; t3 = {n: -n*Abl[n]/(3*r_) for n in I0}; t0_ = {n: -(r_*t3[n] + Abl[n]) for n in I0}   # A_m beyond the block is < 1e-20: inside the floor 1e-12 of beta_n
def con(n, l):
    g = lambda a, c: Bp[a, c] + add(a, c)
    return g(n, l) + t0_[n]*g(0, l) + t3[n]*g(3, l) + g(n, 0)*t0_[l] + g(n, 3)*t3[l] + t0_[n]*t0_[l]*g(0, 0) + t0_[n]*t3[l]*g(0, 3) + t3[n]*t0_[l]*g(3, 0) + t3[n]*t3[l]*g(3, 3)
pcn, _ = ldl([[con(n, l) for l in od] for n in od], len(od))
say('S3b L+ negative on dN = dE = 0', pcn is not None and all(x < 0 for x in pcn), 'last pivot (mode 6) %s' % ps(pcn, -1))
dt = l0*g1 - g0*l1
say('S3c L+ invertible: lam omg_r - omg lam_r != 0', dt.abs_lower() > (up(l0) + up(g0))*(r1b + 1e-3), 'det %s, error of the derivative <= %.1e' % (dt.str(6), r1b))
print('info theta, class0 tail', '%.3f' % ti0[0], 'coefs', len(GC), 'table', len(TAB))
for key in ('S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'bounds and tails'): print('item', key, 'CERTIFIED' if ITEMS.get(key) else 'NOT CERTIFIED')
print('time %.0fs' % (time.time() - t0)); print('RESULT ALL CHECKS PASSED' if allok and len(ITEMS) == 8 else 'RESULT NOT ALL CHECKS PASSED'); sys.exit(0 if allok else 1)
