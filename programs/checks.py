#!/usr/bin/env python3
"""Checks for "Classical and quantum completeness of homogeneous universes with exponential potentials".
EXACT: rational arithmetic. TEST: floating point at sampled points or along orbits, not a proof.
CONTROL: a false statement or a case outside the theorem, which the program has to reject.
PREDICTION: a law that follows from the proofs; it was written into this file before the runs and is compared with the computed number.
Python 3.9 or newer, no packages. The operator parts of the proofs are not checked here, except for one eigenvalue and one remainder."""
import cmath, math, random
from fractions import Fraction as Fr
random.seed(20261231)
bad = 0
def report(kind, text, ok):
    global bad
    print(("ok      " if ok else "FAILED  ") + kind.ljust(11) + text)
    bad += not ok

# 1. the polynomial W = 5z - 4z^2 + z^3, z = e^{2x}, and the constants of Theorems 3 and 4 ---------------------
W = lambda z, c=4: 5 * z - c * z * z + z ** 3
D1 = lambda z, c=4: 5 * z - 2 * c * z * z + 3 * z ** 3          # z d/dz W
D2 = lambda z, c=4: 5 * z - 4 * c * z * z + 9 * z ** 3          # (z d/dz)^2 W
zm = Fr(5, 3)
report("EXACT", "W(1) = 2 is a maximum, W(5/3) = 50/27 a minimum, W'' = 200/9 there",
       W(Fr(1)) == 2 and D1(Fr(1)) == 0 and D2(Fr(1)) < 0 and W(zm) == Fr(50, 27) and D1(zm) == 0 and 4 * D2(zm) == Fr(200, 9))
report("EXACT", "W > 0, and (W''/2)/W = 6 > 1/16 at the minimum", 16 - 20 < 0 and 2 * D2(zm) / W(zm) == 6)
def vec(e, l0, l1, kappa): return Fr(e) ** 2 + (l0 + Fr(e) * l1) ** 2 / Fr(kappa) ** 2      # |e|^2 + l(X)^2/kappa^2 for X = (1,e)
report("EXACT", "Theorem 3: X = (1,-1/2) and Y = (1,0) satisfy (4.1)", vec(Fr(-1, 2), 1, 4, 4) == Fr(5, 16) and vec(0, 1, 4, 4) == Fr(1, 16))
report("EXACT", "Theorem 3: X = (1,-4/5) as well, 377/400 < 1", vec(Fr(-4, 5), 1, 4, 4) == Fr(377, 400))
report("CONTROL", "X = (1,-1) does not satisfy (4.1)", vec(-1, 1, 4, 4) > 1)
def negative(c):   # -3 + (11/5) c z - (19/5) z^2 < 0 for all z > 0
    return c <= 0 or (Fr(11, 5) * c) ** 2 < 4 * 3 * Fr(19, 5)
report("EXACT", "X(U_0) < 0 for hbar = 1/4, 1/2, 1, 2, 10", all(negative(4 * (1 - Fr(h))) for h in (Fr(1, 4), Fr(1, 2), 1, 2, 10)))
report("CONTROL", "for hbar = 1/5 this vector X does not work", not negative(4 * (1 - Fr(1, 5))))
c = 4 * (1 - Fr(3, 100))
report("EXACT", "hbar = 0.03: a well, and the condition W''/2W > 1/16 holds", c * c > 15 and c * c < 20 and c * c * (194 ** 2 - 1) > 15 * 194 ** 2)
report("CONTROL", "hbar = 0.04: no well", (4 * (1 - Fr(4, 100))) ** 2 < 15)
def dvF(z): return -z * (5 - 12 * z + 5 * z * z)                # 2 e^{-t} dF/dv
report("EXACT", "Theorem 4: dF/dv < 0 for z <= 1/2 and z >= 19/10, > 0 at z = 1, 5/3",
       144 - 100 == 44 and dvF(Fr(1, 2)) < 0 and dvF(Fr(19, 10)) < 0 and Fr(1, 2) < Fr(6, 5) < Fr(19, 10) and dvF(Fr(1)) > 0 and dvF(zm) > 0)
report("EXACT", "Theorem 4: dF/du > 0 everywhere", 20 ** 2 - 4 * 7 * 15 < 0)

# 2. identities for the motion across a valley ---------------------------------------------------------------------
def rk(f, s, h):
    a = f(s); b = f([u + h / 2 * v for u, v in zip(s, a)]); c = f([u + h / 2 * v for u, v in zip(s, b)]); d = f([u + h * v for u, v in zip(s, c)])
    return [u + h / 6 * (x + 2 * y + 2 * z + w) for u, x, y, z, w in zip(s, a, b, c, d)]
m1 = m2 = 0
for _ in range(200):
    kap = random.uniform(.5, 4); be = random.uniform(.5, 3); r = random.uniform(-1, 1); r2 = random.uniform(-1, 1)
    L = lambda tau: .3 + r * tau + r2 * tau * tau / 2            # l(tau), l' = r + r2 tau, l'' = r2
    V = lambda y, tau: 4 * be ** 2 / kap ** 2 * math.exp(2 * L(tau)) * math.sinh(kap * y / 2) ** 2
    f = lambda s: [-2 * s[1], 2 * be ** 2 / kap * math.exp(2 * L(s[2])) * math.sinh(kap * s[0]), 1.]
    S = lambda s: 2 / kap * math.tanh(kap * s[0] / 2) * s[1]
    J = lambda s: (s[1] ** 2 + V(s[0], s[2])) / (2 * be * math.exp(L(s[2])))
    J1 = lambda s: J(s) - (r + r2 * s[2]) * S(s) / (4 * be * math.exp(L(s[2])))
    s0 = [random.uniform(-1.5, 1.5), random.gauss(0, 1.5), 0.]; h = 1e-5; size = 1 + V(s0[0], 0) + s0[1] ** 2
    p, q = rk(f, s0, h), rk(f, s0, -h)
    ds = (S(p) - S(q)) / (2 * h); dj = (J1(p) - J1(q)) / (2 * h); s = S(s0)
    m1 = max(m1, abs(ds - 2 * (V(s0[0], 0) - s0[1] ** 2) - kap ** 2 * s * s / 2) / size)
    m2 = max(m2, abs(dj + (s * (r2 - r * r) / 4 + kap ** 2 * r * s * s / 8) / (be * math.exp(.3))) / size)
    if abs(s) > J(s0) * (1 + 1e-12): m1 = 1
report("TEST", "s' = 2(V-q^2) + kappa^2 s^2/2 and |s| <= J (largest relative error %.0e)" % m1, m1 < 1e-4)
report("TEST", "the formula for J_1' (largest relative error %.0e)" % m2, m2 < 1e-4)

# 3. the zero-point energy -----------------------------------------------------------------------------------------
def ground(kap, be, l):   # lowest eigenvalue of -d^2/dy^2 + (4 be^2/kap^2) e^{2l} sinh^2(kap y/2), finite differences and Sturm sequences
    g = be * math.exp(l); Y = min(8 / math.sqrt(g), 12 / kap); n = 1600; h = 2 * Y / n
    v = [4 * (g / kap) ** 2 * math.sinh(kap * (-Y + i * h) / 2) ** 2 + 2 / h ** 2 for i in range(1, n)]
    lo, hi = 0., 3 * g + kap ** 2
    for _ in range(40):
        E = (lo + hi) / 2; d = 1.; neg = 0
        for w in v:
            d = w - E - (1 / h ** 4) / d if d != 1. or neg else w - E
            if d < 0: neg = 1; break
        if neg: hi = E
        else: lo = E
    return lo
vals = [(ground(4, 4, l), 4 * math.exp(l)) for l in (-1, 0, 1, 2, 3)]
report("TEST", "ground state energy of the valley >= 4e^l; difference %s" % ", ".join("%.2f" % (a - b) for a, b in vals), all(a > b for a, b in vals))
report("CONTROL", "it is not >= 5e^l", any(a < 1.25 * b for a, b in vals))

# 4. the approximate solutions of Section 5: remainder of Theta_red f relative to f ----------------------------------
def pmul(a, b):
    r = [0j] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b): r[i + j] += u * v
    return r
def padd(*ps):
    n = max(map(len, ps)); return [sum((p[i] if i < len(p) else 0) for p in ps) for i in range(n)]
def scal(c, a): return [c * u for u in a]
def remainder(l, sg, with_phi1=True, shift=0.):   # k = 1, W as above, functions poly(xi) exp(-al xi^2/2)
    k = 1.; vp2 = 50 / 27; vp = math.sqrt(vp2); om2 = 100 / 9; w3 = 8 * (5 - 8 * 4 * zm + 27 * zm ** 2) * zm / 6; w3 = float(w3)
    omp = math.sqrt(om2 - vp2 * k * k / 16); mu = omp + shift; al = omp - 1j * sg * vp * k / 4
    d = lambda P: padd([(i + 1) * P[i + 1] for i in range(len(P) - 1)] or [0j], scal(-al, [0j] + P))     # derivative of P e^{-al xi^2/2}
    A = lambda P: scal(-1j, padd([0j] + d(P), scal(.5, P)))                                             # (xi D + D xi)/2
    K = lambda P: padd(scal(-1, d(d(P))), scal(om2, [0j, 0j] + P), scal(-sg * vp * k / 2, A(P)))
    P0 = [1 + 0j]; rhs = scal(w3, [0j] * 3 + P0); shiftc = omp + 1j * sg * vp * k / 2; P1 = [0j] * 4        # solve (mu + i sg vp k/2 - K) P1 = w3 xi^3
    for deg in (3, 1):
        res = padd(rhs, scal(-shiftc, P1), K(P1))
        e = [0j] * deg + [1 + 0j]; dia = (padd(scal(shiftc, e), scal(-1, K(e))))[deg]
        P1[deg] += res[deg] / dia
    lam = mu / (2 * vp); S1 = sg * (vp * l + lam); S2 = sg * vp * k * l / 2
    comp = [P0] + ([scal(l ** -.5, P1)] if with_phi1 else [])
    T = lambda P, r: padd(scal(-r * k / 2 - k / 4, P), scal(1j * k / 4, A(P)))                           # T on l^{-r} P, d_a l^{-r} = -r k/2 l^{-r}
    tot = 0.; nor = 0.
    for i in range(-30, 31):
        xi = i / 10; z = float(zm) * math.exp(2 * xi / math.sqrt(l)); R = 0j; G = 0j
        gau = cmath.exp(-al * xi * xi / 2); ev = lambda P: sum(u * xi ** j for j, u in enumerate(P)) * gau
        for n, P in enumerate(comp):
            r = n / 2; TP = T(P, r); TT = T(TP, r)
            R += (S1 ** 2 - 1j * S2 - l * l * W(z)) * ev(P) - 2j * S1 * ev(TP) - ev(TT) + l * ev(d(d(P))); G += ev(P)
        tot += abs(R) ** 2; nor += abs(G) ** 2
    return math.sqrt(tot / nor)
for sg in (1, -1):
    a = [remainder(10. ** j, sg) for j in (2, 3, 4)]; b = [remainder(10. ** j, sg, False) for j in (2, 4)]; e = [remainder(10. ** j, sg, True, 3.) for j in (2, 4)]
    report("PREDICTION", "remainder bounded for l = 1e2, 1e3, 1e4: %.2f %.2f %.2f" % tuple(a), max(a) < 1.5 * min(a) + 1)
    report("CONTROL", "without the correction Phi_1 it grows like l^(1/2): exponent %.3f" % (math.log(b[1] / b[0]) / math.log(100)), abs(math.log(b[1] / b[0]) / math.log(100) - .5) < .05)
    report("CONTROL", "with a wrong eigenvalue it grows like l: exponent %.3f" % (math.log(e[1] / e[0]) / math.log(100)), abs(math.log(e[1] / e[0]) / math.log(100) - 1) < .05)

# 5. Theorem 3: orbits of U_1 -----------------------------------------------------------------------------------------
def orbit1(J0, tmax, amax):   # start at a = 5 in the well with the oscillation J0 across the valley
    def f(s):
        a, x, y, p, q, r = s; e1 = math.exp(a + 2 * x); e2 = math.exp(a + 4 * x); e3 = math.exp(a + 6 * x); v = 4 * e2 * e2 * math.sinh(2 * y) ** 2
        return [2 * p, -2 * q, -2 * r, 5 * e1 - 4 * e2 + e3 + 2 * v, 10 * e1 - 16 * e2 + 6 * e3 + 8 * v, 8 * e2 * e2 * math.sinh(4 * y)]
    a, x = 5., math.log(5 / 3) / 2; g = 4 * math.exp(a + 4 * x); r = math.sqrt(2 * g * J0)
    s = [a, x, 0., math.sqrt(math.exp(a) * 50 / 27 + r * r + 1.), 0., r]; tau = 0.; zmin = zmax = 5 / 3; pim = 0.
    while tau < tmax and s[0] < amax:
        h = .05 / (8 * math.exp(s[0] + 4 * s[1]) + 4 * abs(s[3]) + 4 * abs(s[4]) + 1); s = rk(f, s, h); tau += h
        z = math.exp(2 * s[1]); zmin = min(zmin, z); zmax = max(zmax, z); pim = max(pim, s[3] ** 2 / math.exp(s[0]))
    return s, tau, zmin, zmax, pim
s, tau, z0, z1, pim = orbit1(.002, 1., 12.)
esc = tau + math.exp(-s[0] / 2) / math.sqrt(50 / 27)
report("TEST", "small oscillation: a = 12 at time %.4f, end at about %.4f; %.2f <= z <= %.2f, p^2/l^2 <= %.3f" % (tau, esc, z0, z1, pim), s[0] >= 12 and z0 > 1 and z1 < 2.5 and pim < 1.95)
s, tau2, z0, z1, pim = orbit1(.5, 10 * esc, 300.)
report("CONTROL", "J = 1/2, the quantum value: at ten times this time a = %.2f, the well is left (z = %.1e)" % (s[0], math.exp(2 * s[1])), s[0] < 300 and math.exp(2 * s[1]) < .1)

# 6. Theorem 4: motion in eps e^{3u} + F, eps = 2J-1, and the full motion -----------------------------------------------
def red(eps, tmax=1e9, umax=200.):    # variables u, v, p_u, p_v; start in the well at t = 2 with p_x = 0
    def f(s):
        u, v, pu, pv = s; t = (u + v) / 2; z = math.exp(u - v); et = math.exp(t); e = eps * math.exp(3 * u)
        return [4 * pv, 4 * pu, 3 * e + et * z * (15 - 20 * z + 7 * z * z) / 2, et * dvF(z) / 2]
    t, x = 2., math.log(5 / 3) / 2; u, v = t + x, t - x; E = max(eps * math.exp(3 * u) + math.exp(t) * 50 / 27, 0) + 1.
    p = math.sqrt(E); s = [u, v, p / 2, p / 2]; tau = 0.; top = 0.; late = 0
    while tau < tmax and s[0] < umax:
        rate = abs(4 * s[3]) + abs(4 * s[2]) + math.exp((s[0] + s[1]) / 4) * 8 + 1
        h = .01 / rate; s = rk(f, s, h); tau += h; top = max(top, s[3])
        z = math.exp(max(-700, min(700, s[0] - s[1])))
        late = late + 1 if (z < .5 or z > 1.9) else 0
        if late > 400 and (abs(s[0] - s[1]) > 5 or s[3] < 0): break
    return s, tau, top
s, tau, top = red(0., 10., 24.)
report("TEST", "eps = 0: u = 24 at time %.5f, infinite volume in finite time (1/(varpi l) at the start: %.3f)" % (tau, math.exp(-1) / math.sqrt(50 / 27)), s[0] >= 24 and tau < .5)
tops = {}
for eps in (1e-3, 1e-5, 1e-7, 1e-9, -1e-3, -1e-5, -1e-7, -1e-9):
    s, tau, tops[eps] = red(eps, 10., 24.)
    if s[0] >= 24: tops[eps] = float("inf")
report("TEST", "eps != 0: the orbits leave the well and p_v stays bounded", max(tops.values()) < 1e6)
for sg in (1, -1):
    sl = [math.log(tops[sg * 10. ** -(j + 2)] / tops[sg * 10. ** -j]) / math.log(1e-2) for j in (3, 5, 7)]
    report("PREDICTION", "largest p_v grows like |eps|^(-1/4) for eps %s 0: exponents %s" % (">" if sg > 0 else "<", ", ".join("%.3f" % v for v in sl)), all(abs(v + .25) < .05 for v in sl))
def full(J0, tend):    # full motion of U_2, start at t = 2 in the well
    def f(s):
        t, x, y, p, q, r = s; e = math.exp(3 * (t + x)); v = 4 * e * e * math.sinh(y / 2) ** 2; et = math.exp(t); z = math.exp(2 * x)
        return [2 * p, -2 * q, -2 * r, 6 * v - 3 * e + et * W(z), 6 * v - 3 * e + 2 * et * D1(z), 2 * e * e * math.sinh(y)]
    t, x = 2., math.log(5 / 3) / 2; e = math.exp(3 * (t + x)); r = math.sqrt(2 * e * J0)
    s = [t, x, 0., math.sqrt(max(r * r - e + math.exp(t) * 50 / 27, 0) + 1), 0., r]; tau = 0.; js = []
    while tau < tend:
        e = math.exp(3 * (s[0] + s[1])); h = .02 / (2 * e + 10); s = rk(f, s, h); tau += h
        e = math.exp(3 * (s[0] + s[1])); js.append((s[5] ** 2 + 4 * e * e * math.sinh(s[2] / 2) ** 2) / (2 * e))
    return s, min(js), max(js)
s, j0, j1 = full(.6, .04)
report("TEST", "full motion of U_2, J = 0.6 at the start: u grows from 2.26 to %.2f, J stays in [%.3f, %.3f]" % (s[0] + s[1], j0, j1), j1 - j0 < .06 and s[0] + s[1] > 3)

# 7. a degenerate well at the level zero: W = y^4, k = 2, L = e^{a/3} -----------------------------------------------------
def lev0(shift, amax):
    f = lambda s: [2 * s[2], -2 * s[3], 2 * math.exp(2 * s[0]) * (s[1] ** 4 - shift), 4 * math.exp(2 * s[0]) * s[1] ** 3]
    s = [6., 0., 0., math.exp(2.)]; s[2] = math.sqrt(s[3] ** 2 + 1); tau = 0.; rho = []; top = 6.
    while s[0] < amax and tau < 3 and s[0] > 5:
        h = .02 * math.exp(-2 * max(s[0], 0) / 3); s = rk(f, s, h); tau += h; top = max(top, s[0])
        rho.append((s[3] ** 2 + math.exp(2 * s[0]) * s[1] ** 4) * math.exp(-2 * s[0] / 3))
    return s, tau, rho, top
s, tau, rho, top = lev0(0., 15.); n = len(rho) // 2
report("TEST", "W = y^4: a = 15 at time %.3f, energy/L^2 stays in [%.3f, %.3f]" % (tau, min(rho[n:]), max(rho[n:])), s[0] >= 15 and max(rho) < 1.5 and min(rho) > .5)
s, tau, rho, top = lev0(1e-2, 15.)
report("CONTROL", "W = y^4 - 1/100: a has a maximum (%.2f)" % top, s[0] <= 5.01)

# 8. degenerate static shapes at the level 1: the motion on H = 0 with a as time, k = 2 ----------------------------------------
def shape(w, dw, y, stop, amax):
    k = 2.; a = 0.; s = [y, 0.]
    def f(s):
        lam = math.sqrt(s[1] ** 2 + w(s[0])); return [-s[1] / lam, dw(s[0]) / (2 * lam) - k * s[1] / 2]
    while a < amax and not stop(s[0]): s = rk(f, s, .02); a += .02
    return s[0], a
T = [shape(lambda y: 1 - y ** 4, lambda y: -4 * y ** 3, y, lambda y: abs(y) > .5, 1e5)[1] for y in (.02, .01)]
report("PREDICTION", "W = 1-y^4: the time to leave grows like 1/y^2: ratio %.3f (4)" % (T[1] / T[0]), abs(T[1] / T[0] - 4) < .1)
y, a = shape(lambda y: 1 + y ** 3, lambda y: 3 * y * y, .2, lambda y: abs(y) > .5, 2000.)
report("PREDICTION", "W = 1+y^3, y > 0: y a -> 2/3: %.4f" % (y * a), abs(y * a - 2 / 3) < .02)
y, a = shape(lambda y: 1 + y ** 3, lambda y: 3 * y * y, -.02, lambda y: abs(y) > .5, 2000.)
report("CONTROL", "W = 1+y^3, y < 0: the orbit leaves", abs(y) > .5)
T = [shape(lambda y: 1 - math.exp(-y), lambda y: math.exp(-y), y, lambda y: y < 3, 1e5)[1] for y in (6., 7.)]
r = (math.exp(7) - math.exp(3)) / (math.exp(6) - math.exp(3))
report("PREDICTION", "W = 1-e^{-y}: e^y falls at the rate 1/k: ratio of the times %.3f (%.3f)" % (T[1] / T[0], r), abs(T[1] / T[0] / r - 1) < .03)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d CHECKS FAILED" % bad)
