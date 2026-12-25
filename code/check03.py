#!/usr/bin/env python3
"""Checks for the lemmas of the paper.  Certified parts use mpmath.iv (outward rounding); symbolic parts use sympy;
parts marked FLOAT are sanity checks only and no proof depends on them."""
import mpmath as mp, sympy as sy
from mpmath import iv
ok = True
def say(name, good, info=""):
    global ok; ok &= bool(good); print(("PASS " if good else "FAIL ") + name + (": " + info if info else ""))

# --- 1. Lebesgue constant of the 24 Chebyshev nodes (certified) -------------------------------
iv.dps = 30; n = 24; J = 4001                       # J odd: no grid angle is a node angle
assert all((2*j + 1)*n != J*(2*k - 1) for k in range(1, n + 1) for j in [((J*(2*k - 1))//n - 1)//2, ((J*(2*k - 1))//n + 1)//2])
tk = [(2*k - 1)*iv.pi/(2*n) for k in range(1, n + 1)]
ct = [iv.cos(t) for t in tk]; st = [iv.sin(t) for t in tk]
def leb(j):
    th = (2*j + 1)*iv.pi/(2*J); x = iv.cos(th); s = iv.mpf(0)
    for k in range(n): s += st[k]/abs(x - ct[k])
    return abs(iv.cos(n*th))*s/n
G = max(leb(j).b for j in range(J))
d = iv.pi/(2*J)                                     # each angle in [0,pi] is within d of the grid
bound = (iv.mpf(G)/(1 - (n - 1)*d)).b
rivlin = (2/iv.pi*iv.log(24) + 1).b
print("  grid maximum G <=", mp.nstr(mp.mpf(G), 12), "  (2/pi) ln 24 + 1 <=", mp.nstr(mp.mpf(rivlin), 12))
print("  (2/pi) ln 25 + 1 <=", mp.nstr(mp.mpf((2/iv.pi*iv.log(25) + 1).b), 12))
say("Lambda (24 nodes, degree 23) <= 3.1", bound < 3.1, "certified upper bound " + mp.nstr(mp.mpf(bound), 12))

# --- 2. E0 (certified) ------------------------------------------------------------------------
TT = iv.mpf(5)/2; rho = TT + iv.sqrt(TT*TT - 1); R = rho**24
E0 = 2*(TT/(TT - 1))/(R - 1/R)
print("  exact E0 in", E0, "  rho in", rho)
say("exact E0 <= value used by the code, 1.556053183645436e-16", E0.b <= iv.mpf("1.556053183645436e-16").a)
say("32-gon of vertex radius 2.52 has apothem > 2.5", (iv.mpf("2.52")*iv.cos(iv.pi/32)).a > 2.5)

# --- 3. Kerr-de Sitter metric, inverse metric, wave operator, time functions (symbolic) -------
r, a, h, M, th, w, m = sy.symbols("r a h M theta omega m", positive=True); s2 = sy.sin(th)**2
X = 1 + h*a**2; Dt = 1 + h*a**2*sy.cos(th)**2; RR = r**2 + a**2; D = RR*(1 - h*r**2) - 2*M*r; r2 = r**2 + a**2*sy.cos(th)**2
c1 = sy.Matrix([1, 0, 0, -a*s2]); c2 = sy.Matrix([a, 0, 0, -RR])             # order t, r, theta, phi
g = -D/(r2*X**2)*c1*c1.T + Dt*s2/(r2*X**2)*c2*c2.T + sy.diag(0, r2/D, r2/Dt, 0)
L = sy.Matrix([RR, 0, 0, a]); A = sy.Matrix([a*s2, 0, 0, 1])
gi = (sy.diag(0, D, Dt, 0) + X**2/(Dt*s2)*A*A.T - X**2/D*L*L.T)/r2
Z = (g*gi - sy.eye(4)).applyfunc(sy.simplify); say("inverse metric identity", Z == sy.zeros(4))
say("det g = -(rho^2 sin/Xi^2)^2", sy.simplify(g.det() + (r2*sy.sin(th)/X**2)**2) == 0)
kv = sy.Matrix([-w, 0, 0, m]); q = sy.expand(r2*(kv.T*gi*kv)[0])
K = X*(RR*w - a*m); JJ = X*(m - a*w*s2)
say("separation: rho^2 g^-1(k,k) = J^2/(Delta_theta sin^2) - K^2/Delta", sy.simplify(q - JJ**2/(Dt*s2) + K**2/D) == 0)
b = X*(RR/D - 1); tin = sy.Matrix([1, b, 0, 0]); tout = sy.Matrix([1, -b, 0, 0])
N1 = sy.simplify(r2*(tin.T*gi*tin)[0] - X**2*(D - 2*RR + a**2*s2/Dt))
N2 = sy.simplify(r2*(tout.T*gi*tout)[0] - X**2*(D - 2*RR + a**2*s2/Dt))
say("norm of d tau_in and d(u+Xi r) = Xi^2[Delta-2(r^2+a^2)+a^2 sin^2/Delta_theta]/rho^2", N1 == 0 and N2 == 0)
say("product of the two in the interior", sy.simplify(r2*(tin.T*gi*tout)[0] - (-D*b**2 + X**2*a**2*s2/Dt - X**2*RR**2/D)) == 0)
# metric in the outgoing chart t=u+r*, phi=phi_o+r#
T = sy.eye(4); T[0, 1] = X*RR/D; T[3, 1] = X*a/D
go = (T.T*g*T).applyfunc(lambda e: sy.factor(sy.simplify(e)))
say("outgoing-chart metric has no 1/Delta", all(sy.fraction(sy.together(e))[1].subs({r: 1, a: sy.Rational(1, 2), h: 0, M: sy.Rational(5, 8)}) != 0 for e in go), "g_rr = %s, g_ur = %s" % (go[1, 1], go[0, 1]))

# --- 4. FLOAT: one mode at a = 0.5, exponent and B in the outgoing chart ------------------------
mp.mp.dps = 40; mpf, mpc = mp.mpf, mp.mpc
a_, h_, m_ = mpf("0.5"), mpf("0.02"), 2; w_ = mpc("0.446734971636", "-0.066332683236"); la = mpc("5.1876638439", "0.1210793938"); X_ = 1 + h_*a_**2
def tay(f, x0): return [mp.diff(f, x0, k)/mp.factorial(k) if k else f(x0) for k in range(5)]
def pol_shift(co, x0): return [sum(co[j]*mp.binomial(j, k)*x0**(j - k) for j in range(k, 5)) for k in range(5)]
Dc = [a_**2, mpf(-2), 1 - h_*a_**2, mpf(0), -h_]
Kc = [X_*(a_**2*w_ - a_*m_), 0, X_*w_]
Gc = [mpc(0)]*5
for i in range(3):
    for j in range(3): Gc[i + j] += Kc[i]*Kc[j]
Gc = [Gc[k] - la*Dc[k] for k in range(5)]
rts = sorted(mp.re(z) for z in mp.polyroots(Dc[::-1], maxsteps=200, extraprec=200)); r0, rm, rp, rc = rts
def frob(x0, sgn, T_, N=400):
    """solution (tau)^p(1+...), tau=(r-x0)/T_; returns list c,d,p"""
    Ds, Gs = pol_shift(Dc, x0), pol_shift(Gc, x0); f = [Ds[k + 1]*T_**k for k in range(4)]; GG = [Gs[k]*T_**k for k in range(5)]
    p = sgn*(-1j)*(X_*((x0**2 + a_**2)*w_ - a_*m_))/Ds[1]; c, dd = [mpc(1)], [f[0]*p]
    for k in range(1, N):
        e = f[0]*(p + k); x = -sum(f[j]*(p + k - j)*c[k - j] for j in range(1, 4) if j <= k)
        y = -sum(f[j]*(p + k - j)*dd[k - j] for j in range(1, 4) if j <= k) - sum(GG[j]*c[k - j] for j in range(1, 5) if j <= k)
        det = f[0]**2*k*(k + 2*p); c.append((e*x + y)/det); dd.append((e*y - GG[0]*x)/det)
    return c, dd, p
def ev(sol, tau): return mp.polyval(sol[0][::-1], tau), mp.polyval(sol[1][::-1], tau)
mid = (rm + rp)/2; Tp, Tm = mid - rp, mid - rm
Rin = frob(rp, +1, Tp); Rs = frob(rm, -1, Tm); Rn = frob(rm, +1, Tm)
ui, wi = ev(Rin, 1); us, ws = ev(Rs, 1); un, wn = ev(Rn, 1)
Wm = ui*ws - us*wi; Wn = un*ws - us*wn; B = Wm/Wn; kp = pol_shift(Dc, rm)[1]/(2*X_*(rm**2 + a_**2)); beta = w_.imag/kp
print("  roots", [mp.nstr(x, 10) for x in rts], " convergence ratio", mp.nstr(mpf(max(abs(Tp/(rp - rm)), abs(Tm/(rm - r0)))), 5))
s_exp = Rn[2] - Rs[2]
print("  FLOAT beta =", mp.nstr(beta, 12), " s =", mp.nstr(s_exp, 12), " |W| =", mp.nstr(abs(Wm), 8), " |B| =", mp.nstr(abs(B), 8))
say("FLOAT Re s = beta and p_smooth has real part -beta/2", abs(s_exp.real - beta) < 1e-30 and abs(Rs[2].real + beta/2) < 1e-30)
say("FLOAT 0 < beta < 1/2 and B != 0", 0 < beta < 0.5 and abs(B) > 1e-3)
# mode factor in the outgoing chart: R exp(-i int K/Delta) = [A(1+..)+B tau^s(1+..)] analytic; measure derivative slope
Aco = (ui*wn - un*wi)/(us*wn - un*ws)
def sing(tau): return B*tau**s_exp*mp.polyval(Rn[0][::-1], tau) + Aco*mp.polyval(Rs[0][::-1], tau)
def slope(t): return (mp.log(abs(mp.diff(sing, t, h=t*mpf(10)**-12))) - mp.log(abs(mp.diff(sing, 2*t, h=t*mpf(10)**-12))))/mp.log(0.5)
sl = slope(mpf(10)**-12); say("FLOAT derivative in the outgoing chart grows like x^(beta-1)", abs(sl - (beta - 1)) < 1e-3, "measured %s, expected %s" % (mp.nstr(sl, 8), mp.nstr(beta - 1, 8)))

# --- 5. FLOAT: the tail lemma of step() on real coefficients, far beyond n=N ---------------------
def tail_test(D, Gg, isf, p, c, d, rho, N):
    af = abs(D[1] if isf else D[0]); G0 = abs(Gg[0])
    if isf:
        s = sum(abs(D[k + 1])*rho**k for k in (1, 2, 3))/af; gg = sum(abs(Gg[k])*rho**k for k in range(1, 5)); P = abs(p); mm = N + 1 + P
        qd = (N + 1)*(N + 1 - 2*P); sr = s*mm**2/qd; eta = mpf("1.01")*mm*(gg + G0*s)/(af*qd)/(1 - sr)
        t = [qd > 0, sr < 1, mm*(gg + G0*s)/(af*qd) + sr*eta <= eta, sr + (gg + af*s*eta*mm)/(af**2*qd) <= 1]
    else:
        s = sum(abs(D[k])*rho**k for k in range(1, 5))/af; gg = sum(abs(Gg[k])*rho**k for k in range(5)); aq = af*(N + 1)
        eta = mpf("1.01")*rho*gg/aq/(1 - s); t = [s < 1, rho*gg/aq + s*eta <= eta, eta*rho/aq + s <= 1]
    C = max(max(abs(c[k])*rho**k, abs(d[k])*rho**k/eta) for k in range(N - 7, N + 1))
    worst = max(max(abs(c[k])*rho**k, abs(d[k])*rho**k/eta) for k in range(N + 1, len(c)))/C
    tail = sum(abs(c[k]) for k in range(N + 1, len(c))); return all(t), worst, tail/(C*rho**-(N + 1)/(1 - 1/rho))
Tq = (rp - rm)/8; Ds, Gs = pol_shift(Dc, rm), pol_shift(Gc, rm); f = frob(rm, 1, Tq); DF = [Ds[k]*Tq**(k - 1) for k in range(5)]; GF = [Gs[k]*Tq**k for k in range(5)]
x = tail_test(DF, GF, True, f[2], f[0], f[1], mpf(3), 56); say("FLOAT Frobenius tail bound, n = 57..399", x[0] and x[1] <= 1 and x[2] <= 1, "tests hold, worst ratio %s, tail/bound %s" % (mp.nstr(x[1], 4), mp.nstr(x[2], 4)))
Ds, Gs = pol_shift(Dc, mid), pol_shift(Gc, mid); Tq = (rp - rm)/10; DF = [Ds[0]/Tq] + [Ds[k]*Tq**(k - 1) for k in range(1, 5)]; GF = [Gs[k]*Tq**k for k in range(5)]
c, d = [mpc(1)], [mpc("0.3", "0.2")]
for k in range(1, 400):
    cx = d[k - 1] - sum((k - j)*DF[j]*c[k - j] for j in range(1, 5) if j < k)
    dx = -sum((k - j)*DF[j]*d[k - j] for j in range(1, 5) if j < k) - sum(GF[j]*c[k - 1 - j] for j in range(5) if j <= k - 1)
    c.append(cx/(k*DF[0])); d.append(dx/(k*DF[0]))
x = tail_test(DF, GF, False, 0, c, d, mpf(3), 56); say("FLOAT regular tail bound, n = 57..399", x[0] and x[1] <= 1 and x[2] <= 1, "tests hold, worst ratio %s, tail/bound %s" % (mp.nstr(x[1], 4), mp.nstr(x[2], 4)))
print("ALL PASS" if ok else "SOME CHECK FAILED"); raise SystemExit(0 if ok else 1)
