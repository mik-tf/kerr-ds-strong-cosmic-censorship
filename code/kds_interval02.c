/* kds_interval02.c
 * Standalone C99 interval certificate on a REAL INTERVAL of spins: for every real a in the tiled
 * range, a scalar (s=0) quasinormal mode of Kerr-de Sitter with 0 < beta = -Im(w)/kappa_- < 1/2
 * and a nonzero nonsmooth coefficient W at the Cauchy horizon.
 * Units M=1, h=Lambda/3=1/50, Xi=1+h a^2, field e^{-i w t + i m phi} R(r) S(z), z=cos(theta).
 *
 *   radial : D(D R')' + (K^2 - lam D) R = 0, D=(r^2+a^2)(1-h r^2)-2r, K=Xi((r^2+a^2)w-am)
 *   angular: P(P S')' + (lam P - J^2) S = 0, P=(1-z^2)(1+h a^2 z^2), J=Xi(m-a w(1-z^2))
 *
 * Parameter: x=r_+, with a^2 = 2x/(1-h x^2) - x^2 (rational; no square-root branch at extremality).
 * A patch is x = x0 + del*t, -1<=t<=1.  Centre curves w_c(t), lam_c(t) are fixed polynomials.
 * G(t,u,v) = (F1,F2)(x(t), w_c(t)+u, lam_c(t)+v) is analytic on {t in a 32-gon containing |t|<=T}
 * x {|u|,|v|<=R}.  Values at the 24 Chebyshev nodes plus a crude sup on the polygon boundary give,
 * by the Hermite remainder, bounds valid for EVERY real t in [-1,1]: no parameter box is ever
 * pushed through a difference quotient.  See Section 3 of the paper for the lemmas.
 *
 * Arithmetic: binary64, rounding upward for the whole run, intervals stored as (-lo, hi).
 *
 * Options: x0= x1= start and stop values of r_+ (exact binary fractions), or a0= a1= in spin;
 * seed=Re w,Im w,Re lam,Im lam (uncertified start), del= first half step in r_+, bmax= the upper
 * bound demanded of beta (default 0.5), m=, odd=, nsub=, rf=, noW, diag, -v.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fenv.h>

static int bad = 0;                 /* sticky failure flag */
typedef struct { double n, h; } I;  /* [-n, h] */
typedef struct { I r, i; } C;       /* rectangle */
typedef struct { double x, y; } Z;  /* HEURISTIC complex double */

static double mx(double a, double b) { return a > b ? a : b; }
static double mn(double a, double b) { return a < b ? a : b; }
static double ab(double a) { return a < 0 ? -a : a; }

/* ---------- real intervals ---------- */
static I pt(double x) { I r; r.n = -x; r.h = x; return r; }
static I iv(double a, double b) { I r; r.n = -a; r.h = b; if (!(a <= b)) bad = 1; return r; }
static double lo(I a) { return -a.n; }
static I add(I a, I b) { I r; r.n = a.n + b.n; r.h = a.h + b.h; return r; }
static I neg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I sub(I a, I b) { return add(a, neg(b)); }
static I mul(I a, I b) {
    I r; double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = mx(mx(an * bn, ah * bh), mx((-an) * bh, ah * (-bn)));
    r.n = mx(mx(an * (-bn), (-ah) * bh), mx(an * bh, ah * bn));
    if (!(r.h <= 1e300) || !(r.n <= 1e300)) bad = 1;
    return r;
}
static I inv(I a) {
    I r;
    if (!(-a.n > 0 || a.h < 0)) { bad = 1; r.n = r.h = 1e300; return r; }
    r.h = 1.0 / (-a.n); r.n = (-1.0) / a.h;
    if (!(r.h <= 1e300) || !(r.n <= 1e300)) bad = 1;
    return r;
}
static I dv(I a, I b) { return mul(a, inv(b)); }
static I sq(I a) {
    I r; double l = -a.n, h = a.h, m = mx(ab(l), ab(h)), s = mn(ab(l), ab(h));
    r.h = m * m; r.n = (l <= 0 && h >= 0) ? 0.0 : (-s) * s;
    if (!(r.h <= 1e300)) bad = 1;
    return r;
}
static I rat(double p, double q) { return dv(pt(p), pt(q)); }  /* p,q exact integers */
static double mag(I a) { return mx(ab(a.n), ab(a.h)); }
static double mid(I a) { return 0.5 * (a.h - a.n); }
/* square root, upward-tested enclosure */
static double nsqrt(double x) { /* HEURISTIC Newton iteration */
    double y; int k; if (!(x > 0)) return 0;
    y = x > 1 ? x : 1; for (k = 0; k < 200; k++) { double z = 0.5 * (y + x / y); if (ab(z - y) <= 1e-16 * z) break; y = z; }
    return y;
}
static double sqrtup(double x) { /* y with y*y >= x */
    double y, e; if (!(x > 0)) return 0;
    if (!(x < 1e300)) { bad = 1; return x; }
    y = nsqrt(x); e = 1e-16 * y;
    for (;;) { double s = -((-y) * y); if (s >= x) return y; y += e; e *= 2; } /* s = y*y rounded down */
}
static I isqrt(I a) {
    I r; double x = lo(a), y, e; if (!(x > 1e-200 && a.h < 1e300)) { bad = 1; return pt(0); }
    r.h = sqrtup(a.h);
    y = nsqrt(x); e = 1e-16 * y; while (!(y * y <= x)) { y = -((-y) + e); e *= 2; }
    r.n = -y; return r;
}

/* ---------- complex rectangles ---------- */
static C cc(I a, I b) { C r; r.r = a; r.i = b; return r; }
static C cre(I a) { return cc(a, pt(0)); }
static C cadd(C a, C b) { return cc(add(a.r, b.r), add(a.i, b.i)); }
static C csub(C a, C b) { return cc(sub(a.r, b.r), sub(a.i, b.i)); }
static C cmul(C a, C b) { return cc(sub(mul(a.r, b.r), mul(a.i, b.i)), add(mul(a.r, b.i), mul(a.i, b.r))); }
static C cs(I a, C b) { return cc(mul(a, b.r), mul(a, b.i)); }
static I cabs2(C a) { return add(sq(a.r), sq(a.i)); }
static double cmag(C a) { double x = mag(a.r), y = mag(a.i); return sqrtup(x * x + y * y); }
/* 1/z about the midpoint c: |1/z - 1/c| <= rho/(|c|(|c|-rho)) */
static C cinv(C z) {
    double x = mid(z.r), y = mid(z.i), rx, ry, rho, m; C c = cc(pt(x), pt(y)); I d = cabs2(c), t; C o;
    if (!(lo(d) > 0)) { bad = 1; return z; }
    rx = mx(z.r.h - x, z.r.n + x); ry = mx(z.i.h - y, z.i.n + y); rho = sqrtup(rx * rx + ry * ry);
    m = lo(isqrt(d)); t = sub(pt(m), pt(rho));
    if (!(lo(t) > 0)) { bad = 1; return z; }
    o = cc(dv(c.r, d), dv(neg(c.i), d)); rho = dv(pt(rho), mul(pt(m), t)).h;
    o.r.n += rho; o.r.h += rho; o.i.n += rho; o.i.h += rho; return o;
}
/* ---------- end of the P43 core ---------- */
#define NR 56            /* radial series length */
#define NA 110           /* angular series length */
#define NX 110
#define NC 24            /* Chebyshev nodes */
#define DG 12            /* degree of the centre curves */
#define TT 2.5           /* radius of the t-disc */
#define MS 200
static double dmul(double a, double b) { return -((-a) * b); }            /* product rounded down */
static double dsub(double a, double b) { return -(b - a); }               /* a-b rounded down */
static double cmin(C a) { I s = cabs2(a); return lo(s) > 0 ? lo(isqrt(s)) : 0; } /* <= |a| */
static C cw(C a, double e) { I b = iv(-e, e); return cc(add(a.r, b), add(a.i, b)); }
static C cp(double x) { return cre(pt(x)); }
static C czero(void) { return cp(0); }
static C cneg(C a) { return cc(neg(a.r), neg(a.i)); }
static C csc(double s, C a) { return cs(pt(s), a); }
static C csq(C a) { return cc(sub(sq(a.r), sq(a.i)), mul(pt(2), mul(a.r, a.i))); }
static C cdv(C a, C b) { return cmul(a, cinv(b)); }
static C ctr(C a) { return cc(pt(mid(a.r)), pt(mid(a.i))); }
static int sub_i(I a, I b) { return lo(a) >= lo(b) && a.h <= b.h; }
static int sub_c(C a, C b) { return sub_i(a.r, b.r) && sub_i(a.i, b.i); }

typedef struct { C u, w; } S2;                                             /* value, D*derivative */
/* One power-series step.  D[k] = coefficient k of Delta(T tau)/T, G[k] = coefficient k of
   G(T tau).  frob: D[0]=0 exactly, solution tau^p (1+...); otherwise initial data `in`.
   Returns the series value at tau=1.  Same recurrences and tail lemma as the real case, with complex D. */
static S2 step(const C *D, const C *G, int frob, C p, S2 in, double rho, int N) {
    static C c[NX + 1], d[NX + 1]; int n, k; S2 o; C f0 = frob ? D[1] : D[0], i0 = cinv(f0), f2 = csq(f0);
    double s = 0, g = 0, rp = 1, af = cmin(f0), afu = cmag(f0), eta, Cc = 0, q, G0 = cmag(G[0]), tail;
    if (!(af > 0)) { bad = 1; af = 1; }
    if (frob) { c[0] = cp(1); d[0] = cmul(f0, p); } else { c[0] = in.u; d[0] = in.w; }
    for (n = 1; n <= N; n++) {
        C X = czero(), Y = czero();
        if (frob) {
            C e = cmul(f0, cadd(p, cp(n))), id = cinv(cmul(csc(n, f2), cadd(cadd(p, p), cp(n))));
            for (k = 1; k <= 4 && k <= n; k++) {
                if (k <= 3) { C f = cmul(D[k + 1], cadd(p, cp(n - k))); X = csub(X, cmul(f, c[n - k])); Y = csub(Y, cmul(f, d[n - k])); }
                Y = csub(Y, cmul(G[k], c[n - k]));
            }
            c[n] = cmul(cadd(cmul(e, X), Y), id); d[n] = cmul(csub(cmul(e, Y), cmul(G[0], X)), id);
        } else {
            C ii = cs(inv(pt(n)), i0); X = d[n - 1];
            for (k = 1; k <= 4 && k < n; k++) { C f = csc(n - k, D[k]); X = csub(X, cmul(f, c[n - k])); Y = csub(Y, cmul(f, d[n - k])); }
            for (k = 0; k <= 4 && k <= n - 1; k++) Y = csub(Y, cmul(G[k], c[n - 1 - k]));
            c[n] = cmul(ii, X); d[n] = cmul(ii, Y);
        }
    }
    if (!(rho > 1)) { bad = 1; rho = 2; }
    for (k = 1; k <= 4; k++) { rp *= rho; g += cmag(G[k]) * rp; if (!frob) s += cmag(D[k]) * rp / af; else if (k <= 3) s += cmag(D[k + 1]) * rp / af; }
    if (frob) {
        double P = cmag(p), m = (N + 1) + P, qd = dmul(-(2 * P - (N + 1)), N + 1), sr, e1, aq = dmul(af, qd), a2q = dmul(dmul(af, af), qd);
        if (!(qd > 0 && aq > 0 && a2q > 0)) { bad = 1; qd = aq = a2q = 1; }
        sr = s * (m * m / qd); e1 = -(sr - 1); if (!(e1 > 0)) { bad = 1; e1 = 1; }
        eta = 1.01 * (m * (g + G0 * s) / aq) / e1 + 1e-30;
        if (!(m * (g + G0 * s) / aq + sr * eta <= eta)) bad = 1;
        if (!(sr + (g + afu * s * eta * m) / a2q <= 1)) bad = 1;
    } else {
        double aq = dmul(af, N + 1), e1 = -(s - 1); if (!(e1 > 0)) { bad = 1; e1 = 1; }
        g += G0; eta = 1.01 * (rho * g / aq) / e1 + 1e-30;
        if (!(rho * g / aq + s * eta <= eta)) bad = 1;
        if (!(eta * rho / aq + s <= 1)) bad = 1;
    }
    { double ie = 1 / eta; rp = 1; for (n = 1; n <= N; n++) { rp *= rho; if (n > N - 8) { Cc = mx(Cc, cmag(c[n]) * rp); Cc = mx(Cc, cmag(d[n]) * rp * ie); } } }
    q = 1 / rho; tail = Cc; for (n = 0; n <= N; n++) tail *= q;
    { double e1 = -(q - 1); if (!(e1 > 0)) { bad = 1; e1 = 1; } tail /= e1; }
    if (!(tail < 1e200) || !(eta < 1e200)) bad = 1;
    o.u = o.w = czero(); for (n = N; n >= 0; n--) { o.u = cadd(o.u, c[n]); o.w = cadd(o.w, d[n]); }
    o.u = cw(o.u, tail); o.w = cw(o.w, tail * eta); return o;
}
/* HEURISTIC: radius at which sum_{k>j} |D_k/D_j| x^(k-j) reaches s0 (the tests in step decide) */
static double hrho(const C *D, int j, double s0) {
    double a = 0, b = 64, A[5]; int it, k;
    for (k = 0; k <= 4; k++) A[k] = cmag(D[k]);
    A[j] = cmin(D[j]);
    for (it = 0; it < 40; it++) { double x = 0.5 * (a + b), s = 0, rp = 1;
        for (k = j + 1; k <= 4; k++) { rp *= x; s += A[k] * rp; } if (s > s0 * A[j]) b = x; else a = x; }
    return a;
}
static void scale(const C *D, const C *G, C T, C *D1, C *G1) {
    C q = cp(1); int k; D1[0] = cmul(D[0], cinv(T));
    for (k = 1; k <= 4; k++) { D1[k] = cmul(D[k], q); q = cmul(q, T); }
    q = cp(1); for (k = 0; k <= 4; k++) { G1[k] = cmul(q, G[k]); q = cmul(q, T); }
}
/* Error frame: y = c + Q e, point data c and Q, |e_j| <= r[j]. */
typedef struct { C c[2], Q[2][2]; double r[2]; } Fr;
static void reframe(Fr *f, C z[2], C B[2][2], const double *r) {
    C Q[2][2], V[2][2], id, dz[2]; double n0, n1, q[2]; int i, j, k, b;
    for (j = 0; j < 2; j++) q[j] = (cmag(B[0][j]) + cmag(B[1][j])) * r[j];
    b = q[1] > q[0]; n0 = cmag(ctr(B[0][b])); n1 = cmag(ctr(B[1][b]));
    if (!(n0 + n1 > 0)) { Q[0][0] = cp(1); Q[1][0] = czero(); }
    else { I t = inv(pt(sqrtup(n0 * n0 + n1 * n1))); Q[0][0] = ctr(cs(t, ctr(B[0][b]))); Q[1][0] = ctr(cs(t, ctr(B[1][b]))); }
    Q[0][1] = cc(neg(Q[1][0].r), Q[1][0].i); Q[1][1] = cc(Q[0][0].r, neg(Q[0][0].i));
    id = cinv(csub(cmul(Q[0][0], Q[1][1]), cmul(Q[0][1], Q[1][0])));
    V[0][0] = cmul(Q[1][1], id); V[1][1] = cmul(Q[0][0], id);
    V[0][1] = cneg(cmul(Q[0][1], id)); V[1][0] = cneg(cmul(Q[1][0], id));
    for (i = 0; i < 2; i++) { f->c[i] = ctr(z[i]); dz[i] = csub(z[i], f->c[i]); }
    for (i = 0; i < 2; i++) { double t = cmag(cadd(cmul(V[i][0], dz[0]), cmul(V[i][1], dz[1])));
        for (j = 0; j < 2; j++) t += cmag(cadd(cmul(V[i][0], B[0][j]), cmul(V[i][1], B[1][j]))) * r[j];
        f->r[i] = t; for (k = 0; k < 2; k++) f->Q[i][k] = Q[i][k]; }
}

/* ---------- geometry as a function of x = r_+ ---------- */
/* e[j][1..4]: Delta(r_j + s) = e1 s + e2 s^2 + e3 s^3 + e4 s^4, j = 1 (r_-), 2 (r_+), 3 (r_c).
   q[j] = r_j - x. */
typedef struct { C x, a, a2, Xi, r[4], q[4], e[4][5]; int m, odd; } Geo;
static I HH;
static C cub(const C *e, C s) { return cadd(e[1], cmul(s, cadd(e[2], cmul(s, cadd(e[3], cmul(s, e[4])))))); }
static C dcub(const C *e, C s) { return cadd(e[2], cmul(s, cadd(csc(2, e[3]), csc(3, cmul(s, e[4]))))); }
static C a2of(C x) { C x2 = csq(x); return csub(cdv(csc(2, x), csub(cp(1), cs(HH, x2))), x2); }
static C da2of(C x) { C hx2 = cs(HH, csq(x)); return csub(cdv(csc(2, cadd(cp(1), hx2)), csq(csub(cp(1), hx2))), csc(2, x)); }
/* root of the cubic near the heuristic point g: Newton operator maps the box into itself, so the
   box holds exactly one root for every parameter value; it depends analytically on the parameter */
static C root(const C *e, C g) {
    C c = ctr(g), v, B, N; double w; int k;
    for (k = 0; k < 40; k++) { C z = ctr(csub(c, cdv(ctr(cub(e, c)), ctr(dcub(e, c))))); double d = cmag(csub(z, c)); c = z; if (d <= 1e-16 * cmag(c)) break; }
    v = cub(e, c); w = 1.05 * cmag(cdv(v, dcub(e, c))) + 1e-300;
    for (k = 0; k < 12; k++) { B = cw(c, w); N = csub(c, cdv(v, dcub(e, B))); if (bad) return c; if (sub_c(N, B)) return N; w *= 1.5; }
    bad = 1; return c;
}
static void geo(Geo *g, C x, int m, int odd) {
    C c = ctr(x), dx = csub(x, c), one = cp(1), d, s; int j, k; double y;
    g->x = x; g->m = m; g->odd = odd;
    d = da2of(x); g->a2 = cadd(a2of(c), cmul(d, dx));
    y = nsqrt(mid(g->a2.r)); if (!(y > 0 && lo(g->a2.r) > 0)) { bad = 1; return; }
    s = csub(g->a2, cre(sq(pt(y)))); g->a = cadd(cp(y), cdv(s, cw(cp(2 * y), cmag(s) / y)));  /* sqrt with Re>0 */
    g->Xi = cadd(one, cs(HH, g->a2));
    /* D1(x) = -4hx^3+2(1-h a^2)x-2 in centred form */
    { C dD = csub(csub(csc(2, csub(one, cs(HH, g->a2))), cs(HH, csc(12, csq(x)))), cs(HH, csc(2, cmul(x, d))));
      C c0 = csub(csub(csc(2, cmul(csub(one, cs(HH, a2of(c))), c)), cs(HH, csc(4, cmul(c, csq(c))))), cp(2));
      g->e[2][1] = cadd(c0, cmul(dD, dx)); }
    g->e[2][2] = csub(csub(one, cs(HH, g->a2)), cs(HH, csc(6, csq(x)))); g->e[2][3] = cs(HH, csc(-4, x)); g->e[2][4] = cre(neg(HH)); g->e[2][0] = czero();
    g->q[2] = czero(); if (bad) return;
    { double f = nsqrt(1 / mid(HH)); 
      g->q[3] = root(g->e[2], cp(f)); if (bad) return;
      g->q[1] = root(g->e[2], cneg(cdv(ctr(g->e[2][1]), ctr(g->e[2][2]))));  if (bad) return; }
    /* sum of the four roots is 0 */
    for (j = 1; j < 4; j++) g->r[j] = cadd(x, g->q[j]);
    g->r[0] = cneg(cadd(cadd(g->r[1], g->r[2]), g->r[3])); g->q[0] = csub(g->r[0], x);
    for (j = 1; j < 4; j += 2) { C *e = g->e[j], *b = g->e[2], t = g->q[j]; e[0] = czero();
        e[1] = cmul(t, dcub(b, t));                                     /* Delta'(r_j) = q c'(q) */
        e[2] = cadd(b[2], cadd(csc(3, cmul(b[3], t)), csc(6, cmul(b[4], csq(t))))); e[3] = cadd(b[3], csc(4, cmul(b[4], t))); e[4] = b[4]; }
    for (k = 1; k < 4; k++) if (!(cmin(g->e[k][1]) > 0)) bad = 1;
}
/* Station schedules: real offsets from each horizon, fixed for a whole patch.  Leg 0: r_+ to
   x+e1; 1: r_c to x+e1; 2: r_+ to x+e2; 3: r_- to x+e2. */
typedef struct { int n; double s[MS]; } Leg;
static const int LH[4] = {2, 3, 2, 1}, LS[4] = {1, -1, 1, -1};
static Leg lg[4]; static double ex[2]; static double FRAC = 0.42;
static void shiftD(const C *e, double s, C *D) {
    C S = cp(s), S2_ = cre(sq(pt(s)));
    D[0] = cmul(S, cub(e, S)); D[1] = cadd(e[1], cadd(csc(2, cmul(e[2], S)), cadd(csc(3, cmul(e[3], S2_)), csc(4, cmul(e[4], cmul(S2_, S))))));
    D[2] = cadd(e[2], cadd(csc(3, cmul(e[3], S)), csc(6, cmul(e[4], S2_)))); D[3] = cadd(e[3], csc(4, cmul(e[4], S))); D[4] = e[4];
}
static void mklegs(const Geo *g) { /* HEURISTIC schedule from the centre geometry */
    int l, k; ex[0] = 0.5 * mid(g->q[3].r); ex[1] = 0.5 * mid(g->q[1].r);
    { float f = (float)ex[0]; ex[0] = f; f = (float)ex[1]; ex[1] = f; }
    for (l = 0; l < 4; l++) { const C *e = g->e[LH[l]]; double end = ex[l / 2] - mid(g->q[LH[l]].r), dir = end > 0 ? 1 : -1, L = ab(end), s; C D[5];
        s = FRAC * hrho(e, 1, 0.6); k = 0; if (s > 0.6 * L) s = 0.6 * L; lg[l].s[k++] = dir * s;
        for (;;) { double st; shiftD(e, dir * s, D); st = FRAC * hrho(D, 0, 0.6); if (st >= L - s) break; s += st; { float f = (float)s; s = f; } if (k >= MS || !(st > 0)) { bad = 1; break; } lg[l].s[k++] = dir * s; }
        lg[l].n = k; }
}
static S2 shoot(const Geo *g, C w, C lam, int l) {
    int hz = LH[l], i, j, n; const C *e = g->e[hz]; C D[5], D1[5], G[5], G1[5], k[3], k1[3], p, T, z[2], B[2][2]; S2 y; Fr f; double r0[2] = {0, 0};
    const S2 e0 = {cp(1), czero()}, e1 = {czero(), cp(1)};
    k[0] = cmul(g->Xi, csub(cmul(cadd(csq(g->r[hz]), g->a2), w), csc(g->m, g->a))); k[2] = cmul(g->Xi, w); k[1] = csc(2, cmul(k[2], g->r[hz]));
    p = cdv(k[0], e[1]); p = LS[l] > 0 ? cc(p.i, neg(p.r)) : cc(neg(p.i), p.r);              /* -+ i K/Delta' */
    for (n = 0; n <= lg[l].n; n++) { C K[3], end = n < lg[l].n ? cp(lg[l].s[n]) : csub(cp(ex[l / 2]), g->q[hz]); double s = n ? lg[l].s[n - 1] : 0, rh;
        T = csub(end, cp(s)); k1[0] = cadd(k[0], csc(s, cadd(k[1], csc(s, k[2])))); k1[1] = cadd(k[1], csc(s, csc(2, k[2]))); k1[2] = k[2]; K[0] = k1[0]; K[1] = k1[1]; K[2] = k1[2];
        if (n) shiftD(e, s, D); else for (i = 0; i < 5; i++) D[i] = e[i];
        for (i = 0; i < 5; i++) G[i] = cneg(cmul(lam, D[i]));
        for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) G[i + j] = cadd(G[i + j], cmul(K[i], K[j]));
        rh = hrho(D, n ? 0 : 1, 0.6) / cmag(T); scale(D, G, T, D1, G1);
        if (!n) { D1[0] = czero(); y.u = y.w = czero(); y = step(D1, G1, 1, p, y, rh, NR); z[0] = y.u; z[1] = y.w;
            B[0][0] = B[1][1] = cp(1); B[0][1] = B[1][0] = czero(); reframe(&f, z, B, r0); }
        else { S2 a = step(D1, G1, 0, p, e0, rh, NR), b = step(D1, G1, 0, p, e1, rh, NR); C M[2][2];
            M[0][0] = a.u; M[1][0] = a.w; M[0][1] = b.u; M[1][1] = b.w;
            for (i = 0; i < 2; i++) { z[i] = cadd(cmul(M[i][0], f.c[0]), cmul(M[i][1], f.c[1]));
                for (j = 0; j < 2; j++) B[i][j] = cadd(cmul(M[i][0], f.Q[0][j]), cmul(M[i][1], f.Q[1][j])); }
            r0[0] = f.r[0]; r0[1] = f.r[1]; reframe(&f, z, B, r0); }
        if (bad) break;
    }
    y.u = cw(f.c[0], cmag(f.Q[0][0]) * f.r[0] + cmag(f.Q[0][1]) * f.r[1]);
    y.w = cw(f.c[1], cmag(f.Q[1][0]) * f.r[0] + cmag(f.Q[1][1]) * f.r[1]);
    if (!(cmag(y.u) < 1e100 && cmag(y.w) < 1e100)) bad = 1;
    return y;
}
static C wron(S2 a, S2 b) { return csub(cmul(a.u, b.w), cmul(b.u, a.w)); }
static C F1(const Geo *g, C w, C lam) { return wron(shoot(g, w, lam, 0), shoot(g, w, lam, 1)); }
static C FW(const Geo *g, C w, C lam) { return wron(shoot(g, w, lam, 2), shoot(g, w, lam, 3)); }
static C F2(const Geo *g, C w, C lam) { /* centre z=1, t=1-z, evaluated at t=1 */
    C al = cs(HH, g->a2), D[5], G[5], J[3]; S2 y; int i, j;
    D[0] = czero(); D[1] = csc(2, g->Xi); D[2] = cneg(cadd(g->Xi, csc(4, al))); D[3] = csc(4, al); D[4] = cneg(al);
    J[0] = csc(g->m, g->Xi); J[2] = cmul(cmul(g->Xi, g->a), w); J[1] = csc(-2, J[2]);
    for (i = 0; i < 5; i++) G[i] = cmul(D[i], lam);
    for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) G[i + j] = csub(G[i + j], cmul(J[i], J[j]));
    y.u = y.w = czero(); y = step(D, G, 1, cp(0.5 * g->m), y, hrho(D, 1, 0.85), NA);
    return g->odd ? y.u : y.w;
}

/* ---------- patch machinery ---------- */
#define NE 32                                /* polygon edges */
#define LEB 3.1                              /* >= 1+(2/pi) ln 24, Lebesgue constant */
static I tn[NC];                             /* Chebyshev nodes, enclosures */
static double vx[NE], vy[NE];                /* polygon vertices */
static double E0;                            /* interpolation remainder factor */
/* cos and sin of k pi/48, 0 <= k <= 24, by half-angle formulas without cancellation */
static I cosq(int k);
static I sinq(int k) { return k == 8 ? pt(0.5) : k == 24 ? pt(1) : k > 12 ? cosq(24 - k) : dv(sinq(2 * k), mul(pt(2), cosq(k))); }
static I cosq(int k) { return k == 16 ? pt(0.5) : k == 24 ? pt(0) : k > 12 ? sinq(24 - k) : isqrt(dv(add(pt(1), cosq(2 * k)), pt(2))); }
static void tables(void) {
    I c, s, co, t; int j;
    for (j = 0; j < NC / 2; j++) tn[j] = cosq(2 * j + 1);
    for (j = 0; j < NC / 2; j++) tn[NC - 1 - j] = neg(tn[j]);
    c = isqrt(pt(0.5)); for (j = 0; j < 3; j++) c = isqrt(dv(add(pt(1), c), pt(2)));  /* cos(pi/32) */
    s = isqrt(sub(pt(1), sq(c)));
    { double C1 = mid(c), S1 = mid(s), C2 = C1 * C1 - S1 * S1, S2_ = 2 * C1 * S1, x = 2.52 * C1, y = 2.52 * S1, u;
      for (j = 0; j < NE; j++) { vx[j] = x; vy[j] = y; u = x * C2 - y * S2_; y = x * S2_ + y * C2; x = u; } }
    for (j = 0; j < NE; j++) { int k = (j + 1) % NE; I cr, dx = sub(pt(vx[k]), pt(vx[j])), dy = sub(pt(vy[k]), pt(vy[j]));
        cr = sub(mul(pt(vx[j]), pt(vy[k])), mul(pt(vy[j]), pt(vx[k])));    /* edge at distance >= T */
        if (!(lo(sub(cr, mul(pt(TT), isqrt(add(sq(dx), sq(dy)))))) > 0)) bad = 1; }
    t = add(pt(TT), isqrt(sub(sq(pt(TT)), pt(1)))); co = pt(1); for (j = 0; j < NC; j++) co = mul(co, t);
    co = dv(mul(pt(2), dv(pt(TT), sub(pt(TT), pt(1)))), sub(co, inv(co))); E0 = co.h;
}
typedef struct { int n; C c[DG + 1]; } Pol;                                /* Chebyshev series, point coefficients */
static C pev(const Pol *p, C t) { C b1 = czero(), b2 = czero(), b; int k; C t2 = csc(2, t);
    for (k = p->n; k >= 1; k--) { b = cadd(csub(cmul(t2, b1), b2), p->c[k]); b2 = b1; b1 = b; }
    return cadd(csub(cmul(t, b1), b2), p->c[0]); }
static void fit(Pol *p, const C *f, double drop) { int j, k;
    for (k = 0; k <= DG; k++) { C s = czero();
        for (j = 0; j < NC; j++) { double a = 1, b = mid(tn[j]), T = k ? b : 1; int i; for (i = 2; i <= k; i++) { T = 2 * mid(tn[j]) * b - a; a = b; b = T; } s = cadd(s, csc(T, ctr(f[j]))); }
        p->c[k] = ctr(csc((k ? 2.0 : 1.0) / NC, s)); }
    p->n = DG; while (p->n > 1 && cmag(p->c[p->n]) < drop) p->n--; }
typedef struct { double xl, xr, x0, del; Pol w, l; double r, tau, c, R, blo, bhi, W, alo, ahi, kap; } Patch;
static int M_ = 2, ODD_ = 0;
static double BMAX = 0.5;                                                   /* certified strict upper bound on beta */
static int WANTW = 1;
static C xof(const Patch *P, C t) { return cadd(cp(P->x0), csc(P->del, t)); }
static void Fpt(const Geo *g, C w, C l, C *o) { o[0] = F1(g, w, l); o[1] = F2(g, w, l); }
static void jacp(const Geo *g, C w, C l, double d, C J[2][2]) { /* plain central differences */
    C p[2], q[2]; int i; I id = inv(pt(2 * d));
    Fpt(g, cadd(w, cp(d)), l, p); Fpt(g, csub(w, cp(d)), l, q); for (i = 0; i < 2; i++) J[i][0] = cs(id, csub(p[i], q[i]));
    Fpt(g, w, cadd(l, cp(d)), p); Fpt(g, w, csub(l, cp(d)), q); for (i = 0; i < 2; i++) J[i][1] = cs(id, csub(p[i], q[i]));
}
static void inv2(C J[2][2], C A[2][2]) { C e; int i, j; C K[2][2];
    for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) K[i][j] = ctr(J[i][j]);
    e = cinv(ctr(csub(cmul(K[0][0], K[1][1]), cmul(K[0][1], K[1][0]))));
    A[0][0] = ctr(cmul(K[1][1], e)); A[1][1] = ctr(cmul(K[0][0], e)); A[0][1] = ctr(cneg(cmul(K[0][1], e))); A[1][0] = ctr(cneg(cmul(K[1][0], e))); }
/* HEURISTIC point Newton */
static int newton(const Geo *g, C *w, C *l, double d) { int it, k; double last = 1e300;
    C J[2][2], A[2][2], F[2]; *w = ctr(*w); *l = ctr(*l);
    jacp(g, *w, *l, d, J); inv2(J, A); if (bad) return 0;
    for (it = 0; it < 12; it++) { C dw, dl; double s; Fpt(g, *w, *l, F); for (k = 0; k < 2; k++) F[k] = ctr(F[k]);
        dw = cadd(cmul(A[0][0], F[0]), cmul(A[0][1], F[1])); dl = cadd(cmul(A[1][0], F[0]), cmul(A[1][1], F[1]));
        s = cmag(dw) + cmag(dl); if (bad || !(s < 1)) return 0;
        *w = ctr(csub(*w, dw)); *l = ctr(csub(*l, dl)); if (s < 3e-15 || (s < 1e-12 && s > 0.3 * last)) return 1; last = s;
        if (s > 1e-9) { jacp(g, *w, *l, d, J); inv2(J, A); } }
    return 0; }
/* Analyticity on the whole square containing the polygon, for |u|,|v|<=R */
static int analytic(const Patch *P) {
    Geo g; I b = iv(-2.53, 2.53); C t = cc(b, b), w; int l, j; double e;
    geo(&g, xof(P, t), M_, ODD_); if (bad) return 0;
    w = cw(pev(&P->w, t), P->R);
    for (l = 0; l < 4; l++) { int hz = LH[l]; C K = cmul(g.Xi, csub(cmul(cadd(csq(g.r[hz]), g.a2), w), csc(g.m, g.a))), p = cdv(K, g.e[hz][1]), end = csub(cp(ex[l / 2]), g.q[hz]); double ql, qh;
        p = LS[l] > 0 ? cc(p.i, neg(p.r)) : cc(neg(p.i), p.r); p = csc(2, p);
        if (!(lo(p.r) > -1 || lo(p.i) > 0 || p.i.h < 0)) return 0;                     /* n+2p never 0 */
        ql = -mx(0, mx(-lg[l].s[lg[l].n - 1], -lo(end.r))); qh = mx(0, mx(lg[l].s[lg[l].n - 1], end.r.h));
        e = cmag(cc(pt(0), end.i));                                                    /* path hull [ql,qh] x [-e,e] */
        for (j = 0; j < 4; j++) if (j != hz) { C d = csub(j == 2 ? czero() : g.q[j], hz == 2 ? czero() : g.q[hz]);
            if (!(lo(d.r) > qh || d.r.h < ql || lo(d.i) > e || d.i.h < -e)) return 0; } }
    if (!(cmag(cs(HH, g.a2)) < 0.9) || !(cmin(g.Xi) > 0)) return 0;                      /* angular path */
    return !bad;
}
#define FAIL(s) do { *why = s; return 0; } while (0)
static int NSUB = 16;                                                       /* boxes per polygon edge */
static double RF = 8;                                                       /* ball radius / residual */
static int DIAG = 0;
/* box containing piece j of the polygon cut into NE*n pieces: v_k + (v_k+1 - v_k)[i/n,(i+1)/n] */
static C edge(int j, int n) { int k = j / n, i = j % n, q = (k + 1) % NE; I f = iv(i / (double)n, (i + 1) / (double)n);   /* n a power of 2: exact */
    return cc(add(pt(vx[k]), mul(sub(pt(vx[q]), pt(vx[k])), f)), add(pt(vy[k]), mul(sub(pt(vy[q]), pt(vy[k])), f))); }
/* The certificate on one patch.  seed: approximate (w,lam) at t=+1 side and slopes per unit x. */
static int patch(Patch *P, C sw, C sl, C *dw, C *dl, double sx, const char **why) {
    static C fw[NC], fl[NC], Wj[NC]; Geo g; int j, i, k, b; C J[2][2], A[2][2], A3[3][2][2], F[2], pw = sw, plm = sl; double px = sx, d, MW = 0, y[2] = {0, 0}, cm[2] = {0, 0}, DW[2] = {0, 0}, SA[2], er, Rr, tau, qres = 0, qsup = 0, W0; Pol Q;
    bad = 0; P->x0 = 0.5 * (P->xl + P->xr); P->del = 0.5 * (P->xr - P->xl);
    { I u = add(pt(P->x0), pt(P->del)), v = sub(pt(P->x0), pt(P->del)); if (!(lo(u) == P->xr && u.h == P->xr && lo(v) == P->xl && v.h == P->xl)) FAIL("grid"); }
    geo(&g, cp(P->x0), M_, ODD_); if (bad) FAIL("geo0"); mklegs(&g); if (bad) FAIL("legs");
    P->kap = mid(cdv(g.e[1][1], csc(2, cmul(g.Xi, cadd(csq(g.r[1]), g.a2)))).r); P->kap = ab(P->kap);
    P->R = P->kap * 2e-3; if (P->R > 1e-4) P->R = 1e-4;
    d = P->R / 16384;
    for (j = 0; j < NC; j++) { double x = P->x0 + P->del * mid(tn[j]); C w = cadd(pw, csc(x - px, *dw)), l = cadd(plm, csc(x - px, *dl));
        geo(&g, cp(x), M_, ODD_); if (bad || !newton(&g, &w, &l, d)) FAIL("newton");
        if (px != x) { *dw = ctr(csc(1 / (x - px), csub(w, pw))); *dl = ctr(csc(1 / (x - px), csub(l, plm))); }
        pw = w; plm = l; px = x; fw[j] = w; fl[j] = l; }
    fit(&P->w, fw, 2e-15); fit(&P->l, fl, 2e-15);
    if (!analytic(P)) FAIL("analytic");
    /* preconditioner A(t) = A0 + A1 t + A2 t^2, point coefficients, fitted to the inverse Jacobians at t = -1, 0, 1 */
    for (k = 0; k < 3; k++) { C t = cp(k - 1); geo(&g, ctr(xof(P, t)), M_, ODD_); jacp(&g, ctr(pev(&P->w, t)), ctr(pev(&P->l, t)), d, J); inv2(J, A3[k]); if (bad) FAIL("A"); }
    for (i = 0; i < 2; i++) for (b = 0; b < 2; b++) { C m = A3[0][i][b], z = A3[1][i][b], q = A3[2][i][b];
        A3[0][i][b] = z; A3[1][i][b] = ctr(csc(0.5, csub(q, m))); A3[2][i][b] = ctr(csub(csc(0.5, cadd(q, m)), z)); }
#define PREC(t) for (i = 0; i < 2; i++) for (b = 0; b < 2; b++) A[i][b] = cadd(A3[0][i][b], cmul(t, cadd(A3[1][i][b], cmul(t, A3[2][i][b]))))
    /* SA = sup over the polygon boundary times the (u,v) box of the rows of A(t) F */
    SA[0] = SA[1] = 0;
    for (j = 0; j < NE * NSUB; j++) { C t, w, l; t = edge(j, NSUB);
        geo(&g, xof(P, t), M_, ODD_); w = pev(&P->w, t); l = pev(&P->l, t); if (bad) FAIL("sup-geo");
        Fpt(&g, cw(w, P->R), cw(l, P->R), F); if (bad) FAIL("sup"); PREC(t); for (i = 0; i < 2; i++) SA[i] = mx(SA[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1]))));
        if (WANTW) { MW = mx(MW, cmag(FW(&g, cw(w, P->R), cw(l, P->R)))); if (bad) FAIL("supW"); } }
    er = 1.01 * (d / P->R) * (d / P->R) / P->R;                                         /* x^2/((1-x^2) R) */
    for (j = 0; j < NC; j++) { C t = cre(tn[j]), w, l; double s;
        geo(&g, xof(P, t), M_, ODD_); w = pev(&P->w, t); l = pev(&P->l, t); Fpt(&g, w, l, F); jacp(&g, w, l, d, J); PREC(t); if (bad) FAIL("node");
        for (i = 0; i < 2; i++) { y[i] = mx(y[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1])))); s = 0;
            for (b = 0; b < 2; b++) { C e = cadd(cmul(A[i][0], J[0][b]), cmul(A[i][1], J[1][b])); if (b == i) e = csub(e, cp(1)); s += cmag(e) + SA[i] * er; }
            cm[i] = mx(cm[i], s); }
        if (WANTW) { C p, q; I id = inv(pt(2 * d)); Wj[j] = FW(&g, w, l);
            p = FW(&g, cadd(w, cp(d)), l); q = FW(&g, csub(w, cp(d)), l); DW[0] = mx(DW[0], cmag(cs(id, csub(p, q))) + MW * er);
            p = FW(&g, w, cadd(l, cp(d))); q = FW(&g, w, csub(l, cp(d))); DW[1] = mx(DW[1], cmag(cs(id, csub(p, q))) + MW * er); if (bad) FAIL("nodeW"); } }
    for (i = 0; i < 2; i++) { y[i] = LEB * y[i] + E0 * SA[i]; cm[i] = LEB * cm[i] + 2 * E0 * (SA[i] / P->R + 1); }
    y[0] = mx(y[0], y[1]); cm[0] = mx(cm[0], cm[1]);
    Rr = RF * y[0] + 1e-13; if (!(Rr < 0.1 * P->R)) FAIL("residual");
    { double q = dsub(P->R, Rr), v = 2 * 4 * Rr / dmul(q, q); P->c = cm[0] + v * mx(SA[0], SA[1]); }
    if (DIAG) printf("  diag del=%.3g SA=%.3g %.3g y=%.3g cm=%.3g R=%.3g c=%.3g E0SA=%.3g ser=%.3g\n", P->del, SA[0], SA[1], y[0], cm[0], P->R, P->c, E0 * mx(SA[0], SA[1]), SA[0] * er);
    if (!(P->c < 0.9)) FAIL("contraction");
    if (!(y[0] + P->c * Rr < Rr)) FAIL("ball");
    tau = y[0] / dsub(1, P->c); P->r = Rr; P->tau = tau;
    /* W */
    P->W = 0;
    if (WANTW) { double q, D, m = 1e300;
        fit(&Q, Wj, 0); for (j = 0; j < NC; j++) qres = mx(qres, cmag(csub(Wj[j], pev(&Q, cre(tn[j])))));
        for (j = 0; j < NE; j++) { k = (j + 1) % NE; qsup = mx(qsup, cmag(pev(&Q, cc(iv(-mx(-vx[j], -vx[k]), mx(vx[j], vx[k])), iv(-mx(-vy[j], -vy[k]), mx(vy[j], vy[k])))))); }
        W0 = LEB * qres + E0 * (MW + qsup); q = dsub(P->R, tau); D = 8 * tau / dmul(q, q) * MW;
        W0 += tau * (LEB * (DW[0] + DW[1]) + 2 * E0 * MW / P->R + D);
        for (j = -64; j < 64; j++) m = -mx(-m, -cmin(pev(&Q, cre(iv(j / 64.0, (j + 1) / 64.0)))));
        P->W = dsub(m, W0); if (!(P->W > 0) || bad) FAIL("W"); }
    /* beta, ordering of the horizons, spin range on real subpieces */
    P->blo = 1e300; P->bhi = -1e300; P->alo = 1e300; P->ahi = 0;
    for (j = -32; j < 32; j++) { C t = cre(iv(j / 32.0, (j + 1) / 32.0)); I kp, be;
        geo(&g, xof(P, t), M_, ODD_); if (bad) FAIL("real-geo");
        if (!(g.q[1].r.h < 0 && lo(g.q[3].r) > 0 && lo(g.r[1].r) > 0 && g.r[0].r.h < 0 && lo(g.a.r) > 0)) FAIL("order");
        kp = dv(g.e[1][1].r, mul(pt(2), mul(g.Xi.r, add(sq(g.r[1].r), g.a2.r)))); if (!(kp.h < 0)) FAIL("kappa");
        be = dv(add(pev(&P->w, t).i, iv(-tau, tau)), kp);                              /* -Im w/|kappa| with kp=-kappa_- */
        P->blo = -mx(-P->blo, -lo(be)); P->bhi = mx(P->bhi, be.h); P->alo = -mx(-P->alo, -lo(g.a.r)); P->ahi = mx(P->ahi, g.a.r.h); }
    if (bad) FAIL("bad"); if (!(P->blo > 0 && P->bhi < BMAX)) FAIL("beta");
    return 1;
}
static double grid(double d) { double q = 1; while (q > d) q *= 0.5; q *= 0.0009765625; { long n = (long)(d / q); return n * q; } }
static const char *dn(double v) { static char s[8][40]; static int i; i = (i + 1) & 7; snprintf(s[i], 40, "%.7g", -v); return s[i][0] == '-' ? s[i] + 1 : s[i]; }
/* rigorous enclosure of a at an exact x */
static I aat(double x) { Geo g; geo(&g, cp(x), M_, ODD_); return g.a.r; }
/* centre values at the end t of a patch as points, with a bound for the rounding radius */
static double ends(const Patch *P, double t, C *w, C *l) { C a = pev(&P->w, cp(t)), b = pev(&P->l, cp(t)); *w = ctr(a); *l = ctr(b); return mx(cmag(csub(a, *w)), cmag(csub(b, *l))); }
int main(int ac, char **av) {
    double xs = 0, xt = 0, wr = 0.446734971636, wi = -0.066332683236, lr = 5.1876638439, li = 0.1210793938, a0 = 0.5, a1 = 1.02, dlt = 0.002, x, tot[4] = {1e300, 0, 1e300, 0}, amin, amax, hwmin = 1e300, hwmax = 0; int dir = -1, n = 0, i, vb = 0; Patch P, L = {0}; C sw, sl, dw, dl, ws, ls; I ha; Patch sta = {0}; double dst = 0;
    for (i = 1; i < ac; i++) { if (!strcmp(av[i], "-v")) vb = 1; else if (!strncmp(av[i], "a1=", 3)) a1 = strtod(av[i] + 3, 0); else if (!strncmp(av[i], "x0=", 3)) xs = strtod(av[i] + 3, 0); else if (!strncmp(av[i], "x1=", 3)) xt = strtod(av[i] + 3, 0); else if (!strncmp(av[i], "a0=", 3)) a0 = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "del=", 4)) dlt = strtod(av[i] + 4, 0); else if (!strncmp(av[i], "bmax=", 5)) BMAX = strtod(av[i] + 5, 0); else if (!strcmp(av[i], "noW")) WANTW = 0;
        else if (!strncmp(av[i], "seed=", 5)) sscanf(av[i] + 5, "%lf,%lf,%lf,%lf", &wr, &wi, &lr, &li);
        else if (!strncmp(av[i], "nsub=", 5)) NSUB = atoi(av[i] + 5); else if (!strncmp(av[i], "rf=", 3)) RF = strtod(av[i] + 3, 0); else if (!strcmp(av[i], "diag")) DIAG = 1;
        else if (!strncmp(av[i], "m=", 2)) M_ = atoi(av[i] + 2); else if (!strncmp(av[i], "odd=", 4)) ODD_ = atoi(av[i] + 4); }
    if (fesetround(FE_UPWARD)) return 2;
    HH = rat(1, 50); tables(); if (bad) { printf("table failure\n"); return 2; }
    dir = xs > 0 && xt > 0 ? (xt < xs ? -1 : 1) : a1 > a0 ? -1 : 1;                                                             /* a decreases with x */
    x = 2; for (i = 0; i < 60; i++) x -= (mid(a2of(cp(x)).r) - a0 * a0) / mid(da2of(cp(x)).r);    /* HEURISTIC start */
    { double q = 9.5367431640625e-07; long k = (long)(x / q); x = (dir < 0 ? k + 1 : k) * q; if (xs > 0) x = xs; }
    sw = cc(pt(wr), pt(wi)); sl = cc(pt(lr), pt(li)); dw = dl = czero();
    ha = aat(x); amin = amax = dir < 0 ? ha.h : lo(ha); 
    printf("KdS scalar mode, Lambda M^2 = 3/50, m = %d, parity %s, start x = r_+ = %.10g, a in [%s, %.10g]\n", M_, ODD_ ? "odd" : "even", x, dn(lo(ha)), ha.h);
    while (xt > 0 ? x != xt : dir < 0 ? amax < a1 : amin > a1) { const char *why = ""; C w0 = dw, l0 = dl; int ok = 0; double xe;
        dlt = grid(dlt); if (xt > 0 && dlt >= 0.5 * (dir < 0 ? x - xt : xt - x)) dlt = 0.5 * (dir < 0 ? x - xt : xt - x);  /* exact: patch() checks the end points */
        P.xr = dir < 0 ? x : x + 2 * dlt; P.xl = dir < 0 ? x - 2 * dlt : x; xe = dir < 0 ? P.xl : P.xr;
        /* march with t from +1 to -1 only; for dir>0 the seed is moved by the slope */
        if (P.xl > 0) { C s1 = sw, s2 = sl; double sx = x; if (dir > 0) { s1 = ctr(cadd(sw, csc(P.xr - x, dw))); s2 = ctr(cadd(sl, csc(P.xr - x, dl))); sx = P.xr; }
            ok = patch(&P, s1, s2, &w0, &l0, sx, &why); }
        if (ok && n) { /* link: the previous mode at the shared x lies in the uniqueness ball here */
            C tp = cp(dir < 0 ? -1 : 1), tq = cp(dir < 0 ? 1 : -1);
            double e = mx(cmag(csub(pev(&L.w, tp), pev(&P.w, tq))), cmag(csub(pev(&L.l, tp), pev(&P.l, tq)))) + L.tau; if (bad || !(e < P.r)) { ok = 0; why = "link"; } }
        if (!ok) { if (vb) printf("  try del=%.3g at x=%.10g: %s\n", dlt, x, why); dlt *= 0.7; if (dlt < 1e-9) { printf("STOP at x=%.12g (%s)\n", x, why); break; } continue; }
        n++; dw = w0; dl = l0; bad = 0; ha = aat(xe); if (dir < 0) amax = lo(ha); else amin = ha.h;
        sw = ctr(pev(&P.w, cp(dir < 0 ? -1 : 1))); sl = ctr(pev(&P.l, cp(dir < 0 ? -1 : 1)));
        { double q = 0.5 * (P.ahi - P.alo); hwmin = -mx(-hwmin, -q); hwmax = mx(hwmax, q); }
        printf("%4d x=[%.12g,%.12g] a=[%s,%.8g] beta in [%s,%.7g] |W|>%s c=%.2g tau=%.2g\n", n, P.xl, P.xr, dn(P.alo), P.ahi, dn(P.blo), P.bhi, dn(P.W), P.c, P.tau); fflush(stdout);
        tot[0] = -mx(-tot[0], -P.blo); tot[1] = mx(tot[1], P.bhi); tot[2] = -mx(-tot[2], -P.W); if (n == 1) { sta = P; dst = ends(&P, dir < 0 ? 1 : -1, &ws, &ls); } L = P; x = xe; dlt *= P.c < 0.3 ? 1.5 : P.c < 0.5 ? 1.25 : P.c < 0.7 ? 1.05 : 0.95; }
    if (n) { printf("CERTIFIED for every real a in [%.10g, %s]: %s < beta(a) < %.8g", amin, dn(amax), dn(tot[0]), tot[1]); if (WANTW) printf(", |W(a)| > %s", dn(tot[2]));
        printf("; %d linked patches, a half-width from %.3g to %.3g\n", n, hwmin, hwmax);
        /* exact data for joining runs: |centre difference| + radii below the uniqueness radius r of either ball */
        printf("START x=%a w=%a,%a lam=%a,%a tau=%a r=%a\n", dir < 0 ? sta.xr : sta.xl, ws.r.h, ws.i.h, ls.r.h, ls.i.h, sta.tau + dst, dsub(sta.r, dst));
        dst = ends(&L, dir < 0 ? -1 : 1, &ws, &ls);
        printf("END   x=%a w=%a,%a lam=%a,%a tau=%a r=%a\n", x, ws.r.h, ws.i.h, ls.r.h, ls.i.h, L.tau + dst, dsub(L.r, dst)); }
    return n ? 0 : 1;
}
