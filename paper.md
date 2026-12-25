---
title: 'Linear scalar strong cosmic censorship for Kerr-de Sitter black holes with $\Lambda M^2=0.06$ on an explicit spin interval'
description: "A computer-assisted proof that generic smooth scalar waves are not in H^1 at the Cauchy horizon of Kerr-de Sitter black holes with cosmological constant 0.06 and spin between 0.2571 and 1.02235 in units of the mass."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "DejaVu Sans Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Linear scalar censorship in Kerr-de Sitter, one value of Lambda"
pdftitle: "Linear scalar strong cosmic censorship for Kerr-de Sitter black holes with Lambda M^2 = 0.06 on an explicit spin interval"
header-includes:
  - \numberwithin{theorem}{section}
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We study linear scalar waves on rotating black holes in a universe with positive cosmological constant. For the Kerr-de Sitter family with $\Lambda M^2=0.06$ we prove, for every spin $a/M$ in the interval $[0.2571,\,1.02235]$, that generic smooth initial data give a solution of $\Box_g\psi=0$ that is not in $H^1$ near any point of the part of the right Cauchy horizon that the data surface controls. This is the statement of the linear scalar form of strong cosmic censorship at the regularity level proposed by Christodoulou, on an explicit interval of spins that reaches to within $3\times10^{-5}$ of the numerical value of the extremal spin. The proof has two parts. The first is computer-assisted: rigorous interval arithmetic produces a continuous branch of quasinormal modes with azimuthal number $m=2$, whose decay rate divided by the surface gravity of the Cauchy horizon stays between $0.0046$ and $0.4945$, and shows that the coefficient of the singular part of the mode at the Cauchy horizon never vanishes. The second is a complete argument that turns this single mode into a statement on smooth data: an explicit spacelike surface, a cut-off that keeps the solution equal to the mode near the Cauchy horizon, and a Baire category argument, for complex and for real data. The theorem does not cover the extremal limit.

**Keywords.** Kerr-de Sitter black hole, strong cosmic censorship, quasinormal modes, Cauchy horizon, computer-assisted proof, interval arithmetic.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25620982](https://doi.org/10.5281/zenodo.25620982). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

A rotating black hole has an inner horizon beyond which the Einstein equations no longer determine the future from initial data. This inner horizon is called the Cauchy horizon. Strong cosmic censorship, a conjecture of Penrose, says that for generic initial data the solution cannot be continued across it. In the form proposed by Christodoulou [Chr], the continuation is excluded even for metrics whose first derivatives are only locally square integrable. The model problem for a scalar wave asks the same of a solution of $\Box_g\psi=0$ on a fixed black hole: for generic smooth data, $\psi$ should fail to be in $H^1_{\mathrm{loc}}$ at the Cauchy horizon.

When the cosmological constant is positive, two effects compete. Waves outside the black hole decay exponentially, at a rate governed by quasinormal modes, and waves entering the black hole are amplified at the Cauchy horizon at a rate given by its surface gravity $\kappa_-$. If a mode has decay rate $\alpha$ then the ratio $\beta=\alpha/\kappa_-$ decides the matter: near the Cauchy horizon the mode behaves like $y^{\beta}$, where $y$ is the distance in the radial coordinate, and this has a square integrable derivative only when $\beta>1/2$. Cardoso, Costa, Destounis, Hintz and Jansen [CCDHJ] found numerically that charged black holes near extremality can have $\beta>1/2$ for every mode, so that this form of strong cosmic censorship fails for them. Dias, Eperon, Reall and Santos [DERS] then gave strong evidence, by geometric optics and by numerical computation, that rotating black holes behave in the opposite way: for every subextremal Kerr-de Sitter black hole there is a mode with $\beta<1/2$. The physical conclusion that strong cosmic censorship is respected by scalar waves on Kerr-de Sitter is theirs.

What we add is a proof, on an explicit interval of spins at one value of the cosmological constant. We write $M$ for the mass, $a$ for the spin and $\Lambda$ for the cosmological constant, and we fix units with $M=1$ and $\Lambda=3/50$, so that $\Lambda M^2=0.06$. The metric, the mode equations and the number $W$ below are defined in Section [2](#sec.setting).

```{=latex}
\begin{theorem}[a certified branch of modes]\label{thm:modes}
```
Let $M=1$ and $\Lambda=3/50$. For every $a\in[0.2571,\,1.02235]$ the Kerr-de Sitter metric has four real distinct roots $r_0<0<r_-<r_+<r_c$ of $\Delta$, and there is a quasinormal mode $\omega(a)$ of $\Box_g\psi=0$ with azimuthal number $m=2$ and even angular part, depending continuously on $a$, such that
$$0.0046<\beta(a)<0.4945<\tfrac12,\qquad \beta(a)=\frac{-\mathrm{Im}\,\omega(a)}{\kappa_-(a)}. \tag{1}$$
The connection coefficient $W(a)$ between the horizon $r_+$ and the solution that is smooth across the right Cauchy horizon is not zero. In the normalisation of Section [3](#sec.certificate) it satisfies $|W(a)|>9.92\times10^{-8}$ on the whole interval.
```{=latex}
\end{theorem}
```

<!-- statement
id: thm-modes
label: PROVED
-->

The extremal spin for this $\Lambda$, at which $r_-$ and $r_+$ meet, is about $1.0223758$ by ordinary numerical computation. The interval in Theorem \ref{thm:modes} stops about $2.6\times10^{-5}$ below it.

![The ratio $\beta(a)$ of decay rate to surface gravity along the certified branch. The band is the union of the certified ranges of all 252 parameter patches; the dashed line is the threshold $1/2$. The inset shows the last part of the interval, where the branch comes closest to the threshold.](figures/beta.png){width=95%}

<!-- audio-description
A curve rises from 0.005 at spin 0.257 to 0.494 at spin 1.02236, slowly at first and steeply near the right end, and stays below a dashed line at one half.
-->

The second theorem uses the mode to treat smooth data. The surface $\Sigma_0$ and the set $\mathcal{CH}_0$ are constructed in Section [5](#sec.generic). The surface is compact and spacelike, and it crosses the future event horizon and the future cosmological horizon. The set $\mathcal{CH}_0$ is the part of the right Cauchy horizon $\mathcal{CH}_R^+$ assigned to $\Sigma_0$; it contains a full neighbourhood in $\mathcal{CH}_R^+$ of its far end, and every point of $\mathcal{CH}_R^+$ lies in $\mathcal{CH}_0$ when $\Sigma_0$ is taken deep enough into the black hole.

```{=latex}
\begin{theorem}[generic smooth data]\label{thm:generic}
```
Let $M=1$, $\Lambda=3/50$ and $a\in[0.2571,\,1.02235]$. Let $X$ be the Fréchet space of smooth data $(\psi,n\psi)$ on $\Sigma_0$, real or complex, where $n$ is the unit normal. There is a dense $G_\delta$ set $\mathcal G\subset X$ such that for data in $\mathcal G$ the solution of $\Box_g\psi=0$ is in $H^1$ near no point of $\mathcal{CH}_0$: for every $p\in\mathcal{CH}_0$ and every neighbourhood $U$ of $p$, $\psi\notin H^1(U\cap\{r>r_-\})$. In particular no extension of $\psi$ across $\mathcal{CH}_0$ is in $H^1_{\mathrm{loc}}$ near any point of $\mathcal{CH}_0$. The complement of $\mathcal G$ is contained in a countable union of proper linear subspaces of $X$, and it is meagre and Haar null.
```{=latex}
\end{theorem}
```

<!-- statement
id: thm-generic
label: PROVED
-->

Theorem \ref{thm:generic} uses four facts from Theorem \ref{thm:modes} and nothing else from the computation: the mode exists, $m=2\neq0$, $0<\beta<1/2$, and $W\neq0$.

**Related work.** Dafermos and Shlapentokh-Rothman [DSR] proved that generic *rough* data of finite energy lead to blow-up of the local energy at the Cauchy horizon of cosmological black holes, whatever the value of $\beta$. Their data are not smooth, and the present paper is about smooth data. Dias, Eperon, Reall and Santos [DERS] state the criterion $\beta<1/2$ for Kerr-de Sitter and take the coefficient of the singular part of the mode to be nonzero, since there is no evident reason for it to vanish. The number $W$ in Theorem \ref{thm:modes} is that coefficient up to a nonzero factor, and here it is bounded away from zero. Dias, Reall and Santos [DRS] compare smooth and rough data for charged black holes. Dyatlov [D1, D2] constructed the quasinormal modes of slowly rotating Kerr-de Sitter black holes and proved exponential decay, and in [D3] gave their asymptotic distribution. Vasy [V] placed these results in a general microlocal framework. Hintz and Vasy [HV] proved that waves are regular up to a limited order at the Cauchy horizon, and Hintz proved mode stability away from extremality [H] and, in 2026, for the scalar wave equation and a range of Klein-Gordon masses on every subextremal Kerr-de Sitter spacetime [H2]. Mode stability excludes growing modes and does not say how slowly the decaying ones decay. Hintz and Vasy [HV2] proved the nonlinear stability of the exterior for slow rotation. Costa and Franzen [CF] proved bounded energy at the Cauchy horizon under a decay hypothesis in the charged case. None of these results is used as a step in the proofs below, and none gives an explicit mode with a nonzero coefficient on an interval of spins. A certified computation of dipole modes of Kerr-de Sitter in a very small parameter box near the Nariai limit, at spin about $7\times10^{-9}$, was released by Garman [G] in November 2026. The author treated an open family of charged, non-rotating black holes in [P].

On 24 December 2026 we searched the public web, arXiv, OpenAlex, Crossref, Zenodo, GitHub and the public channels of the Lean community chat for a proof of Theorem \ref{thm:modes} or Theorem \ref{thm:generic} on an explicit interval of spins, and did not find one in the literature read. Google Scholar, MathSciNet and zbMATH were not searched.

**Plan.** Section [2](#sec.setting) fixes the metric and the mode equations. Section [3](#sec.certificate) proves Theorem \ref{thm:modes}: it states the lemmas that turn finitely many interval evaluations into a statement for every spin, and records the certified ranges. Section [4](#sec.exponent) computes the behaviour of the mode at the Cauchy horizon. Section [5](#sec.generic) proves Theorem \ref{thm:generic} for complex data and Section [6](#sec.real) for real data.

# The metric and the mode equations {#sec.setting}

**Metric.** Put $h=\Lambda/3=1/50$, $\Xi=1+ha^2$, and
$$\Delta=(r^2+a^2)(1-hr^2)-2r,\qquad \Delta_\theta=1+ha^2\cos^2\theta,\qquad \rho^2=r^2+a^2\cos^2\theta. \tag{2}$$
The Kerr-de Sitter metric in Boyer-Lindquist coordinates is
$$g=-\frac{\Delta}{\rho^2\Xi^2}\,(dt-a\sin^2\!\theta\,d\varphi)^2+\frac{\Delta_\theta\sin^2\!\theta}{\rho^2\Xi^2}\,\bigl(a\,dt-(r^2+a^2)\,d\varphi\bigr)^2+\rho^2\Bigl(\frac{dr^2}{\Delta}+\frac{d\theta^2}{\Delta_\theta}\Bigr), \tag{3}$$
with $\sqrt{-\det g}=\rho^2\sin\theta/\Xi^2$ and inverse
$$\rho^2g^{-1}=\Delta\,\partial_r^2+\Delta_\theta\,\partial_\theta^2+\frac{\Xi^2}{\Delta_\theta\sin^2\!\theta}\,(a\sin^2\!\theta\,\partial_t+\partial_\varphi)^2-\frac{\Xi^2}{\Delta}\,\bigl((r^2+a^2)\,\partial_t+a\,\partial_\varphi\bigr)^2 . \tag{4}$$
We are in the subextremal case when $\Delta$ has real roots $r_0<0<r_-<r_+<r_c$. Then $\Delta<0$ in the black hole interior $r_-<r<r_+$ and $\Delta>0$ in the exterior $r_+<r<r_c$. The horizon at $r=r_-$ rotates with angular velocity $\Omega_-=a/(r_-^2+a^2)$, and we put
$$\varkappa=\frac{\Delta'(r_-)}{2\,\Xi\,(r_-^2+a^2)}<0,\qquad \kappa_-=|\varkappa|. \tag{5}$$

**Separation.** For $\psi=e^{-i\omega t+im\varphi}R(r)S(\cos\theta)$ the wave equation separates, with a constant $\lambda$, into
$$\Delta\,(\Delta R')'+\bigl(K^2-\lambda\Delta\bigr)R=0,\qquad K=\Xi\bigl((r^2+a^2)\,\omega-am\bigr), \tag{6}$$
$$P\,(PS')'+\bigl(\lambda P-J^2\bigr)S=0,\qquad P=(1-z^2)(1+ha^2z^2),\quad J=\Xi\bigl(m-a\omega(1-z^2)\bigr), \tag{7}$$
where $z=\cos\theta$. Near a simple root $r_j$ of $\Delta$ the solutions of (6) behave like powers of $r-r_j$ with exponents $\pm iK(r_j)/\Delta'(r_j)$.

**Quasinormal modes.** A quasinormal mode is a pair $(\omega,\lambda)$ for which there are nonzero solutions $R$ of (6) and $S$ of (7) such that

- $S$ is regular at both poles $z=\pm1$;
- $R$ is ingoing at $r_+$: it is $(r-r_+)^{-iK(r_+)/\Delta'(r_+)}$ times a function analytic at $r_+$;
- $R$ is outgoing at $r_c$: it is $(r_c-r)^{iK(r_c)/\Delta'(r_c)}$ times a function analytic at $r_c$.

The last two conditions say that $\psi$ is smooth across the future event horizon and the future cosmological horizon. We take $m=2$ and $S$ even in $z$, and we write the conditions as two scalar equations $F_1(\omega,\lambda)=F_2(\omega,\lambda)=0$. Here $F_1$ is the Wronskian of the ingoing solution at $r_+$ and the outgoing solution at $r_c$, and $F_2=S'(0)$ for the solution $S$ regular at $z=1$. If $F_2=0$, the even reflection of $S$ is regular at both poles.

**The connection coefficient.** Let $R_{\mathrm{in}}$ be the ingoing solution at $r_+$, continued to $r_-<r<r_+$ by the analytic factor in its definition, and let $R_{\mathrm s}$ be the solution at $r_-$ with exponent $+iK(r_-)/\Delta'(r_-)$. Section [4](#sec.exponent) shows that $R_{\mathrm s}$ gives the wave that is smooth across the right Cauchy horizon. We set
$$W=R_{\mathrm{in}}\,\Delta R_{\mathrm s}'-R_{\mathrm s}\,\Delta R_{\mathrm{in}}', \tag{8}$$
which does not depend on $r$ by (6). A change of normalisation of either solution multiplies $W$ by a nonzero constant.

# The certificate {#sec.certificate}

This section proves Theorem \ref{thm:modes}. The computation covers the parameter interval by small patches. On each patch it encloses the mode, its ratio $\beta$ and the coefficient $W$ for every parameter value in the patch, and then it checks that neighbouring patches follow the same mode.

## Parameter and patches {#sec.patches}

We use $x=r_+$ as the parameter. The equation $\Delta(x)=0$ gives $a^2=2x/(1-hx^2)-x^2$, a rational function, so all coefficients depend analytically on $x$. For each $x$ in the covered interval the program verifies $a>0$, the ordering $r_0<0<r_-<r_+<r_c$ with $r_+=x$, and $\varkappa<0$. Since $r_+$ is determined by $a$, the map $x\mapsto a(x)$ is injective there. It is also continuous, so it is a homeomorphism from the covered $x$-interval to an interval of spins, and a continuous branch in $x$ is a continuous branch in $a$.

A patch is $x=x_0+\delta_x t$ with $|t|\le1$. It carries a polynomial centre curve $(\omega_c(t),\lambda_c(t))$ of degree $12$. This curve is only a guess; nothing about it has to be proved. Let $t_1,\dots,t_{24}$ be the zeros of the Chebyshev polynomial $T_{24}$. The equations are evaluated in interval arithmetic at the points $t_k$ and, much more coarsely, on a polygon in the complex $t$-plane. The next two lemmas control the values between the nodes.

```{=latex}
\begin{lemma}[error of interpolation]\label{lem:contour}
```
Let $T=5/2$ and let $f$ be analytic in a neighbourhood of $|s|\le T$ with $|f|\le \mathcal S$ there. Let $p$ be the polynomial of degree at most $23$ with $p(t_k)=f(t_k)$ for all $k$. Then for $-1\le t\le1$
$$|f(t)-p(t)|\le E_0\,\mathcal S,\qquad E_0=\frac{2T}{T-1}\cdot\frac1{q^{24}-q^{-24}},\qquad q=T+\sqrt{T^2-1}, \tag{9}$$
and $E_0<1.5561\times10^{-16}$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-contour
label: PROVED
-->

```{=latex}
\begin{proof}
```
Hermite's formula gives
$$f(t)-p(t)=\frac1{2\pi i}\oint_{|s|=T}\frac{T_{24}(t)\,f(s)}{T_{24}(s)\,(s-t)}\,ds .$$
Here $|T_{24}(t)|\le1$, the contour has length $2\pi T$, and $|s-t|\ge T-1$. Write $s=(z+1/z)/2$ with $|z|\ge1$. The circle $|z|=c$ is mapped to the ellipse with semi-axes $(c\pm1/c)/2$. The ellipse with $c=q$ has larger semi-axis $T$, so it lies in the closed disc $|s|\le T$, and every point of the circle $|s|=T$ lies on or outside it. So $|z|\ge q$ on the contour, and $|T_{24}(s)|=|z^{24}+z^{-24}|/2\ge(q^{24}-q^{-24})/2$. The bound (9) follows, and its value is computed with outward rounding.
```{=latex}
\end{proof}
```

In the program $\mathcal S$ is taken from the edges of a regular $32$-gon with vertices at $|s|=2.52$. All its edges are farther than $5/2$ from the origin, so by the maximum principle a bound on the edges is a bound on the disc.

```{=latex}
\begin{lemma}[size of the interpolant]\label{lem:lebesgue}
```
Let $\ell_1,\dots,\ell_{24}$ be the Lagrange basis polynomials of the nodes $t_k$. Then
$$L=\max_{-1\le t\le1}\sum_{k=1}^{24}|\ell_k(t)|\le 3.01294<3.1 .$$
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-lebesgue
label: PROVED
-->

```{=latex}
\begin{proof}
```
Let the maximum be attained at $t^*=\cos\vartheta^*$, let $e_k=\pm1$ be the sign of $\ell_k(t^*)$, and put $Q(\vartheta)=\sum_ke_k\ell_k(\cos\vartheta)$. This is a trigonometric polynomial of degree at most $23$ with $|Q|\le L$ and $|Q(\vartheta^*)|=L$. Bernstein's inequality gives $|Q'|\le23L$. Take the grid $\vartheta_j=(j+\tfrac12)\pi/N_g$ with $N_g=4001$. Some grid point is within $d=\pi/(2N_g)$ of $\vartheta^*$, so the maximum $G$ of $\sum_k|\ell_k(\cos\vartheta_j)|$ over the grid satisfies $G\ge L-23dL$. Hence $L\le G/(1-23d)$. With $\vartheta^{(k)}=(2k-1)\pi/48$ one has
$$|\ell_k(\cos\vartheta)|=\frac{|\cos24\vartheta|\,\sin\vartheta^{(k)}}{24\,|\cos\vartheta-\cos\vartheta^{(k)}|},$$
and no grid point is a node because $N_g$ is odd. Evaluation in interval arithmetic gives $G\le2.985727$, and so $L\le3.01294$.
```{=latex}
\end{proof}
```

Lemmas \ref{lem:contour} and \ref{lem:lebesgue} together give, for $f$ as in Lemma \ref{lem:contour},
$$\sup_{-1\le t\le1}|f(t)|\le3.1\,\max_k|f(t_k)|+E_0\,\mathcal S. \tag{10}$$

## Existence, uniqueness and the two bounds {#sec.newton}

Let $F=(F_1,F_2)$, let $A(t)$ be a $2\times2$ matrix, quadratic in $t$, that approximates the inverse of the derivative of $F$ in $(\omega,\lambda)$ along the centre curve, and let $\delta>0$ be a radius. Let $\mathcal S_i$ bound $|(AF)_i|$ for $t$ in the polygon and $(\omega,\lambda)$ in the polydisc of radius $\delta$ about the centre curve. The program checks that all coefficients are analytic there: $\Xi\neq0$, no other root of $\Delta$ meets the paths of integration, and no exponent is resonant. It then uses (10) four times.

1. *Residual.* With $f=(AF)_i$ on the centre curve, (10) gives $|(AF)_i|\le y_i$ for every $t\in[-1,1]$, where $y_i=3.1\max_k|(AF)_i(t_k)|+E_0\mathcal S_i$. Let $y=\max(y_1,y_2)$.
2. *Derivative on the centre curve.* Let $e_{ib}=\partial_b(AF)_i-\delta_{ib}$, where $b$ runs over $\omega$ and $\lambda$. Fix $t'\in[-1,1]$ and unit numbers $c_1,c_2$ with $c_be_{ib}(t')=|e_{ib}(t')|$, and apply (10) to $c_1e_{i1}+c_2e_{i2}$. By Cauchy's estimate $|\partial_b(AF)_i|\le\mathcal S_i/\delta$ on the centre curve, so this function is at most $2(\mathcal S_i/\delta+1)$ on the disc. This bounds the row sums $|e_{i1}|+|e_{i2}|$ for all $t$ by their values at the nodes.
3. *Derivative off the centre curve.* In the ball of radius $\epsilon<\delta$ (maximum norm) the second derivatives of $(AF)_i$ are at most $2\mathcal S_i/(\delta-\epsilon)^2$ (pure) and $\mathcal S_i/(\delta-\epsilon)^2$ (mixed). So the row sums change by at most $6\epsilon\,\mathcal S_i/(\delta-\epsilon)^2$. The program uses $8$ in place of $6$.
4. *The coefficient $W$.* Let $Q$ be a polynomial in $t$ of degree at most $23$ fitted to $W$ on the centre curve, and apply (10) to $W-Q$.

Let $c$ be the resulting bound for the row sums of $I-\partial(AF)$ in the ball. If $c<1$ and $y+c\,\epsilon<\epsilon$, then for each $t\in[-1,1]$ the map $\xi\mapsto\xi-A(t)F(t,\xi)$ is a contraction of the ball into itself. So $AF$ has exactly one zero there, at distance at most $\epsilon_0=y/(1-c)$ from the centre. Since $c<1$ also makes $A\,\partial F$ invertible, $A$ is invertible and the zero of $AF$ is a zero of $F$: a quasinormal mode. The mode depends continuously, in fact analytically, on $t$ by the implicit function theorem.

The true mode lies within $\epsilon_0$ of the centre curve. Hence $\beta$ is enclosed by evaluating (1) on $64$ subintervals of $[-1,1]$ with $\omega$ widened by $\epsilon_0$. Let $\mathcal W$ bound $|W|$ on the polydisc over the polygon, let $\mathcal Q$ bound $|Q|$ on the polygon, let $q_{\mathrm{res}}=\max_k|W-Q|(t_k)$, and let $D_\omega,D_\lambda$ bound the derivatives of $W$ at the nodes. Then for every $t\in[-1,1]$, at the true mode,
$$|W|\ge\min_{[-1,1]}|Q|-\Bigl[3.1\,q_{\mathrm{res}}+E_0(\mathcal W+\mathcal Q)+\epsilon_0\Bigl(3.1(D_\omega+D_\lambda)+\frac{2E_0\mathcal W}{\delta}+\frac{8\,\epsilon_0\mathcal W}{(\delta-\epsilon_0)^2}\Bigr)\Bigr]. \tag{11}$$
The first two terms in the bracket bound the change from $Q$ to $W$ on the centre curve, and the last bounds the change from the centre curve to the mode, to first and second order. The minimum of $|Q|$ is bounded below on $128$ subintervals.

The derivatives at the nodes are central differences with step $\delta/16384$. The error of such a difference is at most $\mathcal S(d/\delta)^2/\bigl(\delta(1-(d/\delta)^2)\bigr)$ with $d=\delta/16384$, by Cauchy's estimates for the Taylor coefficients of odd order, and this error is included.

**Joining patches.** Adjacent patches share an exact end point $x$. At each of them the program checks that the mode of one patch lies in the uniqueness ball of the next. So the two modes agree there, and all patches carry one continuous branch. The same test, applied to the end points stored in hexadecimal, joins the $24$ separate runs of the program; the largest ratio of the distance between modes, with error, to the radius of the ball is $0.701$.

## The solutions of the differential equations {#sec.series}

The functions $F_1$, $F_2$ and $W$ are built from solutions of (6) and (7), computed by power series. Each of the two equations is a system
$$D\,u'=v,\qquad D\,v'=-G\,u, \tag{12}$$
in a variable $\zeta$ with $r=\bar r+\ell\zeta$ or $1-z=\bar z+\ell\zeta$, where $D=\sum_{k=0}^4D_k\zeta^k$ and $G=\sum_{k=0}^4G_k\zeta^k$. The first step starts at a singular point with a Frobenius series, and later steps start at regular points; each step ends at $\zeta=1$. The series are cut at an index $N$, which is $56$ for (6) and $110$ for (7). The next two lemmas bound the rest. In both, $\sigma>1$ is a chosen number, and $f_{\mathrm{lo}}>0$ is a lower bound for the leading coefficient of $D$.

```{=latex}
\begin{lemma}[regular step]\label{lem:regular}
```
Let $0<f_{\mathrm{lo}}\le|D_0|$, and let $u=\sum c_n\zeta^n$, $v=\sum d_n\zeta^n$ solve (12) as formal series. Put $s=\sum_{k=1}^4|D_k|\sigma^k/f_{\mathrm{lo}}$ and $g=\sum_{k=0}^4|G_k|\sigma^k$. Suppose that $\eta>0$ satisfies
$$\text{(R1)}\quad\frac{\sigma\,g}{(N+1)f_{\mathrm{lo}}}+s\,\eta\le\eta,\qquad\qquad \text{(R2)}\quad\frac{\eta\,\sigma}{(N+1)f_{\mathrm{lo}}}+s\le1 .$$
If $|c_j|\le C\sigma^{-j}$ and $|d_j|\le C\eta \sigma^{-j}$ for $j=N-4,\dots,N$, then the same bounds hold for all $j>N$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-regular
label: PROVED
-->

```{=latex}
\begin{proof}
```
The coefficients of $\zeta^{n-1}$ in (12) give
$$nD_0c_n=d_{n-1}-\sum_{k=1}^4(n-k)D_kc_{n-k},\qquad nD_0d_n=-\sum_{k=1}^4(n-k)D_kd_{n-k}-\sum_{k=0}^4G_kc_{n-1-k}.$$
Let $n\ge N+1$ and suppose the bounds hold for the five indices before $n$. Since $(n-k)/n\le1$,
$$|c_n|\le C\sigma^{-n}\Bigl[\frac{\eta \sigma}{nf_{\mathrm{lo}}}+s\Bigr],\qquad |d_n|\le C\sigma^{-n}\Bigl[s\eta+\frac{\sigma g}{nf_{\mathrm{lo}}}\Bigr].$$
Both brackets decrease in $n$. At $n=N+1$ they are at most $1$ and $\eta$ by (R2) and (R1), and the claim follows by induction.
```{=latex}
\end{proof}
```

```{=latex}
\begin{lemma}[Frobenius step]\label{lem:frobenius}
```
Let $D_0=0$, write $f_k=D_{k+1}$, and let $0<f_{\mathrm{lo}}\le|f_0|\le f_{\mathrm{up}}$ and $G_0=-f_0^2p^2$. Suppose $n+2p\ne0$ for all $n\ge1$, and let $u=\zeta^p\sum c_n\zeta^n$, $v=\zeta^p\sum d_n\zeta^n$ be the solution of (12) with $c_0=1$, $d_0=f_0p$. Let $|p|\le p_{\mathrm{up}}$ and put
$$\mu=N+1+p_{\mathrm{up}},\quad q=(N+1)(N+1-2p_{\mathrm{up}}),\quad s=\sum_{k=1}^3\frac{|f_k|\sigma^k}{f_{\mathrm{lo}}},\quad g=\sum_{k=1}^4|G_k|\sigma^k,\quad s_{\mathrm r}=\frac{s\mu^2}{q}.$$
Suppose that $q>0$ and that $\eta>0$ satisfies
$$\text{(F1)}\quad\frac{\mu\,(g+|G_0|s)}{f_{\mathrm{lo}}\,q}+s_{\mathrm r}\eta\le\eta,\qquad\qquad \text{(F2)}\quad s_{\mathrm r}+\frac{g+f_{\mathrm{up}}\,s\,\eta\,\mu}{f_{\mathrm{lo}}^2\,q}\le1 .$$
If $|c_j|\le C\sigma^{-j}$ and $|d_j|\le C\eta \sigma^{-j}$ for $j=N-3,\dots,N$, then the same bounds hold for all $j>N$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-frobenius
label: PROVED
-->

```{=latex}
\begin{proof}
```
Let $e=f_0(p+n)$. The coefficients of $\zeta^{p+n}$ give $e\,c_n-d_n=X$ and $e\,d_n+G_0c_n=Y$ with
$$X=-\sum_{k=1}^3f_k(p+n-k)c_{n-k},\qquad Y=-\sum_{k=1}^3f_k(p+n-k)d_{n-k}-\sum_{k=1}^4G_kc_{n-k}.$$
The determinant is $e^2+G_0=f_0^2n(n+2p)\ne0$, so
$$c_n=\frac{eX+Y}{f_0^2n(n+2p)},\qquad d_n=\frac{eY-G_0X}{f_0^2n(n+2p)}.$$
Let $n\ge N+1$ and suppose the bounds hold for the four indices before $n$. With $|p+n-k|\le n+p_{\mathrm{up}}$ we get $|X|\le(n+p_{\mathrm{up}})f_{\mathrm{lo}}\,s\,C\sigma^{-n}$ and $|Y|\le\bigl((n+p_{\mathrm{up}})f_{\mathrm{lo}}\,s\,\eta+g\bigr)C\sigma^{-n}$. Also $|e|\le|f_0|(n+p_{\mathrm{up}})$ and $|n(n+2p)|\ge n(n-2p_{\mathrm{up}})>0$. Hence
$$|c_n|\le C\sigma^{-n}\Bigl[\frac{s(n+p_{\mathrm{up}})^2}{n(n-2p_{\mathrm{up}})}+\frac{(n+p_{\mathrm{up}})f_{\mathrm{lo}}\,s\,\eta+g}{f_{\mathrm{lo}}^2\,n(n-2p_{\mathrm{up}})}\Bigr],$$
$$|d_n|\le C\sigma^{-n}\Bigl[\frac{s\,\eta\,(n+p_{\mathrm{up}})^2}{n(n-2p_{\mathrm{up}})}+\frac{(n+p_{\mathrm{up}})(g+|G_0|s)}{f_{\mathrm{lo}}\,n(n-2p_{\mathrm{up}})}\Bigr].$$
For $n>2p_{\mathrm{up}}$ every fraction decreases in $n$, so the worst case is $n=N+1$. There $f_{\mathrm{lo}}\le f_{\mathrm{up}}$ and (F2), (F1) bound the brackets by $1$ and $\eta$.
```{=latex}
\end{proof}
```

**The remainder.** Let $C$ be the largest of $|c_n|\sigma^n$ and $|d_n|\sigma^n/\eta$ over the last eight computed indices. Then the terms after $N$ sum, at $\zeta=1$, to at most $C\sigma^{-(N+1)}/(1-1/\sigma)$ for $u$ and $\eta$ times this for $v$. The bounds also show that the series converge for $|\zeta|<\sigma$, so the formal solution is a solution at $\zeta=1$. Table 1 lists the tests the program makes before it uses these bounds. The choice of $\sigma$ and $\eta$ is heuristic, which does no harm: any $\sigma>1$ and $\eta>0$ that pass the tests are allowed.

| Test | What it ensures |
|:-------------------------------|:-----------------------------------------------------|
| $f_{\mathrm{lo}}>0$, $\sigma>1$ | hypotheses of both lemmas |
| $q>0$ | hypothesis of Lemma \ref{lem:frobenius}, usable denominators |
| $e_1>0$, with $e_1=1-s$ or $1-s_{\mathrm r}$ | made before $\eta$ is formed, so that the division by $e_1$ in $\eta$ is legal |
| (R1) or (F1) | the bound for $d_n$ carries over from $N$ to $N+1$ |
| (R2) or (F2) | the bound for $c_n$ carries over; it also forces $s\le1$ or $s_{\mathrm r}\le1$ again |
| $\eta$ and remainder below $10^{200}$ | rejects overflow and undefined values |

: Tests made in each step of the power series method, in the order in which the program makes them.

That $n+2p\neq0$ for $n\ge1$, and that no other root of $\Delta$ meets the convex hull of the path, is checked separately for the whole patch. For the ingoing solution at $r_+$ two series are used, one into the exterior and one into the interior, with the same normalisation. In each Frobenius step the factor $\zeta^p$ is dropped, so that $u=1$ at the singular point in the sense of the series. This is the normalisation of $W$ in Theorem \ref{thm:modes}. The size of $|W|$ depends on the step length $\ell$ through this convention, and only the statement $W\ne0$ has an intrinsic meaning.

## Result of the computation {#sec.result}

The program was run on $24$ segments that cover $1.078125\le x\le 2.1796875$ with $252$ patches. Every test passed on every patch. Table 2 gives the certified ranges, and Figure 2 shows the lower bounds for $|W|$.

| Patches | Spin from | Spin to | $\beta\ge$ | $\beta\le$ | $\lvert W\rvert\ge$ |
|--------:|----------:|--------:|--------------:|--------------:|-----------------------:|
| 1 | 0.257024 | 0.281407 | 0.00464 | 0.00564 | $3.97\times10^{-1}$ |
| 2 | 0.281405 | 0.324362 | 0.00563 | 0.00765 | $3.20\times10^{-1}$ |
| 3 | 0.324361 | 0.395360 | 0.00764 | 0.01187 | $2.18\times10^{-1}$ |
| 3 | 0.395359 | 0.454023 | 0.01185 | 0.01634 | $1.54\times10^{-1}$ |
| 3 | 0.454022 | 0.504654 | 0.01632 | 0.02109 | $1.11\times10^{-1}$ |
| 8 | 0.504653 | 0.626424 | 0.02107 | 0.03717 | $4.55\times10^{-2}$ |
| 9 | 0.626423 | 0.719715 | 0.03714 | 0.05640 | $1.94\times10^{-2}$ |
| 7 | 0.719714 | 0.771212 | 0.05637 | 0.07130 | $1.11\times10^{-2}$ |
| 8 | 0.771211 | 0.816004 | 0.07125 | 0.08808 | $6.28\times10^{-3}$ |
| 10 | 0.816003 | 0.855085 | 0.08803 | 0.10706 | $3.51\times10^{-3}$ |
| 13 | 0.855084 | 0.889149 | 0.10701 | 0.12854 | $1.92\times10^{-3}$ |
| 37 | 0.889148 | 0.918703 | 0.12849 | 0.15288 | $1.02\times10^{-3}$ |
| 16 | 0.918702 | 0.944120 | 0.15283 | 0.18056 | $5.30\times10^{-4}$ |
| 23 | 0.944119 | 0.965679 | 0.18048 | 0.21207 | $2.62\times10^{-4}$ |
| 22 | 0.965678 | 0.983589 | 0.21203 | 0.24809 | $1.23\times10^{-4}$ |
| 32 | 0.983588 | 0.998004 | 0.24802 | 0.28931 | $5.35\times10^{-5}$ |
| 13 | 0.998003 | 1.009032 | 0.28914 | 0.33654 | $2.09\times10^{-5}$ |
| 7 | 1.009031 | 1.016745 | 0.33615 | 0.39027 | $6.87\times10^{-6}$ |
| 4 | 1.016744 | 1.019371 | 0.38958 | 0.41957 | $3.50\times10^{-6}$ |
| 6 | 1.019370 | 1.021180 | 0.41845 | 0.44954 | $1.50\times10^{-6}$ |
| 4 | 1.021179 | 1.021777 | 0.44857 | 0.46477 | $8.81\times10^{-7}$ |
| 3 | 1.021776 | 1.022000 | 0.46337 | 0.47187 | $6.25\times10^{-7}$ |
| 8 | 1.021999 | 1.022290 | 0.47088 | 0.48719 | $2.46\times10^{-7}$ |
| 10 | 1.022289 | 1.022359 | 0.48589 | 0.49443 | $9.92\times10^{-8}$ |

: Certified ranges on the $24$ segments, in order of increasing spin. All entries are rounded outwards. Neighbouring rows share an exact value of $x$.

The union of the segments covers $0.25703\le a\le1.022358$, which contains the interval of Theorem \ref{thm:modes}. Over all patches $0.00464<\beta<0.49443$, and the smallest lower bound for $|W|$ is $9.92\times10^{-8}$, on the last segment.

![Certified lower bounds for $|W|$ on each of the 252 patches, against the distance $1.0223758-a$ to the numerical value of the extremal spin, on logarithmic scales. Colours and markers separate neighbouring segments. The extremal spin is to the right.](figures/w_bound.png){width=95%}

<!-- audio-description
On logarithmic scales the lower bounds fall from 0.4 at spin 0.257 to about one ten-millionth at the last segment, following a smooth curve, with no sign of a zero in between.
-->

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:modes}]
```
Section [3.2](#sec.newton) gives on each patch one mode with $m=2$ and even $S$, continuous in $x$, with the enclosures of $\beta$ and $W$ in Table 2. The joins make these one branch over the whole $x$-interval. By Section [3.1](#sec.patches) this is a continuous branch over the corresponding interval of spins, which contains $[0.2571,1.02235]$. The bounds in the theorem are weaker than those in the table.
```{=latex}
\end{proof}
```

Several checks support the computation without being part of the proof. Runs that ought to fail do fail: a branch with azimuthal number $m=1$ and lowest angular index, for which numerically $\beta$ reaches $1/2$ near $a=1.02$, stops there; a wrong $m$, a displaced starting value and an upper bound for $\beta$ set below its true value are all rejected.

# The mode at the Cauchy horizon {#sec.exponent}

Let $dr^*/dr=\Xi(r^2+a^2)/\Delta$ and $dr^\#/dr=\Xi a/\Delta$. The outgoing coordinates in the interior are $u=t-r^*$ and $\varphi_{\mathrm o}=\varphi-r^\#$. In the coordinates $(u,r,\theta,\varphi_{\mathrm o})$ the metric has no $dr^2$ term, its other terms with $dr$ are $-\frac2\Xi\,du\,dr+\frac{2a\sin^2\!\theta}{\Xi}\,dr\,d\varphi_{\mathrm o}$, and no coefficient contains $1/\Delta$. The determinant is unchanged. So the metric is smooth and nondegenerate across $r=r_-$, and the set $\{r=r_-,\ u\text{ finite}\}$ is the right Cauchy horizon $\mathcal{CH}_R^+$. As $r$ decreases to $r_-$ we have $r^*\to+\infty$.

```{=latex}
\begin{lemma}[exponent at the Cauchy horizon]\label{lem:exponent}
```
Let $\omega$ be a mode of Theorem \ref{thm:modes}, and put $y=r-r_->0$ and
$$\nu=-\frac{2iK(r_-)}{\Delta'(r_-)}=-\frac{i(\omega-m\Omega_-)}{\varkappa}. \tag{13}$$
Then $\mathrm{Re}\,\nu=\beta$, and near every point of $\mathcal{CH}_R^+$ the mode is
$$\psi=e^{-i\omega u+im\varphi_{\mathrm o}}\,S(\cos\theta)\,\bigl[A\,h_1(r)+B\,y^{\nu}h_2(r)\bigr], \tag{14}$$
where $h_1$ and $h_2$ are analytic near $r_-$ and equal to $1$ there.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-exponent
label: PROVED
-->

```{=latex}
\begin{proof}
```
From (5) and $K(r_-)=\Xi(r_-^2+a^2)(\omega-m\Omega_-)$ we get $K(r_-)/\Delta'(r_-)=(\omega-m\Omega_-)/(2\varkappa)$, which gives the second form of $\nu$. As $\varkappa=-\kappa_-$ is real, $\mathrm{Re}\,\nu=\mathrm{Im}\,\omega/\varkappa=\beta$. Passing from $(t,\varphi)$ to $(u,\varphi_{\mathrm o})$ multiplies $R$ by $e^{-i\omega r^*+imr^\#}$, whose logarithmic derivative is $-i\Xi\bigl((r^2+a^2)\omega-am\bigr)/\Delta=-iK/\Delta$. So the factor is $y^{-iK(r_-)/\Delta'(r_-)}$ times a nonzero analytic function. It turns the exponent $+iK(r_-)/\Delta'(r_-)$ into $0$ and the exponent $-iK(r_-)/\Delta'(r_-)$ into $\nu$. Since $0<\mathrm{Re}\,\nu<1/2$, the difference of the exponents is not an integer, and there are no logarithms.
```{=latex}
\end{proof}
```

At fixed $t$ and $\varphi$ the same solution is $R=y^{iK(r_-)/\Delta'(r_-)}\bigl(A\,h_1+B\,y^\nu h_2\bigr)$ up to a nonzero analytic factor. The power in front has modulus of size $y^{-\beta/2}$, so the part with $B$ has size $y^{\beta/2}$ and the part with $A$, if $A\neq0$, has size $y^{-\beta/2}$. The coordinates $t$ and $\varphi$ are singular at the horizon. In regular coordinates the singular part has an exponent with real part $\beta$. At $a=0.5$, for example, $\nu\approx0.0206-1.0206\,i$.

```{=latex}
\begin{lemma}[the singular part]\label{lem:coefficient}
```
In (14), $B=0$ if and only if $W=0$. So $B\neq0$ for every mode of Theorem \ref{thm:modes}.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-coefficient
label: PROVED
-->

```{=latex}
\begin{proof}
```
Write $N(u_1,u_2)=u_1\Delta u_2'-u_2\Delta u_1'$, which is independent of $r$ for solutions of (6). Let $R_{\mathrm s}$ and $R_{\mathrm n}$ be the solutions with exponents $+iK(r_-)/\Delta'(r_-)$ and $-iK(r_-)/\Delta'(r_-)$. They are independent, because the exponents differ, and so $N(R_{\mathrm n},R_{\mathrm s})\ne0$. By the proof of Lemma \ref{lem:exponent}, $R_{\mathrm{in}}=A'R_{\mathrm s}+B'R_{\mathrm n}$, where $A'$ and $B'$ are nonzero multiples of $A$ and $B$. Then $W=N(R_{\mathrm{in}},R_{\mathrm s})=B'\,N(R_{\mathrm n},R_{\mathrm s})$. The normalisation used in the computation multiplies each solution by a nonzero constant, which does not change whether $W$ is zero.
```{=latex}
\end{proof}
```


# Generic smooth data {#sec.generic}

In this section $a\in[0.2571,1.02235]$ is fixed, $\omega$ is the mode of Theorem \ref{thm:modes} at this $a$, and $\psi_{\mathrm m}$ is the corresponding solution of $\Box_g\psi=0$. The mode is not itself a wave with good data: it grows towards the past horizons, where it is not smooth. We cut its data off on a spacelike surface and show that the solution near the Cauchy horizon does not notice the cut.

## Two time functions {#sec.time}

Let $v=t+r^*$ and $u=t-r^*$, and let $b(r)=\Xi\bigl((r^2+a^2)/\Delta-1\bigr)$. In what follows a time function is a function with timelike gradient.

```{=latex}
\begin{lemma}[time functions]\label{lem:time}
```
For all $r>0$ the functions $v-\Xi r$ and $u+\Xi r$ have timelike gradient wherever the corresponding coordinates are regular. Orient the exterior by $t$. Then $v-\Xi r$ increases to the future in the exterior and, across the future event horizon $\mathcal H_R^+$, in the interior, where $r$ decreases to the future. In the interior $\tau_*=-(u+\Xi r)$ also increases to the future, and it is smooth across $\mathcal{CH}_R^+$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-time
label: PROVED
-->

```{=latex}
\begin{proof}
```
We have $d(v-\Xi r)=dt+b\,dr$ and $d(u+\Xi r)=dt-b\,dr$. By (4), both have
$$\rho^2|\nabla\,\cdot\,|^2=\Delta b^2+\frac{\Xi^2a^2\sin^2\!\theta}{\Delta_\theta}-\frac{\Xi^2(r^2+a^2)^2}{\Delta}=\Xi^2\Bigl[\Delta-2(r^2+a^2)+\frac{a^2\sin^2\!\theta}{\Delta_\theta}\Bigr]\le-\Xi^2r^2, \tag{15}$$
because $\Delta\le r^2+a^2$ for $r>0$ and $\Delta_\theta\ge1$. The right side is finite at the roots of $\Delta$, so the statement extends across the horizons on which $v$ or $u$ is regular. In the exterior $g^{-1}(dt,d(v-\Xi r))$ has the sign of $a^2\sin^2\!\theta/\Delta_\theta-(r^2+a^2)^2/\Delta<0$, so $v-\Xi r$ increases to the future there, and by continuity of the time orientation also in the interior. In the interior $\Delta<0$, and
$$\rho^2g^{-1}\bigl(d(v-\Xi r),dr\bigr)=\Delta b=\Xi(r^2+a^2-\Delta)>0,$$
so $r$, which has timelike gradient there, decreases to the future. Also
$$\rho^2g^{-1}\bigl(d(v-\Xi r),d(u+\Xi r)\bigr)=|\Delta|\,b^2+\frac{\Xi^2a^2\sin^2\!\theta}{\Delta_\theta}+\frac{\Xi^2(r^2+a^2)^2}{|\Delta|}>0 .$$
Two timelike covectors with a positive product lie in opposite cones. So $u+\Xi r$ decreases to the future and $\tau_*$ increases. It is smooth across $\mathcal{CH}_R^+$ because $u$ and $r$ are coordinates there.
```{=latex}
\end{proof}
```

## The data surface {#sec.surface}

In the exterior a function $t+H(r)$ has timelike gradient exactly when $H'(r)$ lies in an open interval that is symmetric about $0$, by (4). By Lemma \ref{lem:time} this interval contains $b$ and $-b$, and hence $(1-2c)b$ for every $c\in[0,1]$. Choose $\varepsilon>0$ small and a smooth function $c(r)$ with values in $[0,1]$ such that

- $c=0$ for every $r\le r_++\varepsilon$, so in the whole interior and slightly beyond the event horizon;
- $c$ changes from $0$ to $1$ only at values of $r$ in the open exterior, between $r_++\varepsilon$ and $r_c-\varepsilon$;
- $c=1$ for every $r\ge r_c-\varepsilon$.

Put $\tau_0=t+\int(1-2c)\,b\,dr$, with the constant of integration chosen so that $\tau_0=v-\Xi r$ for $r\le r_++\varepsilon$. For $r\ge r_c-\varepsilon$ it equals $u+\Xi r$ up to a constant. Convex combinations of $b$ and $-b$ are used only in the exterior, where they are allowed. In the interior $\tau_0$ is exactly the function $v-\Xi r$ of Lemma \ref{lem:time}. Define $\varphi_0=\varphi+\Phi(r)$ in the same way, so that $\varphi_0$ is regular at both horizons. For a small $d_c>0$, the coordinates $(\tau_0,r,\theta,\varphi_0)$ are regular on
$$N=\{\,r_-<r<r_c+d_c\,\},$$
which contains $\mathcal H_R^+$ and the future cosmological horizon $\mathcal H_c^+$, and $\tau_0$ is a smooth time function on $N$.

Fix $0<d<r_+-r_-$ and set
$$\Sigma_0=\{\,\tau_0=0,\ r_+-d\le r\le r_c+d_c/2\,\}.$$
This is a compact spacelike surface, and it is acausal in $N$ because it lies in a level set of a time function. Let $\mathcal D$ be the interior of its domain of dependence in $N$. It is globally hyperbolic, and smooth data on $\Sigma_0$ have a unique smooth solution of $\Box_g\psi=0$ on $\mathcal D$ [HE, Chapters 6 and 7], [Wa, Theorem 10.1.2], [BGP, Theorem 3.2.11]. If $\Sigma_0$ is part of a larger Cauchy surface, extending the data to it changes nothing on $\mathcal D$.

On the part of $\{\tau_0=0\}$ in the interior we have $v=\Xi r$, and therefore
$$\tau_*=k(r):=2(r^*-\Xi r),\qquad k'(r)=2\,\Xi\Bigl(\frac{r^2+a^2}{\Delta}-1\Bigr)<0,$$
with $k\to-\infty$ at $r_+$ and $k\to+\infty$ at $r_-$. Fix $0<d_1<d$ and define
$$\mathcal{CH}_0=\{\,p\in\mathcal{CH}_R^+:\ \tau_*(p)<k(r_+-d_1)\,\},\qquad \Sigma_1=\{\,\tau_0=0,\ r_+-d_1<r\le r_c\,\}. \tag{16}$$
On $\mathcal{CH}_R^+$ we have $\tau_*=-u-\Xi r_-$, so $\mathcal{CH}_0$ is a set $\{u>u_0\}$. As $d_1$ tends to $r_+-r_-$, $u_0$ tends to $-\infty$, and every point of $\mathcal{CH}_R^+$ is in $\mathcal{CH}_0$ for a suitable choice of $d$ and $d_1$.

![The causal picture, drawn for a section of constant angles. The data surface $\Sigma_0$ crosses both future horizons. A causal curve that starts near a point $p$ of $\mathcal{CH}_0$ and runs to the past stays in the shaded region and meets the part $\Sigma_1$ of the surface, on which the data of the mode are not cut off. The cut-off acts only near the two ends of $\Sigma_0$.](figures/causal.png){width=95%}

<!-- audio-description
A Penrose diagram with the interior diamond above and to the left of the exterior diamond. A curve crosses the event horizon and the cosmological horizon. From a small box at the right Cauchy horizon the shaded causal past reaches the curve strictly inside its two ends.
-->

Figure 3 shows two dimensions only. The next lemma proves what it suggests, with rotation included.

## The past of a point near the Cauchy horizon {#sec.past}

```{=latex}
\begin{lemma}[domain of dependence]\label{lem:past}
```
Let $p\in\mathcal{CH}_0$. For every small enough open box $U$ around $p$ in the coordinates $(u,r,\theta,\varphi_{\mathrm o})$, with $U_{\mathrm{int}}=U\cap\{r>r_-\}$, every past inextendible causal curve in $N$ from a point of $U_{\mathrm{int}}$ meets $\Sigma_1$. Hence $U_{\mathrm{int}}\subset\mathcal D$, and a solution on $U_{\mathrm{int}}$ depends only on its data on $\Sigma_1$. If $K'\subset U_{\mathrm{int}}$ is compact, then $J^-(K')\cap\{\tau_0\ge0\}$ is compact.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-past
label: PROVED
-->

```{=latex}
\begin{proof}
```
Near $\mathcal{CH}_R^+$ the coordinate $u$ is bounded and $r^*\to+\infty$, so $\tau_0=v-\Xi r=u+2r^*-\Xi r\to+\infty$. We take $U$ with compact closure and so small that $\tau_*<k(r_+-d_1)$ and $\tau_0>0$ on $U_{\mathrm{int}}$. Let $q\in U_{\mathrm{int}}$ and follow a past directed causal curve from $q$ as long as $\tau_0\ge0$.

*While the curve is in the interior*, $r$ increases along it, so $r\ge r(q)>r_-$, and $\tau_*$ decreases, by Lemma \ref{lem:time}. It leaves the interior, if at all, through $\mathcal H_R^+$, since the other part of $\{r=r_+\}$ is at $v=-\infty$ and here $v\ge\Xi r$.

*Once it is outside the black hole*, it stays in $r_+\le r\le r_c$. It cannot return to the interior, because future directed causal curves cross $\mathcal H_R^+$ only inwards. It cannot reach $r>r_c$, because future directed causal curves cross $\mathcal H_c^+$ only outwards. At the past event horizon $v\to-\infty$ and at the past cosmological horizon $u\to-\infty$, so $\tau_0\to-\infty$ at both, and neither is reached while $\tau_0\ge0$.

So as long as $\tau_0\ge0$ the curve stays in the set
$$Q=\{\,0\le\tau_0\le\tau_0(q),\ r(q)\le r\le r_c\,\},$$
which is a compact subset of $N$. Since $\tau_0$ is a time function, $N$ is stably causal, and a past inextendible causal curve cannot stay in a compact set of a strongly causal spacetime [HE, Proposition 6.4.7]. The curve therefore reaches $\tau_0=0$. If it does so in the interior, then $k(r)=\tau_*\le\tau_*(q)<k(r_+-d_1)$, and $r>r_+-d_1$ because $k$ is decreasing. Otherwise $r_+\le r\le r_c$. In both cases the point is on $\Sigma_1$.

All points near $q$ have the same property, and $\Sigma_1$ lies in the relative interior of $\Sigma_0$, so $q\in\mathcal D$. The statement on data follows from uniqueness. For compact $K'$ the set $J^-(K')\cap\{\tau_0\ge0\}$ is contained in $\{0\le\tau_0\le\max_{K'}\tau_0,\ \min_{K'}r\le r\le r_c\}$, which is compact, and it is closed because $\mathcal D$ is globally hyperbolic and $K'$ is compact.
```{=latex}
\end{proof}
```

The past of $p$ itself does not have compact closure in $N$. The proof uses only points $q$ with $r(q)>r_-$, and no uniform bound as $q\to p$ is claimed or needed.

## The cut-off mode {#sec.cutoff}

Let $f_{\mathrm m}$ be the data of $\psi_{\mathrm m}$ on $\Sigma_0$. Let $c_1(r)$ be smooth, equal to $1$ for $r_+-d_1\le r\le r_c$ and equal to $0$ near both ends of $\Sigma_0$. Put $f_0=c_1f_{\mathrm m}$, both components being multiplied by $c_1$.

```{=latex}
\begin{lemma}[one singular solution with smooth data]\label{lem:cutoff}
```
The data $f_0$ are smooth. For every $p\in\mathcal{CH}_0$ and every $U$ as in Lemma \ref{lem:past}, the solution $\psi_0$ with data $f_0$ equals $\psi_{\mathrm m}$ on $U_{\mathrm{int}}$, and $\psi_0\notin H^1(U_{\mathrm{int}})$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-cutoff
label: PROVED
-->

```{=latex}
\begin{proof}
```
*Smoothness.* The ingoing solution is analytic across $r_+$ in ingoing coordinates. Since $F_1=0$, it is a multiple of the outgoing solution at $r_c$, which is analytic across $r_c$ in outgoing coordinates. The function $S$ is $(1-z^2)^{m/2}$ times a function analytic near both poles, near $z=1$ by construction and near $z=-1$ by $F_2=0$ and parity, so $S(\cos\theta)e^{im\varphi}$ is smooth on the sphere. Hence $\psi_{\mathrm m}$ is a smooth solution on $N$, after $d_c$ is reduced if necessary, and $f_0$ is smooth.

*Equality.* On $\Sigma_1$ we have $f_0=f_{\mathrm m}$. By Lemma \ref{lem:past}, $\psi_0-\psi_{\mathrm m}$ vanishes on $U_{\mathrm{int}}$.

*No $H^1$ bound.* By Lemma \ref{lem:coefficient}, $B\neq0$. From (14), at fixed $u,\theta,\varphi_{\mathrm o}$,
$$\partial_r\psi_{\mathrm m}=e^{-i\omega u+im\varphi_{\mathrm o}}\,S(\cos\theta)\,\bigl[\,B\,\nu\,y^{\nu-1}(1+O(y))+O(1)\,\bigr], \tag{17}$$
and $\nu\ne0$ because $\mathrm{Re}\,\nu=\beta>0$. The zeros of $S$ are isolated, so $U_{\mathrm{int}}$ contains a product box $I_u\times(0,y_0)\times I_\theta\times I_\varphi$ on which $|S|$, $|e^{-i\omega u}|$ and the volume density are bounded below. With $|x_1+x_2|^2\ge\tfrac12|x_1|^2-|x_2|^2$ this gives constants $c'>0$ and $C$ with
$$\int_{U_{\mathrm{int}}}|\partial_r\psi_{\mathrm m}|^2\,dV\ \ge\ c'\int_0^{y_0}y^{2\beta-2}\,dy-C=+\infty,$$
since $\beta<1/2$. The coordinates $(u,r,\theta,\varphi_{\mathrm o})$ and the metric are smooth and nondegenerate up to $r=r_-$, so this is the usual $H^1$ norm.
```{=latex}
\end{proof}
```

The solution $\psi_0$ is bounded and continuous up to $\mathcal{CH}_0$. Only its derivative across the horizon fails to be square integrable.

## From one solution to generic data {#sec.category}

Let $X$ be the space of pairs $(\psi,n\psi)$ that are smooth on $\Sigma_0$ up to its boundary, with the seminorms $\lVert f\rVert_j=\lVert\psi\rVert_{C^j}+\lVert n\psi\rVert_{C^j}$. This is a Fréchet space, so it is completely metrizable and Baire's theorem holds in it. The argument uses only this, the continuity of the inclusion of $X$ into $H^1\times L^2(\Sigma_0)$, and $f_0\in X$. It therefore also holds for the closed subspace of data supported in a fixed smaller part of $\Sigma_0$ that contains the support of $f_0$.

Fix $U$ as in Lemma \ref{lem:past}, and let $K_1\subset K_2\subset\cdots$ be compact sets with smooth boundary that exhaust $U_{\mathrm{int}}$, each in the interior of the next. By Lemma \ref{lem:past} the sets $J^-(K_j)\cap\{\tau_0\ge0\}$ are compact in $\mathcal D$, and the standard energy estimate gives constants $C_j$ and $C_j'$ with
$$\lVert\psi\rVert_{H^1(K_j)}\le C_j\bigl(\lVert\psi\rVert_{H^1(\Sigma_0)}+\lVert n\psi\rVert_{L^2(\Sigma_0)}\bigr)\le C_j'\,\lVert f\rVert_1 . \tag{18}$$
The constants may grow with $j$. By Lemma \ref{lem:cutoff} they must.

```{=latex}
\begin{lemma}[the exceptional data]\label{lem:exceptional}
```
Let $V(U)$ be the set of $f\in X$ whose solution is in $H^1(U_{\mathrm{int}})$. Then $V(U)$ is a proper linear subspace of $X$, it is a countable union of closed nowhere dense sets, and it is Haar null.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-exceptional
label: PROVED
-->

```{=latex}
\begin{proof}
```
The set $V(U)$ is a linear subspace, and $f_0\notin V(U)$. Let $F_M$ be the set of $f$ with $\lVert\psi\rVert_{H^1(U_{\mathrm{int}})}\le M$. By monotone convergence this norm is the supremum over $j$ of the norms on $K_j$, each of which is continuous in $f$ by (18). So the norm is lower semicontinuous, $F_M$ is closed, and $V(U)=\bigcup_{M\in\mathbb N}F_M$.

Suppose $F_M$ contains a ball around $f_1$. For every $g\in X$ and small $s>0$ both $f_1$ and $f_1+sg$ are in $V(U)$, so $g\in V(U)$, and $V(U)=X$. This is a contradiction, so every $F_M$ is nowhere dense.

For the last claim, $V(U)$ is a Borel set. For each $f\in X$ there is at most one scalar $s$ with $f+sf_0\in V(U)$, since the difference of two such elements is a nonzero multiple of $f_0$. So Lebesgue measure on a segment in the direction $f_0$ gives measure zero to every translate of $V(U)$, which is the definition of a Haar null set.
```{=latex}
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:generic}, complex data]
```
The set $\mathcal{CH}_0$ is second countable. Choose countably many boxes $U_1,U_2,\dots$ as in Lemma \ref{lem:past} such that every neighbourhood of every point of $\mathcal{CH}_0$ contains one of them. Let $\mathcal G$ be the complement of $\bigcup_iV(U_i)$. By Lemma \ref{lem:exceptional} this union is a countable union of closed nowhere dense sets, so $\mathcal G$ is a $G_\delta$ set, and it is dense by Baire's theorem. A countable union of Haar null sets is Haar null.

Let $f\in\mathcal G$, $p\in\mathcal{CH}_0$ and let $U$ be a neighbourhood of $p$. Some $U_i$ lies in $U$, and $\psi\notin H^1(U_i\cap\{r>r_-\})$, so $\psi\notin H^1(U\cap\{r>r_-\})$. An extension of $\psi$ in $H^1_{\mathrm{loc}}$ near $p$ would restrict to an $H^1$ function on a small box of this kind, which is impossible.
```{=latex}
\end{proof}
```

**Data on a larger surface.** Let $\Sigma$ be a smooth spacelike Cauchy surface of a globally hyperbolic region that contains $\mathcal D$, with $\Sigma_0\subset\Sigma$. Restriction to $\Sigma_0$ is a continuous linear map $\pi$ from the smooth data on $\Sigma$ onto $X$, and by Seeley's extension theorem [S] it has a continuous linear right inverse $E$. So $\pi$ is open, and the preimage of a dense open set under $\pi$ is dense and open. Hence $\pi^{-1}(\mathcal G)$ is a dense $G_\delta$ set of data on $\Sigma$. Its complement is the union of the Borel subspaces $\pi^{-1}(V(U_i))$, none of which contains $Ef_0$, so it is Haar null by the argument of Lemma \ref{lem:exceptional}. Theorem \ref{thm:generic} therefore holds for generic smooth data on $\Sigma$ as well. The same holds for real data, with the space $X_{\mathbb R}$ and the function $\mathrm{Re}\,f_0$ of the next section.

The set $\mathcal G$ may depend on $a$, since $a$ is fixed throughout. We do not say that $V(U)$ is closed or that it has codimension one.

# Real data {#sec.real}

The mode has $m=2$ and is complex, while a scalar field is usually real. The metric is real, so $\mathrm{Re}\,\psi_0$ is the solution with the smooth real data $\mathrm{Re}\,f_0$.

```{=latex}
\begin{lemma}[real singular solution]\label{lem:real}
```
For every $U$ as in Lemma \ref{lem:past}, $\mathrm{Re}\,\psi_0\notin H^1(U_{\mathrm{int}})$ and $\mathrm{Im}\,\psi_0\notin H^1(U_{\mathrm{int}})$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-real
label: PROVED
-->

```{=latex}
\begin{proof}
```
On the product box of the proof of Lemma \ref{lem:cutoff}, (17) gives
$$\partial_r\,\mathrm{Re}\,\psi_0=\mathcal B\cos\bigl(2\varphi_{\mathrm o}+q\bigr)+E,\qquad \mathcal B=|B\,\nu\,S\,e^{-i\omega u}|\,y^{\beta-1}\ge c''y^{\beta-1},\qquad |E|\le C(1+y^\beta).$$
The phase $q$ depends on $u$, $r$ and $\theta$, and it oscillates as $y\to0$ because $\nu$ is not real, but it does not depend on $\varphi_{\mathrm o}$. For an interval $I$ of length $|I|>0$ and every real $q$,
$$\int_I\cos^2(2\varphi+q)\,d\varphi\ \ge\ \frac{|I|}{2}-\frac{|\sin(2|I|)|}{4}>0,$$
and this bound does not depend on $q$. We integrate over $\varphi_{\mathrm o}$ first and then over the other variables, and conclude as in Lemma \ref{lem:cutoff} that the integral is infinite. For the imaginary part the cosine is replaced by a sine, and the same bound holds.
```{=latex}
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:generic}, real data]
```
Let $X_{\mathbb R}$ be the real Fréchet space of real data. Lemma \ref{lem:exceptional} and the proof for complex data use only linearity, the estimate (18) and one element of the space outside every $V(U)$. By Lemma \ref{lem:real}, $\mathrm{Re}\,f_0$ is such an element of $X_{\mathbb R}$. So the same argument applies with $X_{\mathbb R}$ in place of $X$.
```{=latex}
\end{proof}
```

# Concluding remarks {#sec.end}

On the interval of spins treated here, one quasinormal mode decides the question for generic smooth data. It decays slowly compared with the surface gravity of the Cauchy horizon, so its derivative there is not square integrable, and the nonvanishing number $W$ shows that the singular part is really present. The cut-off and the category argument use nothing specific to $\Lambda M^2=0.06$ and apply to any subextremal Kerr-de Sitter black hole with a mode for which $0<\beta<1/2$, $m\ne0$ and $W\neq0$, because Lemma \ref{lem:time} holds for all parameters.

The certified values of $\beta$ come within $0.006$ of $1/2$ on the last patch. The theorem does not cover the limit $a\to a_{\max}$, spins below $0.2571$ or other values of $\Lambda M^2$.

The theorem concerns one mode. It does not say that this mode is the slowest one, and no strip of the complex frequency plane is shown to be free of modes. For generic blow-up one slow mode is enough. No upper bound for the regularity of generic waves beyond the failure of $H^1$ is proved. The equation studied is linear, on a fixed metric.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/kerr-ds-strong-cosmic-censorship (DOI: 10.5281/zenodo.25620982).

The repository contains:

- `code/kds_interval02.c`, the interval program behind Theorem \ref{thm:modes}, and `code/segments.txt`, the list of the 24 segments;
- `code/link_check.py`, which checks in exact rational arithmetic that patches and segments join;
- `code/check03.py`, which checks the identities of Sections [4](#sec.exponent), [5](#sec.generic) and [6](#sec.real) symbolically and numerically;
- `code/replay02.sh`, which builds the program, inspects the binary and reruns everything;
- `code/replay_segment.sh`, which reruns a single segment;
- `code/make_figures.py`, which draws the figures from the archived output;
- `results/`, the archived output for all 252 patches, the runs that are meant to fail, and `SHA256SUMS`.

The program is written in C99 and uses only binary64 additions, subtractions, multiplications and divisions, rounded upwards, with lower ends stored with reversed sign. It was compiled with gcc 13.3.0 on x86-64 with the options `-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`. The outputs at optimisation levels `-O0` and `-O2` are byte-identical on all 24 segments, and a disassembly of both binaries contains no fused multiply-add, no hardware square root and no x87 instruction. The SHA-256 of the concatenated output, written on two lines, is

```
522cf34df4d87743cd088d2e07adfe0a
66f1209af3cd845e4a78e6539360c6ee
```

To reproduce the results:

```bash
cd code
bash replay02.sh out 4
python3 link_check.py ../results/segments
python3 check03.py
```

The first command compares the two optimisation levels, and its output can be compared with `results/segments`. It takes about 40 CPU minutes at `-O2` and longer at `-O0`. The interval program needs only a C compiler and Python 3; `check03.py` also needs mpmath and sympy.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.references .unnumbered}

[BGP] C. Baer, N. Ginoux, F. Pfaeffle, *Wave equations on Lorentzian manifolds and quantization*, ESI Lectures in Mathematics and Physics, European Mathematical Society (2007), [arXiv:0806.1036](https://arxiv.org/abs/0806.1036).

[CCDHJ] V. Cardoso, J. L. Costa, K. Destounis, P. Hintz, A. Jansen, *Quasinormal modes and strong cosmic censorship*, Phys. Rev. Lett. 120 (2018), 031103, [arXiv:1711.10502](https://arxiv.org/abs/1711.10502).

[CF] J. L. Costa, A. T. Franzen, *Bounded energy waves on the black hole interior of Reissner-Nordström-de Sitter*, Ann. Henri Poincaré 18 (2017), 3371-3398, [arXiv:1607.01018](https://arxiv.org/abs/1607.01018).

[Chr] D. Christodoulou, *The formation of black holes in general relativity*, EMS Monographs in Mathematics, European Mathematical Society (2009), [arXiv:0805.3880](https://arxiv.org/abs/0805.3880).

[D1] S. Dyatlov, *Quasi-normal modes and exponential energy decay for the Kerr-de Sitter black hole*, Comm. Math. Phys. 306 (2011), 119-163, [arXiv:1003.6128](https://arxiv.org/abs/1003.6128).

[D2] S. Dyatlov, *Exponential energy decay for Kerr-de Sitter black holes beyond event horizons*, Math. Res. Lett. 18 (2011), 1023-1035, [arXiv:1010.5201](https://arxiv.org/abs/1010.5201).

[D3] S. Dyatlov, *Asymptotics of linear waves and resonances with applications to black holes*, Comm. Math. Phys. 335 (2015), 1445-1485, [arXiv:1305.1723](https://arxiv.org/abs/1305.1723).

[DERS] O. J. C. Dias, F. C. Eperon, H. S. Reall, J. E. Santos, *Strong cosmic censorship in de Sitter space*, Phys. Rev. D 97 (2018), 104060, [arXiv:1801.09694](https://arxiv.org/abs/1801.09694).

[DRS] O. J. C. Dias, H. S. Reall, J. E. Santos, *Strong cosmic censorship: taking the rough with the smooth*, J. High Energy Phys. 2018, no. 10, 001, [arXiv:1808.02895](https://arxiv.org/abs/1808.02895).

[DSR] M. Dafermos, Y. Shlapentokh-Rothman, *Rough initial data and the strength of the blue-shift instability on cosmological black holes with $\Lambda>0$*, Class. Quantum Grav. 35 (2018), 195010, [arXiv:1805.08764](https://arxiv.org/abs/1805.08764).

[G] D. Garman, *Rotating Kerr-de Sitter scalar dipole quasinormal modes: certified rotational split and damping enclosures*, version 1.0.0, software release (2026), <https://github.com/idirectships/solved-conjectures/releases/tag/kerr-de-sitter-dipole-qnm-v1.0.0>.

[H] P. Hintz, *Mode stability and shallow quasinormal modes of Kerr-de Sitter black holes away from extremality*, J. Eur. Math. Soc. 27 (2025), 4891-4996, [arXiv:2112.14431](https://arxiv.org/abs/2112.14431).

[H2] P. Hintz, *Mode stability for the Klein-Gordon equation on subextremal Kerr-de Sitter spacetimes*, preprint (2026), [arXiv:2608.25868](https://arxiv.org/abs/2608.25868).

[HE] S. W. Hawking, G. F. R. Ellis, *The large scale structure of space-time*, Cambridge University Press (1973).

[HV] P. Hintz, A. Vasy, *Analysis of linear waves near the Cauchy horizon of cosmological black holes*, J. Math. Phys. 58 (2017), 081509, [arXiv:1512.08004](https://arxiv.org/abs/1512.08004).

[HV2] P. Hintz, A. Vasy, *The global non-linear stability of the Kerr-de Sitter family of black holes*, Acta Math. 220 (2018), 1-206, [arXiv:1606.04014](https://arxiv.org/abs/1606.04014).

[P] M. Perreault, *A quasinormal-mode free strip and linear scalar strong cosmic censorship on an open family of Reissner-Nordström-de Sitter black holes*, preprint (2026), doi:10.5281/zenodo.25582453.

[S] R. T. Seeley, *Extension of $C^\infty$ functions defined in a half space*, Proc. Amer. Math. Soc. 15 (1964), 625-626, doi:10.1090/S0002-9939-1964-0165392-8.

[V] A. Vasy, S. Dyatlov, *Microlocal analysis of asymptotically hyperbolic and Kerr-de Sitter spaces*, main text by A. Vasy and appendix by S. Dyatlov, Invent. Math. 194 (2013), 381-513, [arXiv:1012.4391](https://arxiv.org/abs/1012.4391).

[Wa] R. M. Wald, *General relativity*, University of Chicago Press (1984).
