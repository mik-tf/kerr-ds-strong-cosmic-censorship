---
title: 'Test waves at the inner horizon of rotating black holes with one value of the cosmological constant'
description: "An introduction, almost without equations, to a proof that waves become infinitely steep at the inner horizon of rotating black holes in an expanding universe, for one value of the cosmological constant."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
monofont: "Latin Modern Mono"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Test waves at the inner horizon of rotating black holes"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

**Abstract.** Inside a rotating black hole there is a surface beyond which the laws of physics, as Einstein wrote them, no longer predict what happens. Roger Penrose proposed that nature always destroys this surface. In a universe that expands faster and faster, whether this is true depends on a contest between two rates. This introduction explains, almost without equations, how a computer-assisted proof settles the contest for test waves, at one value of the cosmological constant, for a whole interval of spins that comes very close to the fastest possible one. It accompanies the research paper *Linear scalar strong cosmic censorship for Kerr-de Sitter black holes with $\Lambda M^2=0.06$ on an explicit spin interval*.

**Keywords.** rotating black hole; Cauchy horizon; strong cosmic censorship; computer-assisted proof; interval arithmetic; introductory text.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25620982](https://doi.org/10.5281/zenodo.25620982). This text is licensed under CC BY 4.0.*

# Three horizons {#sec.horizons .unnumbered}

Physics is about prediction. Tell a physicist everything about the world at one moment, and the equations say what comes next. Einstein's theory of gravity works in the same way almost everywhere. The exception treated here lies inside a rotating black hole.

The black holes in this text live in a universe whose expansion speeds up, as ours appears to do. The speeding up is described by a number called the **cosmological constant**. A rotating black hole in such a universe is called a **Kerr-de Sitter black hole**, after Roy Kerr, who found the rotating black hole in 1963, and Willem de Sitter, who studied the expanding empty universe in 1917.

It has three horizons, one inside the other. The outermost is the **cosmological horizon**: what lies beyond it is carried away by the expansion faster than light can come back. Next comes the **event horizon**, the surface of the black hole, from behind which nothing returns. Deep inside the black hole is a third one, the **Cauchy horizon**, named after the mathematician Augustin-Louis Cauchy.

The Cauchy horizon is where prediction stops. Up to that surface, everything is fixed by what the world was like before the traveller fell in. Beyond it, new influences can arrive that no earlier observation could have revealed. The equations then allow many different futures and do not choose between them.

# Penrose's idea {#sec.penrose .unnumbered}

**Strong cosmic censorship**, a conjecture going back to Roger Penrose, says that this surface does not survive in reality. The Cauchy horizon of the exact solution is smooth, but the exact solution describes a black hole that nothing ever disturbs. A real black hole is always disturbed a little by light and by gravitational waves. Someone who approaches the Cauchy horizon sees the whole later history of the outside world played in a finite time, faster and faster. Every wave that falls in is squeezed and gains energy without limit.

The conjecture therefore turns on whether this squeezing ruins the Cauchy horizon. In a universe without a cosmological constant the squeezing wins easily, because disturbances outside a black hole fade slowly. With a cosmological constant the disturbances leak away through the cosmological horizon as well, and they fade exponentially fast. Now there is a contest: fading outside against squeezing inside.

# One number decides {#sec.beta .unnumbered}

A disturbed black hole rings like a bell. Each of its tones has a pitch and a rate at which it fades. Physicists call these tones **quasinormal modes**. The strength of the squeezing at the Cauchy horizon is another rate, called its **surface gravity**. The contest is decided by the quotient
$$\beta=\frac{\text{fading rate of the tone}}{\text{surface gravity of the Cauchy horizon}} .$$
Small $\beta$ means that the tone fades slowly and the squeezing wins.

Near the Cauchy horizon a tone contains a part that behaves like $y^{\beta}$, where $y$ is the distance to the horizon. When $\beta$ is less than $1$ this curve arrives at the horizon with infinite steepness. The wave itself stays finite. What matters is the energy stored in its steepness, which is found by adding up the square of the slope.

![Two waves near the Cauchy horizon, which lies at distance zero. Left: both waves reach the horizon with an infinite slope. Right: the energy in the slope between the marked distance and one. It stays bounded for the exponent 0.75 and grows without bound for the exponent 0.25.](figures/edge.png){width=95%}

<!-- audio-description
Two graphs side by side. On the left two curves fall to zero as the distance to the horizon goes to zero, and the one with the smaller exponent falls more abruptly. On the right the horizontal axis is the distance on a scale of powers of ten. One curve levels off near one. The other climbs without end as the distance shrinks.
-->

A short calculation shows where the border lies. The energy is finite when $\beta$ is greater than one half, and infinite when $\beta$ is one half or less. Demetrios Christodoulou proposed that the right question is whether the spacetime can be continued with enough regularity for Einstein's equations to make sense [Chr09]. For a test wave on a fixed black hole, the matching question is whether this energy is finite. So the question becomes: is there a tone with $\beta$ below one half?

For black holes that carry electric charge and do not rotate, Vitor Cardoso and four colleagues found in 2018 that the answer can be no [Car18]. Close to the largest possible charge all tones fade too quickly, and Penrose's idea fails in this simplified test. In the same year Oscar Dias, Felicity Eperon, Harvey Reall and Jorge Santos looked at rotating black holes [Dia18]. They found the opposite: some tone always fades slowly enough. Their reasoning is convincing physics, based on approximations for very high tones and on numerical computation. It is not a mathematical proof.

# What the paper proves {#sec.result .unnumbered}

The paper takes one value of the cosmological constant. In units where the mass of the black hole is $1$, it is $0.06$. At this value a black hole can have any spin up to about $1.02238$.

**The theorem on tones.** For every spin between $0.2571$ and $1.02235$, the black hole has a tone whose quotient $\beta$ lies between $0.0046$ and $0.4945$. That is below one half. Also, the part of the tone that behaves like $y^{\beta}$ is really there: the number in front of it is never zero.

![The quotient of the tone in the theorem for all spins covered. The dashed line is the border at one half.](figures/beta.png){width=95%}

<!-- audio-description
A graph with the spin on the horizontal axis and the quotient beta on the vertical axis. The curve starts near zero at spin one quarter, rises slowly, then rises steeply near the largest spin. It ends just below a dashed horizontal line at one half.
-->

The last sentence of the theorem matters. If the number in front were zero, the dangerous part would be missing and the argument would collapse. Dias, Eperon, Reall and Santos said openly that they saw no reason for it to vanish. The paper replaces this by a proof.

**The theorem on waves.** Take any spin in the interval, and let a wave start from smooth initial data. For all choices of the data except a negligible set, the energy in the slope of the wave is infinite near every point of the part of the Cauchy horizon that the data control.

"Negligible" has a precise meaning here. The exceptional data are so thinly spread that any of them can be turned into ordinary data by an arbitrarily small change. This is the best one can hope for. If the initial data are zero, then nothing happens at all, so some exceptions must be allowed.

# How a computer can prove something {#sec.computer .unnumbered}

A computer usually rounds. It stores about sixteen digits, and tiny errors add up. For a proof this will not do, and there is another difficulty: the interval contains infinitely many spins, and a computer can only treat finitely many cases.

**Interval arithmetic** solves both problems. The computer does not calculate with numbers but with ranges. Instead of saying that a quantity is about $0.33$, it says that the quantity lies between $0.33$ and $0.34$, and it rounds the lower end down and the upper end up at each step. The true value can never escape. The spin can be a range as well. One calculation then covers all spins in a small range at once.

The paper covers the whole interval of spins with $252$ such ranges, which are called patches. On each patch a test shows that there is exactly one tone in a small box, for every spin in the patch. A last check makes sure that neighbouring patches meet at a common end point and that both find the same tone there, so that the tones fit together into one unbroken curve. Close to the largest spin the horizons nearly touch and everything becomes delicate, so the patches there are very small.

The computer does the calculation, but people can check why it proves the theorem. The paper states each step as a lemma with a proof, and the program and its complete output are published.

# From one tone to almost all waves {#sec.generic .unnumbered}

One pure tone is not yet a realistic wave. Followed backwards in time, a fading tone grows without limit, and it is not smooth at all the places where initial data are prescribed. The second half of the paper repairs this.

The idea is to use a fact about waves: they do not travel faster than light. What happens at a place depends only on the data in its past. So one takes the pure tone on a suitable starting surface and smoothly switches it off outside a certain region. Near the Cauchy horizon the wave does not notice, because the switched-off part is too far away for its influence to arrive. This gives one smooth wave with infinite energy at the horizon.

The rest is a general principle. Suppose that some wave has finite energy at the horizon. Add a tiny multiple of the bad wave, and the sum has infinite energy. Good waves can therefore always be spoiled by a tiny change, and a standard theorem of analysis turns this into the statement that almost all waves are bad.

# What the theorem does not cover {#sec.open .unnumbered}

The theorem stops just short of the largest spin. The gap is about $0.00003$ in the spin. The theorem also says nothing about spins below $0.2571$ or about other values of the cosmological constant.

The waves in the paper are simple test waves that do not act back on the black hole. Penrose's question is about gravity itself, where the waves bend the space they travel in. The theorem says nothing about that question. What the paper gives is one clear case in which the simplified test comes out as Penrose expected, with a proof.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

This introductory text accompanies *Linear scalar strong cosmic censorship for Kerr-de Sitter black holes with $\Lambda M^2=0.06$ on an explicit spin interval*, by Michaël Perreault, published with its code and data at <https://github.com/mik-tf/kerr-ds-strong-cosmic-censorship>.

# References {#sec.references .unnumbered}

**[Car18]** V. Cardoso, J. L. Costa, K. Destounis, P. Hintz, A. Jansen, *Quasinormal modes and strong cosmic censorship*, Phys. Rev. Lett. 120 (2018), 031103, arXiv:1711.10502.

**[Chr09]** D. Christodoulou, *The formation of black holes in general relativity*, European Mathematical Society (2009), arXiv:0805.3880.

**[Dia18]** O. J. C. Dias, F. C. Eperon, H. S. Reall, J. E. Santos, *Strong cosmic censorship in de Sitter space*, Phys. Rev. D 97 (2018), 104060, arXiv:1801.09694.
