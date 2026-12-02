# Proof map

The [English manuscript](../preprints/short-shift.pdf) contains the complete proposed argument for the stage theorem. These notes locate its components and record the review boundary.

| Component | Proof | Inputs |
| --- | --- | --- |
| Dyadic cover and rational intersection measure | [Setup](../preprints/sections/setup.tex) | Doubling, Markov's inequality, exact transfer rows, radial entropy |
| Low-height exceptional mass | [Windows](../preprints/sections/windows.tex) | Primitive zero density, zero-free regions, local zero kernel, explicit formula, Gallagher–Plancherel and induced Gauss sums |
| High-height exceptional mass | [Far arcs](../preprints/sections/far-arcs.tex) | Kumchev, unconditional ingredients of Li–Liu's proof and sharp transfer |
| From mass to a representation | [Reflection](../preprints/sections/reflection.tex) | Prime pair sieve, selected major arcs, signed energy, exact-denominator projections, annulus average |
| Finite comparisons | [Certificate methods](../preprints/sections/certification.tex) and [runnable code](../certificates/) | Exact rational signs, 8192 transfer cells, 659 moduli and full phase intervals |

The limiting argument fixes ε, then η, Δ, γ and all auxiliary losses, and only then sends N to infinity. At the example η = .786765, one may choose Δ = 10⁻⁷ and γ = .5000004, giving a high-far-shell squared-mass exponent .99999985. The parameter program also provides a generic rule with its own strictly admissible parameters.

- [Source locators](source-locators.md) identify the versions and the parts of each source used.
- [Review audit](review-audit.md) records key distinctions and outstanding independent checks.
