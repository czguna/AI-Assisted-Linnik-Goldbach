# Results and verification status

| Status | Meaning |
| --- | --- |
| Verified finite computation | The specified integer or rational assertions ran successfully. |
| Completed local analytic lemma | A paper proof is supplied for a bounded part of the argument, with its cited inputs. |
| Complete analytic argument awaiting independent review | A proof is presented for the whole claim. This status records the current review stage. |
| Conditional result | The conclusion follows if its stated input is established. |
| Open problem | The current arguments leave a named mathematical gap. |

| Claim | Status | Artifact and scope |
| --- | --- | --- |
| Six powers with total shift ≤ N^ε for each fixed ε > log(2)/(2 × 0.440505) | Complete analytic argument awaiting independent review | [English manuscript](preprints/short-shift.pdf). The quantifier allows the threshold in N to depend on ε. |
| Dyadic exceptional cover and reduced-shell intersection bound | Completed local analytic lemma | [Setup](preprints/sections/setup.tex). The directional part uses the exact transfer-vector certificate. |
| Low-height exceptional mass | Completed local analytic lemma | [Windows](preprints/sections/windows.tex). Depends on the cited zero-density and zero-free theorems. |
| Unconditional weak fourth moment and sharp transfer | Completed local analytic extraction, pending independent review of the external interface | [Far arcs](preprints/sections/far-arcs.tex). Uses the basic part of Li–Liu's proof, including the endpoint energy exponent at β = 1/2. |
| 2048 bands, transfer rows, phase intervals and reflection budget | Verified finite computation | [Certificates](certificates/). The reserve after the annulus and exceptional-mass allowance is strictly greater than 0.000007376875 before analytic error terms. |
| Twelve finite algebraic, mask and rational propositions | Lean-checked finite propositions | [Lean module](formalization/six-power-energy-good-revised-finite.lean). Analytic estimates and the main theorem are outside its scope. |
| Reflection with η = 0.75 | Conditional result | Requires a limsup exceptional squared mass at most 0.00213 N. |
| ε = 0.75 | Open problem | Dense primitive and near-primitive packages still need a full exceptional-mass bound. [Research note](research-notes/epsilon-075.md) |
| Every fixed η > 0 | Open problem | Requires an improved genuine sparse-shift prime moment or a different analytic mechanism. [Research note](research-notes/arbitrary-positive-exponents.md) |
