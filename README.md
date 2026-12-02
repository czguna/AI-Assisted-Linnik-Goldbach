# AI-Assisted Research on the Linnik–Goldbach Problem

This independent research project studies how small the total contribution of six powers of two can be in a Linnik–Goldbach representation. The draft manuscript gives an argument for every fixed ε > log(2)/(2 × 0.440505) = 0.786764259838078239… . The full analytic proof awaits independent review. The ε = 0.75 and arbitrary positive exponent problems remain open in this project.

**Start with the [manuscript PDF](preprints/short-shift.pdf) or the [LaTeX source](preprints/short-shift.tex).** Read the [proof map and audit](proofs/README.md) alongside it. The [result ledger](RESULTS.md) records which claims have finite checks, analytic proofs, conditional hypotheses or unresolved inputs.

| Directory | Contents |
| --- | --- |
| [preprints](preprints/) | The English manuscript, proof sections and bibliography |
| [proofs](proofs/) | Argument dependencies, source locators and audit notes |
| [certificates](certificates/) | Exact Python checks for finite inequalities and parameters |
| [formalization](formalization/) | Lean statements and the locked Mathlib toolchain |
| [research-notes](research-notes/) | Separate research records for ε = 0.75 and arbitrary η > 0 |
| [reproducibility](reproducibility/) | Build, checksums, draft release and archive metadata |

This collection draws on the publication structure of [openai/math](https://github.com/openai/math). Its result catalogue and separation of manuscripts from formal artifacts inform the layout. The project is independently maintained. AI contributions and their scope are recorded in [AI_DISCLOSURE.md](AI_DISCLOSURE.md).

ZG Chen maintains this project and credits ChatGPT for AI research assistance. See [release notes](reproducibility/github-release-v1.0-draft.md), [licensing terms](LICENSE) and [version history](CHANGELOG.md).

中文说明：本资料包的阶段阈值为严格不等式。Python 和 Lean 仅覆盖列明的有限命题。ε = .75 和任意固定正指数仍待解决。
