# AI-Assisted Research on the Linnik–Goldbach Problem

This independent research project studies how small the total contribution of six powers of two can be in a Linnik–Goldbach representation. The latest candidate proof claims a total shift at most $N^{14/25}$ for all sufficiently large even integers $N$. The manuscript is available for independent mathematical review.

**Start with the [0.56 manuscript PDF](preprints/epsilon-056/main.pdf), [LaTeX source](preprints/epsilon-056/main.tex), or [reproduction archive](preprints/epsilon-056/six-power-056-english-paper-v1-frozen.zip).** The [proof and reference audit](preprints/epsilon-056/audit.md) identifies the analytic inputs for review. The [result ledger](RESULTS.md) records the scope of the finite checks. The [earlier stage manuscript](preprints/short-shift.pdf) is also available.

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

中文说明：本次公开 ε = 0.56 英文候选证明、审计和复现材料。计算证书覆盖列明的有限不等式。全文解析推导有待独立审查。
