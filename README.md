# RGB4 Is Local on [0.8404, 0.8860] and Nonlocal on (1/√2, 0.8384] in the Triangle Network

**Theorem: the RGB4 distribution P_u in the triangle network is triangle-local for every u in [u*, u0] = [0.84038145…, 0.8860041…] and nonlocal (unrestricted nonlocality) for every u in (1/√2, uN] = (0.70710678…, 0.83848579…]; the window uN < u < u* stays open. The title rounds inward.**

📄 PDF: [`PAPER_rgb4.pdf`](PAPER_rgb4.pdf) (this repository) · [Zenodo file](https://zenodo.org/records/24712994/files/Yu_2026_RGB4_triangle_local_interval.pdf)

Paper title in the PDF: *Exact local and nonlocal intervals for RGB4 in the triangle network*. Author: Yi Yu, New York University.

Zenodo: [doi:10.5281/zenodo.24712994](https://doi.org/10.5281/zenodo.24712994) (version 2.0; all versions: [doi:10.5281/zenodo.24681920](https://doi.org/10.5281/zenodo.24681920)).
Previous version: v1.0, [doi:10.5281/zenodo.24681921](https://doi.org/10.5281/zenodo.24681921) (seven-state locality result).

Pozas-Kerstjens, Gisin and Renou expected the RGB4 distribution Pu in the triangle network to be nonlocal throughout 1/√2<u<u0≈0.8860041. We give exact independent-source models for every u∈[u*,u0], with u*=0.84038145146999723…. The endpoint has full source sizes (5,5,6) and deterministic stations. We retain the seven-state model at u=21/√562, where all 64 probabilities agree exactly in a number field. Together with the published inflation range 0.7504≤u≤0.8101 of Pozas-Kerstjens, Gisin and Renou, an analytic parity bound, rational inflation duals and a transport that preserves source independence prove unrestricted nonlocality for 1/√2<u≤uN=0.83848579045100237…. The open window is uN<u<u*. In this window a constructive reduction isolates a single conditional binary triangle as the remaining feasibility problem. At 1-u²=16641/56641, a triangle-local model attains interference visibility 0.9998983333932528678…, while the supremum with a full source of at most four states is between 0.9924045854 and 0.992405. We supply exact certificates for the continuous intervals, source-support bounds and visibility brackets.

**Files**
- `PAPER_rgb4.pdf` and `PAPER_rgb4.tex`
- `anc/`: scripts, recorded outputs and SHA-256 checksums; see `anc/README.md` for the replay command.

**Review.** AI-assisted reviews only. GPT-6 Pro (OpenAI) and a Claude referee (Anthropic) reviewed the release version; their findings were applied in this version, and both confirmed the final changes. **There has been no human peer review.**

**AI use.** Anthropic Claude Code (Claude Opus 5.5) and OpenAI Codex (GPT-6.2) were used for derivations, scripts, checks and writing; OpenAI ChatGPT (GPT-6 Pro) for referee reports and literature checks; DeepSeek for applying agreed referee edits to the prior release. The author is responsible for the content.

**License.** The paper and the README files: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts and data in `anc/`: MIT (see `LICENSE`).
