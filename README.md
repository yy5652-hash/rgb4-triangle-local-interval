# The RGB4 triangle-network distribution is local on an interval inside the conjectured nonlocal range

**Yi Yu**

Zenodo: [doi:10.5281/zenodo.24681921](https://doi.org/10.5281/zenodo.24681921) (version 1.0; all versions: [doi:10.5281/zenodo.24681920](https://doi.org/10.5281/zenodo.24681920))

Pozas-Kerstjens, Gisin and Renou (Phys. Rev. Lett. 130, 090201 (2023)) proved that the RGB4 distribution P_u of the triangle network is nonlocal for u in a middle interval, and expressed the expectation that P_u is nonlocal for every u with 1/√2 < u < u₀ ≈ 0.8860041, where u₀ is the threshold of the token-counting proof of Renou et al. (2019). This note shows that this full-interval expectation fails:

1. **Exact local model at a witness.** At u = 21/√562 ≈ 0.8858315, three independent sources with seven states each and deterministic responses reproduce P_u exactly.
2. **A whole interval.** The same construction, with parameters in closed form, is a triangle-local model for every u ∈ [21/√562, u₀].
3. **Exact verification.** At the witness all source weights lie in a degree-six number field and all 64 Born probabilities are rational; the 64 equalities are verified in exact arithmetic in that field and, for the whole interval, as polynomial identities modulo the defining relations of the parameters.
4. **Open.** Where in (1/√2, 21/√562) the transition from nonlocal to local takes place remains open.

**Earlier work.** The RGB4 family and its nonlocality for u₀ < u < 1 are due to Renou et al. (2019), whose Appendix D describes an endpoint local construction with numerical support for its direction-0 parameters; this note establishes endpoint locality exactly and extends it into the interior. The middle-interval nonlocality and the full-interval expectation are due to Pozas-Kerstjens, Gisin and Renou (2023). Plávala (arXiv:2611.20866) studies RGB4 with randomized routing. To the best of our knowledge, an exactly verified triangle-local model on a nondegenerate interval below u₀ has not appeared before; a targeted literature check was updated on 30 November 2026.

**Files**
- `PAPER_rgb4.pdf` (6 pages) and `PAPER_rgb4.tex`
- `anc/`: exact witness check in the number field, symbolic interval identities (Gröbner basis), high-precision numerical cross-check, recorded outputs and SHA-256 checksums. Run `cd anc && sh run_all.sh [python]` (a few seconds; Python 3 with SymPy and mpmath; see `anc/README.md`).

**Review.** AI-assisted reviews only. GPT-6 Pro (OpenAI) and a Claude referee (Anthropic) reviewed the release version; their findings were applied in this version, and both confirmed the final changes. **There has been no human peer review.**

**AI use.** OpenAI Codex (GPT-6.2) and Anthropic Claude Code (Claude Opus 5.5) were used for derivations, constructions, scripts, exact checks and writing; OpenAI ChatGPT (GPT-6 Pro) for referee reports and literature checks; DeepSeek for applying the agreed referee edits. The author is responsible for the content.

**License.** The paper and the README files: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts and data in `anc/`: MIT (see `LICENSE`).
