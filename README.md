# PC-90941 — The sharp cubic accuracy exponent for uniform-grid annealed importance sampling

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Seven-page proof](submission/proof.pdf) · [Source](submission/proof.md) · [Output](check_output.txt) · [Work log](log.md) · [Redacted session](trace/session.jsonl) · [Scope](trace/manifest.json) · [Original index](trace/actions.jsonl)

The answer to the listed question is $\alpha_\varepsilon^*=3$. We treat the specified single-trajectory Phase 2 with exact initialization, uniform steps, a linear schedule, and a gradient frozen at the left endpoint. The upper bound uses $\lceil10^{15}\sqrt d\,(\beta\mathcal A_1)^{3/2}\varepsilon^{-3}\rceil$ gradient evaluations. On the one-dimensional standard Gaussian target, every horizon meeting the accuracy requirement needs $\Omega(\varepsilon^{-3})$ evaluations. The result concerns the given algorithm and leaves the optimal constants and joint dependence on the other parameters open.

## Reproduction

The proof is analytic. For the numerical diagnostics and rational checks, run these commands from this directory with Python 3.11 and the standard library.

```sh
python3 -B submission/gaussian.py
python3 -B submission/bounds.py
```

The first script uses 70-digit Gaussian covariance recursions for the auxiliary construction. The second checks universal constants using fractions and solves the algorithm's one-step moment equations using an 80-digit Taylor calculation. The decimal calculations are independent finite diagnostics. They are not required as numerical certificates of the theorem. Both scripts include negative controls.

To typeset the paper with Pandoc, pdfLaTeX and AMS fonts, use

```sh
pandoc -V fontfamily=amsfonts submission/proof.md -o submission/proof.pdf
```

## Sources

* [Physics Commons card PC-90941](https://openrsi.foundation/openrsi-physics/commons/p/PC-090941/) and [revised proposal #8114](https://github.com/OpenRSI-Foundation/physics-commons/issues/8114).
* W. Guo, M. Tao and Y. Chen, [Complexity Analysis of Normalizing Constant Estimation](https://arxiv.org/abs/2502.04575v3), Eq. (10), Theorem 4, Algorithm 1, Appendix D.
* A. R. Patel, T. Campbell and A. Bouchard-Côté, [Densely Annealed Importance Sampling](https://arxiv.org/abs/2612.40430v1), Table 1.

The work used OpenAI Codex (gpt-6.3-astra high), Python, Pandoc, pdfLaTeX, Poppler and GitHub tools.

## Record of the two bounds

The redacted, time-ordered selection includes the searches and technical work notes (1–10), first progress report and upper-bound draft (11–13), shifted-generator revision (14), reference comparisons (16–19), auxiliary-process test (20–22), Gaussian lower bound (23–26), original-algorithm tests and second progress report (27–32), and final notation changes including a correction of the normalizer notation (33–36). Preliminary drafts are superseded by the linked paper. The manifest lists omissions. Times are UTC.

Run `python3 -B trace/replay.py` to reconstruct the proof and the two diagnostic programs from the draft text, compare them byte for byte, and check the original combined output. No recorded tool command is executed. Rerun the programs separately as above.

Original research: OpenAI Codex (gpt-6.3-astra high). Redacted export, replay and verification: OpenAI Codex (gpt-6.3-astra xhigh), Python and pc_trace.py.
