# Scaling Laws for Evaluation Ambiguity in AI Control

**Cheng-You Ho · Yale University**

This repository contains the numerical checks for Figures 5 and 6, the one-audit constant in Appendix D, and the audit-budget calculation in Supplement S1. The examples use constructed probability laws. There are no agent traces, model weights or external datasets to download.

## Reproduce the results

Use Linux with Bash, Python 3.12, g++, GNU coreutils, grep, sed, awk and cmp. On Debian or Ubuntu, the compiler and command-line utilities are available in `build-essential coreutils grep sed gawk diffutils`. The tested environment used Python 3.12.14 and g++ 14.2. Python packages are pinned in [requirements.txt](requirements.txt).

```sh
git clone --branch v1.0.1 https://github.com/Cyh1368/evaluation-ambiguity.git
cd evaluation-ambiguity
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
bash verify.sh
```

Allow several minutes on a single CPU. The first calculation can be quiet while it checks the one-audit recursion. After installation, verification runs offline in a temporary directory. It checks the supplied files against [MANIFEST.sha256](MANIFEST.sha256), compiles the C++ programs, recomputes the bounds from the supplied designs and checks the plotted coordinates. The final lines of a successful run are

```text
Verified 44 intervals, 44 residuals, 22 long horizons and 27 complete-correction marks.
All numerical checks passed.
```

For a quick integrity check alone, run `sha256sum --check --quiet MANIFEST.sha256`.

## Find a result

| Paper | Numerical inputs and results | What to look for |
| --- | --- | --- |
| Figure 5, top and middle | [Single-harm bounds](data/processed/sharp-asymptotics/figure6.csv) | For each report, run length and budget, compare `new_L` and `new_U` with `refined`. The residual is the bound minus the approximation. |
| Figure 5, bottom | [One-audit intervals](data/processed/evaluation-ambiguity-review/linked_intervals.csv) | The 22 rows with `m >= 1024` give the residual bounds for report B. |
| Figure 6 | [Complete-correction bounds](data/processed/evaluation-ambiguity-review/joint.csv) · [Designs](data/processed/evaluation-ambiguity-review/joint-designs.jsonl) | The plotted bounds are `new_L_norm` and `new_U_norm`. The refined approximation is provably closer in 7 cases. The ordering remains unresolved in 20. |
| Appendix D | [Integer bounds](data/processed/evaluation-ambiguity-review/linked_constant.csv) · [Rational check](scripts/evaluation_ambiguity_review/audit_constant.py) | Verify the enclosure of the constant in the one-audit expansion. |
| Supplement S1 | [Audit budgets](data/processed/m221/decision.csv) · [Bellman recursion](scripts/m221/decisions.py) | Divide each endpoint numerator by `denominator`. In the 5,000-action example, reaching 80% interception takes 134 audits with a late cue and 91 with the same cue at launch. |

The file names preserve earlier figure numbers and calculation identifiers so the verification scripts can use the original tables. The table above maps them to the manuscript. The [derivations](derivations/) explain the bounds. The [plot checker](scripts/m221/endpoints.py) compares numerical results with the LaTeX sources. Verification checks the supplied designs without repeating the parameter search or asserting that the search found optimal designs.

## Render the figures

With pdfLaTeX, latexmk, TikZ, booktabs, caption, microtype and parskip installed, run

```sh
latexmk -pdf -halt-on-error figures.tex
```

The two-page `figures.pdf` contains Figures 5 and 6 and the S1 table. TeX is optional for the numerical checks.

## License

The [MIT License](LICENSE) covers the verification and figure-rendering code, including the identical code in v1.0.0. The numerical data and mathematical derivations are outside the scope of this license.
