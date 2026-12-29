# Arithmetic Sampling and Noise Amplification along Quadratic Irrational Orbits

Rotation sampling, paired Sudler products and distribution laws for harmonic recovery.

**Gabriel Magalhães Nunes Guimarães** · [ORCID](https://orcid.org/0000-0001-6289-2233) · Version 1.0.0 · 2026-12-29 · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[Read the preprint](arithmetic-sampling.pdf) · [LaTeX source](paper/main.tex) · [Reference tables](data/) · [Tests](tests/)

[Zenodo record](https://zenodo.org/records/25765169) · Version DOI (v1.0.0): [10.5281/zenodo.25765169](https://doi.org/10.5281/zenodo.25765169) · Concept DOI (all versions): [10.5281/zenodo.25765168](https://doi.org/10.5281/zenodo.25765168)

We study worst-case amplification in recovering the highest harmonic from an exact anchor and a noisy irrational rotation orbit. The interpolation formula pairs Sudler products at complementary indices. For period-two continued fractions with digits m and 2 we obtain uniform estimates around even-index convergents and a phase representation of the log gain below the denominator of index 2h with remainder O(h log(2m)). Uniform even sample counts yield a convolution law for fixed h as m grows and a Gaussian limit when h also grows with sqrt(h) log(2m) = o(m).

## Quick start

Use Python 3.12 with assertions enabled. Run from this directory. The full build needs pdfLaTeX, Latin Modern and standard LaTeX packages such as titlesec, caption and needspace. On a Debian-based system the package set used in the CI configuration includes texlive-latex-extra, texlive-fonts-recommended, lmodern and poppler-utils.

    python -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements.txt
    python -B reproduce.py all

On Windows activate with `.venv\Scripts\activate`. The Python commands are the same.

| Command | Output |
| --- | --- |
| `python -B reproduce.py test` | Unit tests only |
| `python -B reproduce.py check` | Tests, new tables, comparison with the references and regenerated vector plots |
| `python -B reproduce.py paper` | Two pdfLaTeX passes using the distributed figures, without running the experiments |
| `python -B reproduce.py all` | All tests and a fresh build with regenerated figures |

The rebuilt manuscript is in `build/arithmetic-sampling.pdf`. The checks use `build/data/`, leaving the original data untouched. The numeric comparison accepts small differences in selected floating columns with relative tolerance 5e-9 and absolute tolerance 5e-9, except singular values where the absolute tolerance is zero. Integer and categorical fields require exact equality. The experiment scripts also apply problem-specific checks. Differences in fonts and PDF metadata can change the binary PDF.

## Reproduce and extend

Use the following example from the repository root. The callable returns **log** gain. The finite experiment helper supports convergent indices 2 and 4. Use positive even counts in the allocated range through q+m.

    from experiments.orbits_check import orbit
    from math import exp
    alpha, p, q, gain, main = orbit(338, 2)
    print(q, exp(gain(q-1)), exp(gain(q+1)))

The expected values are approximately 677, 1.272516 and 17635.313520. The two sample counts change the interpolation degree. The anchor is exact.

## Tables and tests

- `orbits_checks.csv` compares the two shifts, the upper leading term and the limiting profiles for 104 examples. The program separately enumerates every error-sign pattern for eight small instances.
- `distribution_samples.csv` stores m, h, N, log gain divided by m, the predicted phase sum, the normalized gap from one split and its exact integer index.
- `distribution_summary.csv` marks each complete range in all_even. The 24 ranges contain 27,707 observations. Five ranges use 401 deterministic samples apiece. The CDF distances in these rows describe those samples.
- `limit_cdf.csv` subsamples the numerically convolved reference distribution every eight mesh steps. Calculations use all 8,192 intervals per phase before subsampling.
- Unit tests cover a floor tie, transfer of the two-state digit partition to uniform positive even counts, and numerical profile values.
- The split uses integer square roots and an exact binary search. Logarithmic products, the angular sweep and the convolution use floating point. The comparison is diagnostic. No simulated sample certifies an asymptotic bound.

## Source and citation

Build the paper manually by entering `paper/` and running `pdflatex main.tex` twice. The bibliography is embedded via `references.tex`. The file `references.bib` is provided for reuse. The source is independent of the other preprints. The original run used Python 3.12.16. See `data/reference.log` and the direct dependency pins.

Cite version 1.0.0 using `CITATION.cff` or `CITATION.bib`. The manuscript discloses AI assistance.

## License

The manuscript, source code, figures and data in this repository are licensed under the [Creative Commons Attribution 4.0 International License (CC-BY-4.0)](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE) for the full license text.
