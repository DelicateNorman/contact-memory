# Rotational memory in contact charging

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each, including supervision and computing resources).

[18-page note](proof.pdf) · [Source](proof.md) · [Technical excerpts](trace.jsonl)

Sections 2–3 pose a new path-law question in a first-contact model of an insulating sphere and an accepting plate. The proposed law has two parts: a quadratic functional of the measured contact directions and a Gaussian term on a clock set by the overlap of two contact patches. Sections 4–15 give partial results for review. They establish the covariance limit and identify the conditional mean in any fixed-time subsequential joint limit with the orientation modes. They leave the residual law and process convergence open.

![Two-time covariance, variance and degree-one diagnostic](comparison.png)

At each inverse patch scale the path and operator points are offset slightly for legibility. The first two panels use both methods. The third uses sampled orientations. See §17 for the definitions of the three quantities. The estimates are for the model, not measured charges. A trajectory here means one simulated contact sequence. No laboratory data were used.

## Reproduce

Use C++17 (g++ and OpenMP) and Python 3 with NumPy, SciPy and Matplotlib. Run with assertions enabled. Pandoc, pdfLaTeX and the fonts in layout.tex are needed only for the note.

```sh
g++ -std=c++17 -Wall -Wextra -O3 -fopenmp sample.cpp -o sample
OMP_NUM_THREADS=3 ./sample 24 1 12000 65536 > a.dat
OMP_NUM_THREADS=3 ./sample 48 1 12000 65536 > b.dat
OMP_NUM_THREADS=3 ./sample 96 1 12000 131072 > c.dat
OMP_NUM_THREADS=3 ./sample 48 0 12000 65536 > iid.dat
OMP_NUM_THREADS=3 ./sample 48 1 2000 131072 > fine.dat
python3 -B readout.py 24 1 a.dat
python3 -B readout.py 48 1 b.dat
python3 -B readout.py 96 1 c.dat
python3 -B readout.py 48 0 iid.dat
python3 -B readout.py 48 1 fine.dat
OPENBLAS_NUM_THREADS=1 python3 -B operator_check.py 24 48 96 384
python3 -B compare.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

- **sample.cpp** takes inverse scale, κ, path count and angular CDF grid size. Zero in the κ slot selects independent orientations, not a motionless sphere. Use the given parameter ranges for this numerical diagnostic. The six output columns are two estimates of vacant area at time 1/2, two at time 1, the sum of the three squared degree-one mode statistics at time 1, and the average consecutive dot product. Each of the two area probes uses twice the final number of contacts in uniform test points. For the first two trajectories the code checks the grid search by brute force.
- **readout.py** reports the terminal mean, consecutive dot product, C, V and degree-one covariance in that order, with standard errors from 40 batches. The dot product target is exact, the remaining moment predictions are asymptotic. For the independent control the orientation statistic is turned off. In that run the split-grid variance was 0.28339; using a single probe's variance would give 1.13619 because it includes sampling error. Reading b.dat at half or twice the correct rotational clock fails the dot product check. The finer CDF run uses the same seeds for the first 2,000 paths; its estimates need not agree with the larger sample to the displayed digits.
- **operator_check.py** prints inverse scale, quadrature order, terminal mean, C and V at κ = 1. It uses two resolutions and harmonic cutoffs and retains the top eigenmode in each time interval. At 96 expect about 0.385455, 0.49656 and 2.04042 for the last three columns at order five. See §§16–17 for the approximation limits.
- **compare.py** regenerates the plot from the saved numerical output in trace.jsonl. The JSONL contains 15 timestamped selected technical checks, not a full transcript. The experimental and comparison references are linked in §18. We checked the author list against the published O'Hara et al. paper, which differs from the preprint.

For checking the proposed law, it is essential to match joint distributions with the same mode paths and to control tightness, or disprove convergence. Matching the variance or any finite set of simulations is not sufficient.

Searches included Physics Commons, arXiv, Crossref and DataCite for variants of tribocharging, surface depletion, repeated contacts, random coverage, vacant sets, shrinking caps and Wiener sausage fluctuations. These checks are not exhaustive.

Tools: OpenAI Codex (gpt-6.3-astra xhigh) for research, derivation, programming, verification and writing; Python, C++17, g++, OpenMP, NumPy, SciPy, SymPy, mpmath, Matplotlib, Ruff, Pandoc, TeX Live, Poppler, ImageMagick, Git, GitHub CLI, curl, arXiv, Crossref and DataCite. Original text, data and plot: CC BY 4.0. Code: Apache-2.0.
