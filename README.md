# Escape tails at fixed Plummer moments

How large can the near-escape crossing flux be if the density and all velocity dispersions are given at every radius? The [research note](proof.pdf) defines the extremum and gives partial bounds, a family of equilibria and a comparison using the logarithmic mean. The value of the sharp subsequential constant remains open in this proposal.

Run `sh run.sh` with Python 3.12 and mpmath 1.3.0. Compare with [output.txt](output.txt). The rational certificates can also be checked without external packages by running `python3 -B lower.py`, `python3 -B upper.py` and `python3 -B controls.py` here. The independent numerical tests use mpmath. All scripts assume a local, trusted input of reasonable size. No network is needed.

## Checking a different lower bound

Use `python3 -B lower.py path/to/trial.json`. The six fields in [witness.json](witness.json) refer to Sections 6–9.

* Positive integers k, j and M with k < M select the angular components and smoothing kernel.
* z is an integer pair [numerator, denominator] with positive denominator and value strictly between zero and one. The scale ratio is z/(1−z).
* roots is an ordered list of three triples [a,b,c] giving disjoint brackets (a/c,b/c) strictly inside (0,1), with c positive. Each must certify the prescribed sign change of the radial polynomial. Narrow brackets may be needed to prove positivity of the distribution.
* target is an integer pair with positive denominator and value greater than one. For the supplied trial the target is 1.0015234. Acceptance proves the construction beats this target, conditional on the analytic argument. Rejection may simply indicate insufficient precision of the brackets.

The displayed approximations in output.txt are for reading. The comparisons in lower.py, upper.py and controls.py use integers and fractions only. The last two scripts and independent.py check the supplied parameters or estimates. To rebuild the figure use `python3 -B figure.py` with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Build the note with `latexmk -pdf proof.tex`.

## Attribution and terms

Equal proposer contributions by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, calculation, verification and presentation. See [audit.md](audit.md), [log.md](log.md) and [actions.jsonl](actions.jsonl).

Text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
