# Guide to the package

This package contains the paper *Where chaos becomes permanent in the Lorenz equations* ([`paper/paper.pdf`](paper/paper.pdf), 51 pages; source [`paper/paper.tex`](paper/paper.tex))
and the programs of its computer-assisted steps with their complete output ([`package/`](package/README.md)).

Subject: `x' = 10(y-x)`, `y' = rx-y-xz`, `z' = xy-8z/3`. A turn is the piece of an orbit between consecutive downward crossings of `z = r-1`. The strips are two explicit narrow strips in that plane, of width 0.003 and length about 10.8 in `y`.

- Theorem A: for `24.0578 <= r <= 24.0580` there is a specified symmetric pair of saddle cycles, and exactly one `r*` at which a branch of the unstable manifold of the origin tends to one of them; `24.057900388010 < r* < 24.057900388011`.
- Theorem B: for `r* < r <= 24.741`, a trapping region whose maximal invariant set is a transitive singular hyperbolic attractor containing the origin, with a unique physical measure that describes almost every orbit starting in the region. For `r < 470/19` two stable equilibria exist outside it.
- Theorem C: for `r < r*` close to `r*`, almost every start in the strips tends to an equilibrium. For densities between `m` and `M` and `r*-r < delta_0(m,M)`, the mean number of turns lies between two constants, depending on `m` and `M`, times `(r*-r)^(-gamma)`, `gamma = 3(sqrt(81+40 r*)-11)/16 = 3.99382550897...`.
- Theorem D: for a fixed smooth positive density the mean is asymptotic to a constant times this power, and the number of turns divided by its mean tends to an exponential law.
- Theorem E: at `r = 24.0578`, uniform starts in the strips: `Pr(N > 10^9) > 0.99687`, mean above `3.19e11` and finite. A mean near `10^18` is a numerical estimate only.

Not claimed: discovery of the transition or of the exponent; uniqueness of the attractor in the whole space; continuation to `r = 28`; typical orbits at `r = r*`; a rate of convergence, a proved value of the constant, or a value of `delta_0`; bounds uniform over all
densities; other values of the parameters 10 and 8/3; any statement about weather or real fluids.

Assurance: AI-assisted; computer-assisted proof; AI-assisted adversarial review; no human specialist. Not peer reviewed; not formally verified. Details:
[ASSURANCE.md](ASSURANCE.md).

Version 0.1.1-candidate (corrects the search record of 0.1.0-candidate; theorems, proofs and programs unchanged), doi:[10.5281/zenodo.25757092](https://doi.org/10.5281/zenodo.25757092) (all versions: doi:[10.5281/zenodo.25737944](https://doi.org/10.5281/zenodo.25737944)); repository
https://github.com/ipitchford/lorenz-permanent-chaos-threshold; author: Anonymous (Evidence Press).

Start with [README.md](README.md), then [ASSURANCE.md](ASSURANCE.md) and [CLAIMS.json](CLAIMS.json). Appendix A of the paper maps every computed inequality to a file and a function.

## Where each step is checked

| Paper | Content | Programs |
|---|---|---|
| Sections 2, 3, 5 | cycle, gap, strips, capture near `r*` | [`crisis/run.cpp`](package/src/crisis/run.cpp); again in [`second/`](package/src/second/cycle.cpp) |
| Equation (1.5) | interval of width `1e-12` for `r*` | [`second/tight.py`](package/src/second/tight.py) |
| Section 9 | continuation to `r = 24.741` | [`range/main.cpp`](package/src/range/main.cpp), [`range/ends.cpp`](package/src/range/ends.cpp); again in [`second/range/`](package/src/second/range/sweep.cpp) |
| Section 11 | the case `r = 24.0578` | [`finite/sharp.cpp`](package/src/finite/sharp.cpp), [`finite/tight.cpp`](package/src/finite/tight.cpp) |
| Table 1 and other numbers | inequalities between numbers | [`scalars.py`](package/src/scalars.py), [`second/inequalities.py`](package/src/second/inequalities.py) |
| Sections 4, 6, 7, 8, 10 | passage at the origin, attractor, lifetimes, limit law | written proofs; no program checks them |
| Figures 1 and 2, Section 12.4 | floating-point pictures and estimates, not part of any proof | [`figures/`](package/figures), [`numerical/`](package/numerical) |

## Files

| File | Role |
|---|---|
| [`package/run_all.py`](package/run_all.py), [`package/check_records.py`](package/check_records.py) | compile, run and check everything; check the stored output only |
| [`package/checks.py`](package/checks.py), [`package/controls.py`](package/controls.py) | every bound required of the output; 116 damaged records |
| [`package/AI_INDEX.md`](package/AI_INDEX.md) | index of the programs |
| [`paper/refs.bib`](paper/refs.bib) | bibliography |
| [`PROVENANCE.md`](PROVENANCE.md), [`RESEARCH_GATES.json`](RESEARCH_GATES.json) | provenance; comparison with earlier work |
| [`ENVIRONMENT.md`](ENVIRONMENT.md), [`REPLAY_RECEIPT.md`](REPLAY_RECEIPT.md) | environment and runs |
| [`LICENSE`](LICENSE), [`licences/FONTS.txt`](licences/FONTS.txt) | CC0-1.0 for everything; font licences |
| [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) | citation and archive metadata |
| [`.github/workflows/verify.yml`](.github/workflows/verify.yml) | research CI on Linux |
| [`SHA256SUMS`](SHA256SUMS) | checksums |

## Run

In `package/`: `python3 check_records.py` ends with `ALL 48 STORED RECORDS ACCEPTED. Nothing was recomputed.` `python3 run_all.py --threads 2` ends with `ALL COMPUTATIONS AND CHECKS SUCCEEDED`
(about 40 minutes of processor time). `python3 run_all.py --quick` ends with `QUICK SELECTION SUCCEEDED. This selection does not prove the theorems.`
