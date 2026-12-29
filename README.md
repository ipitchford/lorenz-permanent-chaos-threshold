# Where chaos becomes permanent in the Lorenz equations

Release name: `lorenz-permanent-chaos-threshold` · version 0.1.1-candidate · author: Anonymous (Evidence Press) ·
doi:[10.5281/zenodo.25757092](https://doi.org/10.5281/zenodo.25757092) (all versions: doi:[10.5281/zenodo.25737944](https://doi.org/10.5281/zenodo.25737944)) · unrefereed: **not peer reviewed**.

A motion can look chaotic for longer than anyone could watch and still settle down in the end. In the Lorenz equations

    x' = 10 (y - x),   y' = r x - y - x z,   z' = x y - (8/3) z

this happens for some values of the parameter r, and for slightly larger values there is chaos that never ends. Where is the border, what lies just above it,
and how long does the chaos last just below it? The transition has been known from computations since the 1970s. This paper proves that it takes place.

## What this release proves

All statements are for σ = 10 and b = 8/3. A *turn* is the piece of an orbit between two consecutive downward crossings of the plane z = r − 1.

- **Theorem A (the threshold).** For 24.0578 ≤ r ≤ 24.0580 the equations have a specified symmetric pair of unstable periodic orbits (saddle cycles). In this interval there is exactly one
  value r* at which a branch of the unstable manifold of the origin tends to one of the two cycles; there one branch tends to each. Moreover 24.057900388010 < r* < 24.057900388011.
- **Theorem B (permanent chaos).** For every r with r* < r ≤ 24.741 there is a trapping region whose maximal invariant set is a transitive singular hyperbolic attractor containing the origin. It has a unique
  physical measure, which describes the time averages of almost every orbit that starts in the region. For r < 470/19 = 24.7368… two stable equilibria exist as well, outside the region.
- **Theorem C (temporary chaos).** For r slightly below r*, almost every orbit that starts in two explicit narrow strips ends at one of the two equilibria. For a starting density between fixed positive bounds the
  mean number of turns before the orbit leaves lies between two constants times (r* − r)^(−γ), with γ = 3(√(81 + 40 r*) − 11)/16 = 3.99382550897…. The constants, and how close r must be to r*, depend on the bounds.
- **Theorem D (the limit law).** For a fixed smooth positive starting density the mean is asymptotic to a constant times this power, and the number of turns divided by its mean has an exponential law in the limit.
- **Theorem E (an explicit case).** At r = 24.0578, for starting points distributed uniformly over the strips, more than 99.687% of the orbits have not left after 10⁹ turns. The mean number of turns is above
  3.19·10¹¹ and finite. (A numerical estimate, not a proof, puts it near 10¹⁸.)

The proofs combine written analysis with interval arithmetic.

## What it does not claim

- Discovery of the transition or of the exponent. The mechanism was described by Afraimovich, Bykov and Shil'nikov (1977), Kaplan and Yorke described the temporary chaos (1979), and
  Yorke and Yorke derived the exponent in 1979 under an assumption on the density of surviving orbits. Section 1.3 of the paper gives the full account.
- That the attractor is the only one, that it continues to the classical value r = 28, or anything for r above 24.741.
- Anything about the behaviour of typical orbits exactly at r*, or of orbits that start far from the strips.
- A rate of convergence or a proved value of the constant in Theorem D, or a value for how close to r* Theorems C and D begin to hold.
- Anything about the weather or a real fluid, or about other values of σ and b.

## Assurance

The work is AI-assisted: the proof, the paper and the programs were developed with AI systems. It was checked by AI-assisted adversarial review. No
human specialist has checked it. **Not peer reviewed; not formally verified.** Details: [ASSURANCE.md](ASSURANCE.md).

## Change since version 0.1.0-candidate

Version 0.1.0-candidate (doi:10.5281/zenodo.25737945) contains an incorrect search record. Its file RESEARCH_GATES.json lists eleven different phrases as search queries, dates them 29 December 2026 and names every service against each of them. Ten of the eleven were not sent to any service. The eleventh, the single word "preturbulence", was sent to GitHub only. The phrases describe topics and were written when the file was compiled. The comparison with earlier work rested on other searches made on the same day.

In this version the file lists as queries only strings that were matched with a logged call that sent them, each with its time, the one service that received it and what the search returned. The other statements about searches, reading and review were compared with the logs and the review reports. These were changed. The pages of Kaplan and Yorke (1979) that were read are stated more narrowly, and it is said more exactly which passages of Tucker (2002) were read. The review record stands as it was. The notes on limitations no longer refer to the list of searches.

The theorems, the proofs and the programs are unchanged. Every file in package/ is identical to version 0.1.0-candidate, and the text of the paper differs only in the version and the DOI.

## Checking the computation

The programs need a C++17 compiler, Python 3.9 or later, and python-flint.

```
cd package
python3 -m venv ../env
../env/bin/pip install python-flint==0.9.0
../env/bin/python check_records.py
../env/bin/python run_all.py --threads 2
```

`check_records.py` checks the stored output in a few seconds and recomputes nothing. `run_all.py` compiles and runs everything, about 40 minutes of processor time, and must end with
`ALL COMPUTATIONS AND CHECKS SUCCEEDED` and exit status 0. With `--quick` it makes a selection that takes a few minutes and does not prove the theorems. The [README of the package](package/README.md) says which
program proves which statement.

To check the files, run `shasum -a 256 -c SHA256SUMS` in the top folder.

## Contents

| Path | What it is |
|---|---|
| `paper/paper.pdf` | The paper (51 pages) |
| `paper/paper.tex`, `paper/refs.bib`, `paper/paper.bbl`, `paper/figures/` | LaTeX source, bibliography and figures |
| `package/` | The programs, their complete output, the checker, and the data of the figures |
| `ASSURANCE.md` | What rests on what, the review record, and what is not checked |
| `CLAIMS.json` | The claims, their scope and what is not claimed, in machine-readable form |
| `PROVENANCE.md` | How the files were made, and the changes at publication |
| `RESEARCH_GATES.json` | Comparison with earlier work, sources read, and limitations (machine-readable) |
| `ENVIRONMENT.md`, `REPLAY_RECEIPT.md` | Environment, and runs before release |
| `AI_INDEX.md` | Guide for machine readers |
| `LICENSE`, `licences/FONTS.txt` | Licences |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |
| `.github/workflows/verify.yml` | Research CI: checksums, stored records and the quick selection on Linux (the full run on request) |
| `SHA256SUMS`, `package/SHA256SUMS` | SHA-256 checksums of every other file; the list that the programs check |

## Licence

Everything here, the programs included, is dedicated to the public domain under CC0-1.0 (`LICENSE`). The fonts embedded in the PDF files keep their own
licences (`licences/FONTS.txt`). Cited works keep their own rights.

## Citation

Anonymous (2026). *Where chaos becomes permanent in the Lorenz equations.* Evidence Press, version
0.1.1-candidate (unrefereed). Zenodo. doi:[10.5281/zenodo.25757092](https://doi.org/10.5281/zenodo.25757092).
Repository: https://github.com/ipitchford/lorenz-permanent-chaos-threshold. Page: https://evidencepress.org/releases/lorenz-permanent-chaos-threshold/.
