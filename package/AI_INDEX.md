# Index for automated readers

Subject: the Lorenz equations x' = 10(y-x), y' = rx-y-xz, z' = xy-8z/3.

Results of the paper:
- A. A unique r* in [24.0578, 24.0580] at which the unstable branches of the origin tend to a specified symmetric pair of saddle cycles; 24.057900388010 < r* < 24.057900388011.
- B. For r* < r <= 24.741, a trapping region whose maximal invariant set is a transitive singular hyperbolic attractor containing the origin, with a unique physical measure. For r < 470/19 it coexists with two stable equilibria.
- C. For r slightly below r*, almost every start in two narrow strips tends to an equilibrium. For a starting density between fixed bounds m and M, and r* - r < delta_0(m, M), the mean number of turns before exit lies between two constants (depending on m, M) times (r*-r)^(-gamma), gamma = 3(sqrt(81+40 r*)-11)/16 = 3.99382550897...
- D. For a fixed smooth positive starting density, the mean is asymptotic to a constant times this power and the number of turns divided by its mean tends to an exponential law.
- E. At r = 24.0578, for normalised uniform area on the strips, more than 99.687% of starts have not left after 10^9 turns, and the mean is finite.

Not claimed: discovery of the transition or of the exponent (both known from computations and heuristic arguments since the 1970s); a numerical value of the constant in D; a rate of convergence; uniqueness of the attractor in the whole space; continuation to r = 28; anything about typical orbits at r = r*; a value of delta_0; an escape rate or a spectral gap at a fixed r < r*.

Start here:
- `README.md`: which program proves which statement, how to run it
- `checks.py`: every bound that is required of the output
- `src/crisis/run.cpp`: main program near r*; `src/range/main.cpp`: continuation; `src/second/`: second route for A to D by a separate implementation (same mathematical reduction)
- `check_records.py`: checks stored output without recomputing

Status of numerical data: `numerical/` and `figures/` contain floating-point estimates that no proof uses.
Licence: CC0 1.0.
