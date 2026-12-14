## RSiena 1.7.0: faster simulation, threads with `nbrNodes`, multi_siena in RSiena, new effects and bug fixes

This pull request brings the branch `robert` (RWKrause/rsiena) into
`develop`. It contains the released RSiena 1.6.15 (tag `v1.6.15`, which is
`develop` and `main`), so it merges without conflicts. It also contains the
branch `lessLocal-pr` (new effects).

Version: 1.7.0. This replaces the earlier pull request for 1.7, which was
not accepted. 1.7.0 is that version plus the work that was meant for 1.7.1
(marked **[1.7.1]** below).

Three documents in `dev/` describe every change:

- `dev/STATE_robert.md`: overview of what is different from 1.6.14, the
  benchmarks, the bugs fixed and the bugs found but not fixed.
- `dev/CHANGES_robert.md`: every change with file, function and line, the
  reason, the effect on results and how it was checked. Sections 1 to 13
  are the earlier 1.7, sections 14 to 25 the 1.7.1 work, and section 13.1a
  is the merge of 1.6.15.
- `dev/MAINTAINERS_robert.md`: questions for the maintainers about effect
  definitions, TODO notes in the code and other points that need a decision.

`dev/` is excluded from the package build (`.Rbuildignore`).

### Effect on results

- **Default calls (no `nbrNodes`):** the same as 1.6.14: same random
  numbers, same theta, standard errors and `sf`. There is one exception: the
  faster exponential (`fastExp`) can differ in the last bit. The continuous
  behaviour model then differs in the last bits (at most 7e-12). A model
  that converges loosely can take another path in phase 2. One `avExposure`
  model did, and the estimates for seeds 1 to 5 overlap with those of 1.6.14
  (CHANGES 24).
- **Changed on purpose (bug fixes):** `avDeg`; `sameXTransTrip`,
  `diffXTransTrip`, `sameXTransRecTrip`, `diffXTransRecTrip` with
  non-integer covariates; and the group-level effects corrected in
  `lessLocal-pr` (`indegAvGroup`, `indegTotGroup` and others). Models
  without these effects are not affected.
- **[1.7.1]** `gwesp` and the `gwdsp` effects for two-mode networks read
  one place past the end of their table of weights. Results could change
  only where they depended on the memory after the table.
- **`nbrNodes >= 2`:** one random-number stream per simulated period, so
  results agree with serial runs within Monte Carlo error. They are
  reproducible for a given seed and `nbrNodes`.
- **`multi_siena`:** results agree with multiSiena 1.2.40 within MCMC error.
- The other corrections of effects that change results are **not** in this
  pull request: see "Branch 1.7.2" below.

### What is new

**Speed (C++ simulation core).** Tie-flip contributions are computed in
batches, effect by effect. There are also faster tie-flip probabilities,
network caches, covariate caches, behaviour effects, scores and
derivatives, and incremental ML chain states. **[1.7.1]** Ties are stored
in sorted vectors instead of `std::map`. Contributions are stored per
effect. Inner loops are faster after
profiling, with AVX2 paths where the processor has them. ML skips the chain
probabilities in steps without scores.

| Model (seconds) | 1.6.14 | 1.7.0 | 1.7.0 `install_lto()` |
|---|---|---|---|
| method of moments, s50 (transTrip, cycle3, inPop) | 6.55 | 1.94 (3.4x) | 1.69 (3.9x) |
| network and behaviour | 14.88 | 5.13 (2.9x) | 4.05 (3.7x) |
| two networks | 36.92 | 14.72 (2.5x) | 11.74 (3.1x) |
| ML (nsub 2, n3 200) | 138.5 | 36.5 (3.8x) | 29.9 (4.6x) |
| method of moments, 4 processes (1.6.14: PSOCK cluster) | 2.49 | 0.91 (2.8x) | 0.87 (2.9x) |
| `multi_siena`, 6 groups of 25, nmain 100 | 207.7 | 53.5 (3.9x) | 45.8 (4.5x) |
| method of moments, n = 300, base effects | 48.6 | 7.31 (6.6x) | 7.00 (6.9x) |
| method of moments, n = 300, triadic effects | 136.0 | 12.35 (11.0x) | 11.92 (11.4x) |

The estimates agree with 1.6.14 to the printed digits. Machine, settings
and the scripts used are in `dev/CHANGES_robert.md`, sections 22 and 25
(`dev/verify/compare_1614.R`).

**`nbrNodes` runs threads** inside the R process instead of a PSOCK
cluster. This applies to the method of moments, ML and `multi_siena`.
There are no new arguments: threads are used only when `nbrNodes >= 2`.
Phase 2 scales the gain and subphase lengths with `nbrNodes`. ML with more
nodes than periods runs extra chains per period. When a PSOCK cluster is
given in `cl`, phase 3 runs in chunks.

**`multi_siena` (multiSiena 1.2.40) is part of RSiena.** It is faster and
can use `nbrNodes`. Adaptive direction sampling is optional
(`set_algorithm_mcmc(adsChains = K)`). The sampler is revised, and groups
may have different numbers of periods. On the test model, the minimum
effective sample size per minute rose from 1.2 (original) to 6.1 (serial),
21.6 (4 threads) and 31.6 (4 threads with adaptive direction sampling).
**[1.7.1]** `multi_siena` also estimates a single group (a siena data
object as `data`).

**New functions and arguments:**
- `get_priors(effects)` returns the prior arguments of `multi_siena` with
  the right dimensions, named after the effects and filled with default
  values.
- `returnDeps = k` keeps the simulated dependent variables of only k
  phase 3 iterations, for `sienaGOF` with less memory.
- **[1.7.1]** `install_lto()` reinstalls the loaded RSiena from source with
  link-time and profile-guided optimization: about 15 to 20% faster for 50
  actors and 5% for 300 actors, with the same results.
- **[1.7.1]** `set_algorithm_saom(localML = TRUE)` now works (the argument
  was not passed on). It also accepts alter-local effects for a directed
  network. Only the logits of the two actors of the toggled tie are
  updated, which gives the same results.
- **[1.7.1]** `siena()` and `siena07()` return the seed in `ans$seed`, also
  when it was drawn, so that a run can be repeated.
- **[1.7.1]** The siena07 window (`batch = FALSE`) shows the effect names
  and all parameters, with one scrollbar.
- **[1.7.1]** `set_algorithm_saom(n1 = )` sets the length of phase 1
  (default unchanged: 7 + 3p). A longer phase 1 gives a more precise
  derivative matrix. Before, this needed a run with `nsub = 0` and a large
  `n3`, followed by `prevAns`.
- **[1.7.1]** The manual (sections 7.3.3, 7.4 and 7.13) and the help pages
  of `siena()` and `set_algorithm_saom()` describe the phase 2 rule for
  `nbrNodes` and the threads.

**New effects:**
- From `lessLocal-pr`: `actAlt`; non-centred `_nc` variants;
  geometrically weighted distance-2 and GWDSP covariate effects; GW exposure
  rate effects; and corrected group-level effects (see `NEWS.md`). The
  build now reads `src/sources.list`.
- **[1.7.1]** Diversity of a covariate among the alters: `egoDivX`,
  `egoVarX`, `altDivX`, `altVarX`, `sameXVar`, `varXDiff`, `varXAbsDiff`
  (network) and `divXAlt`, `varXAlt` (behaviour).
- **[1.7.1]** Burt's constraint as network effects (`constraint`,
  `constraint_alter`, `constraint_alter0`, `constraintDens`,
  `constraintHier`) and as a behaviour effect (`constraint`). They are
  checked against Everett and Borgatti (2020).
- **[1.7.1]** `transMedTripX` (transitive mediated triplets weighted by the
  covariate of the mediator); `WXX` for two-mode networks with a changing
  dyadic covariate.

### Bugs fixed

- `avDeg`, and the `sameX`/`diffX` transitive triplet effects with
  non-integer covariates: the simulation used a contribution that is not
  the change of the effect's statistic.
- ML with `lrt = TRUE` stopped at the end of phase 3 (also in 1.6.14):
  `.Call("clearStoredChains")` was called by a string, which
  `R_forceSymbols` does not allow.
- `totDist2_nc` (from `lessLocal-pr`) crashed R as soon as the effect was
  included.
- The `thetaBound` table marked only large positive parameters
  (`abs(z$theta > z$thetaBound)`).
- Several errors in `multi_siena` (CHANGES 7.6).
- Memory and iterator errors, and `Rf_error` called inside the simulation
  (CHANGES 2). These changes don't affect results.
- **[1.7.1]** About 75 more, listed in `NEWS.md` under "Bug corrections".
  Most of them made functions stop or crash, so they don't change results
  where the code worked. Examples:
  - ML with `prML = 2` and a behaviour variable crashed R.
  - Categorical covariate effects stopped for negative values.
  - `getEffects()` stopped for every data set with settings (since
    1.3.12).
  - `sienaDataCreate()` stopped for networks given as lists of sparse
    matrices (also in 1.6.14).
  - A cluster given by the user in `cl` was stopped at the end, so that it
    could not be used again.
  - `n3 = 1` stopped.
  - `sienaGOF()` stopped for a single period other than the first.
  - `test_parameter()` for `multi_siena` results stopped when `ndigits`
    was given.
  - `multi_siena()` failed with several settings (`initgainGlobal = 0`,
    small `nwarm`/`nmain`, `priorRatesFromData = 0`).
  - There was a memory leak in ML, and several C++ reads went past the end
    of an array.
- **[1.7.1]** Messages: errors and progress output that were written with
  `cat()` or `print()` are now messages, so they can be suppressed. The
  error "total probability non-positive" is replaced by a message that names
  the network, actor, period and the effect responsible.

### Found but not changed

`dev/MAINTAINERS_robert.md` lists the points that need a decision of the
maintainers. Among them are effect definitions in which the manual, the
effect name and the C++ code differ (`cycle4`, `outAct.c` endowment,
`degAbsDiffX` endowment), TODO notes in the code, and questions about the
new effects. Section 14.8 reports a brute-force check of the change
statistics of all 275 one-mode network evaluation effects
(`dev/check_change_statistics.R`) and lists those whose contribution is
not the change of the documented statistic.

`dev/CHANGES_robert.md` section 12 lists potential bugs in the original
code, with suggested fixes. `dev/verify/bugs_repro.R` reproduces them.

### Branch 1.7.2 (separate pull request)

The corrections of effects that **change results** are kept out of 1.7.0,
so that they can be checked separately. Branch `1.7.2` is 1.7.0 plus these
corrections, their tests and their NEWS entries. It covers about 30
effects, among them `sameXInPop` and related effects, `simXTransTrip`, the
`TransRecTrip` covariate effects, `reciPop`, `quad_cc`, `totSim`, the
endowment statistics of `threshold`, `varAlt`, `maxAlt`, `minAlt`,
`avDeg` and `outAct.c`, `avAltPop`, the distance-2 covariate effects, and
ML with missing behaviour values. See `NEWS.md` (1.7.2) and
`dev/MAINTAINERS_robert.md`, section 15. It will be submitted after this
pull request.

### How it was checked

Scripts are in `dev/verify`. The results of this branch were compared with
1.6.14 on:
- the example runs;
- the identity of all effects;
- covariate, missing-data and ML models;
- rate effects (`tests/rate_effects.R`, against stored 1.6.14 values);
- `tests/newparallel.R` and `tests/multiSiena.R`.

An effect checker (`checkEffectContributions`) verifies, for all 1433
evaluation effects of a test data set, that each simulation contribution
equals the change of the effect's statistic, and that the batched and
single contributions agree. **[1.7.1]** Every speed change was checked
for identical results with `dev/verify/run_examples.R` and `compare.R`.
Since 1.6.14, 44 test files were added to `tests/` (see `NEWS.md`,
"Tests").

After the merge of 1.6.15, the package was reinstalled from scratch and all
files in `tests/` were run. `tests/newparallel.R` gives the same estimates
as before the merge. Its `.Rout.save` was regenerated, because the test of
1.6.15 now writes a table to the console with `write_result(fileName = "")`.

### Not included

- `sienaMargins`: left for Christian and Daniel to finish. CHANGES section
  13.3 lists the points found in a trial merge. The main one is that the
  1.6.15 `interpret_size` (class `siena_sizes`) and the `relativeImportance`
  rewrite on that branch have to be reconciled.

### To do after merging

- Rebuild `docs/manual/RSiena_Manual.pdf` from the merged `.tex`, which now
  includes the new effects.
- Version: `DESCRIPTION` says 1.7.0 (2026-12-13). Change it if you prefer
  another number.
