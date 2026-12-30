# To-do list (branch `robert`)

Claude shows this list after finishing each RSiena task. Edit it freely:
reorder, strike out, or answer the questions marked **Q:** under a task;
the answers decide what is built. The order is the order of work unless
you change it. Each task ends with what "done" means.

Rules for every task (from `.github/CONTRIBUTING.md`): a test in `tests/`
that fails on the old code, NEWS under the right heading, hand-written Rd,
tidyverse style for R, Google style for C++, results of existing models
equal to 2 decimals, nothing committed unless asked.

---

## 0. `sienaGOF()` for `multi_siena` results: done 2026-12-17 (uncommitted, on 1.7.2)

`nsim = c(1000, 1)` and `data` arguments; random posterior draws, same draws
for all groups; `tests/gof_multi_siena.R`. Does not change existing results,
so it goes on both branches: committed on `1.7.2` (abc22e0) and `robert`
(0614433; NEWS there under 1.7.0 Functionality), tests pass.

## 0b. Rate effects for ML and `multi_siena`: done 2026-12-17 (uncommitted, on 1.7.2)

Complete-data scores and full rate Hessian for non-basic rate effects
(eq. 21 of Snijders et al. 2010) in `MLSimulation::updateProbabilities`;
`computeMLScores` gives per rate effect its row over all rate effects;
`reformatDerivs` uses it. `tests/ml_rate_effects.R` checks scores and Hessian
against numerical derivatives of the chain likelihood. Models without rate
effects give bit-identical ML results. New functionality, not an effect fix:
could also go to `robert`. Open: `move()` MH step still off for non-simple
rates (mixing only); constant covariate rate effects could use the exact
Poisson likelihood instead of the normal approximation.

## 0c. Squared centered degree effects: done 2026-12-17 (uncommitted, on 1.7.2)

Network `outAct2`, `inAct2`, `inPop2`, `outPop2`, `reciAct2`, `reciPop2`
(tie statistic (degree - average)^2, `SquaredDegreeEffect`) and behavior
`outdeg2`, `indeg2`, `recipDeg2` (`SquaredDegreeBehaviorEffect`); eval,
endowment, creation; manual and NEWS updated; `tests/squared_degree_effects.R`
checks targets and change contributions against R. New effects, no change of
existing results: could also go to `robert`.

## 0d. Zero-degree rate effects: done 2026-12-29 (uncommitted, on 1.7.2)

`outIsoRate`, `inIsoRate`, `isoRate` for network and behavior rates; manual,
NEWS, `tests/isolate_rate_effects.R`. No change of existing results.
Open: `EpochSimulation::runStep` updates the rate scores after the ministep,
so the method of moments scores of `outRate`, `outRateInv`, `outRateLog`,
`recipRate` etc. use the degree after the change; their mean is not 0 (s50,
2000 simulations: 0.2 SD for the outdegree effects, -1.9 SD for `recipRate`).
The new effects use the degrees before the change. See MAINTAINERS, section 18.

## 0e. `updateTheta()` and interactions: done 2026-12-30 (on 1.7.2 and `robert`)

Interactions are matched by the effects that interact, not by effect numbers
(`interactionComponents()` in `R/initializeFRAN.r`); `tests/update_theta.R`.
A note lists the included effects that were not estimated in `prevAns`.

## 1. Bayesian estimation for a single group

Now `multi_siena()` stops with "needs data for two or more groups" when the
data is one `siena` object (`R/multi_siena.r` line ~1615).

Goal: `multi_siena(data = <one siena object>, ...)` gives a Bayesian
posterior for one data set. With one group there is no between-group
variation: no random effects, no `Sigma`, no `eta` hyperparameters; the
posterior is for the parameters themselves, with their prior
`N(priorMu, priorSigma)`. Internally: wrap the data as a group of one, and
switch off every step that updates the group-level mean and covariance
(the `z$nGroup + 1` and `z$nGroup + 2` chains of the MH tuning, the Gibbs
steps for `mu` and `Sigma`, `incidentalBasicRates`).

**Q:** The prior for one group: use `priorMu`/`priorSigma` as the prior of
the parameters themselves (my proposal), or keep the hierarchical form with
a fixed `Sigma`?
A: My proposal: use `priorMu`/`priorSigma` as the prior of the parameters
**Q:** Output: `print`, `summary`, `shortBayesResults()`, `plotPostMeansMDS()`
and `extract.posteriorMeans()` assume several groups. Adapt all of them, or
only `print`/`summary` for now?
A: Adapt all of them.
**Q (new):** `plotPostMeansMDS()` places the groups by their posterior
means; with one group there is a single point, so nothing to scale.
Proposal: stop with a clear message ("needs two or more groups"), and adapt
the other four for real. Agree?
A: yes

**Decided (2026-12-10):** all estimated parameters get the prior
N(`priorMu`, `priorSigma`) (`random` is ignored, no `eta`); the basic rates
get a data-based prior: centered at the initial method-of-moments estimate,
variance = 4 x its squared standard error from that initial run.

Done: one-group run on `s50` (network + behavior) converges; posterior means
agree with `siena()` estimates within their standard errors; test and Rd.

**Done (2026-12-10).** `multi_siena(data = <make_data_rsiena object>)`.
Validation on s50 (network + behavior, 11 parameters, nmain = 400): all
posterior means within 1.03 SE of the `siena()` estimates; acceptance 0.28.
Output functions adapted, `get_priors()` too; `plotPostMeansMDS()` stops.
Test `tests/multi_siena_one.R`.

---

## 2. New effects

For each effect: entry in `data/allEffects.csv`, C++ class (registered in
`EffectFactory.cpp`), change statistic checked against the difference of
the statistic computed from scratch, target equal to a direct count in R,
entry in the manual's effects list, test. If an effect should not be added,
I say so before building it.

### 2a. `transMedTripX`: transitive mediated triplets weighted by the covariate of the mediator

**Done (2026-12-10)**, test `tests/trans_med_trip_x.R`, manual, NEWS.

Existing `transMedTrip` (directed networks): for the tie i -> j, the number
of actors h with h -> i and h -> j (h "nominates both"). New statistic
s_i = sum_{j,h} x_ij x_hi x_hj v_h, with v_h the centered covariate of h: a
positive parameter means that i and j are more likely to be tied when the
actor who nominates both has a high value of V. Change statistic for
i -> j: sum_h x_hi x_hj v_h. Analogue of `transTripX` ("trans. triplets
intermed."), which weights the closing actor of i -> h -> j.

Types: directed one-mode networks, covariate or behavior V (eval, endow,
creation like `transTripX`).
**Q:** Also for non-directed networks (there h -> i and h -> j are the same as
i - h - j, i.e. `transTripX` already covers it)? My proposal: directed only.
A: Directed only.

### 2b. Ego's constraint as a behavior effect

**Done (2026-12-10)**: short name `constraint` (behavior), parameter 1/2/3,
cbar from the observed networks; test `tests/constraint_behavior.R`
(version 1 also checked against `igraph::constraint()`).
**Q (new, pinned):** short name `constraint` for both the behavior and
the network effect (like `outdeg`), OK?
**Q (new, pinned):** version 1 symmetrizes as max(x_ij, x_ji) (a contact
is a tie in either direction). igraph and networkx instead use
a_ij + a_ji, so a reciprocated tie weighs twice as much as a one-way
tie. Keep max (my choice: binary contacts, as Burt for binary data), or
switch to the igraph/networkx weighting, or add it as version 4?
A (2026-12-10): `constraint` for both, yes. Keep max: a contact counts
once.

Burt's constraint of actor i:
c_i = sum_{j != i} (p_ij + sum_{q != i,j} p_iq p_qj)^2,
p_ij = proportion of i's ties that go to j. Behavior effect
s_i = z_i * (c_i - mean constraint), like the effect of indegree on behavior:
do actors with a more constrained position have higher values of Z?
`parameter` chooses the version:

- `parameter = 1`: Burt's form, all ties symmetrized (x_ij or x_ji), both
  ego-alter and alter-alter.
- `parameter = 2`: ego's ties symmetrized, alter-alter ties directed
  (p_qj from q's out-ties only).

**Q:** Should ego's own ties be out-ties only in one version (that is, a
version 3 "fully directed")?
A: 3 versions - first all ties symmetrized, 2 ego's ties directed and alters symmetrized, 3 fully directed.
Noted: version 2 is now "ego's ties directed (out-ties), alter-alter
symmetrized"; my earlier version 2 (the reverse) is dropped. "Directed" for
ego means p_ij from i's out-ties only, and in version 3 also p_qj from q's
out-ties only.
**Q:** Actors without ties: constraint is undefined (0/0). Proposal: 0, with
centering on the mean over actors with ties.
A: Go with the mean for now but we should do a literature search on what is most meaningful.
**Objection (new):** for the behavior effect the mean is fine (it is a
constant from the data, and the centered value is then 0). For the network
effects (2c, 2d) a mean recomputed during the simulation would make i's
statistic depend on the ties of all other actors, and change at every step.
Proposal: there, isolates get a fixed constant, the observed mean
constraint (over actors with ties, all waves), computed once at the start
like `balmean`. **Q:** Agree? Literature search added as task 2f.
A: yes, lets do that for now

### 2c. Constraint as network effects: `constraint` and `constraint_alter`

**Done (2026-12-10)**: `constraint`, `constraint_alter`,
`constraint_alter0` (names as answered (a)), eval only (no endowment or
creation), isolates = cbar from the observed networks; test
`tests/constraint_network.R` (3 effects x 3 versions, change statistics
and targets against R). Speed on s50 (phase 3, n3 = 200): 0.14 s without,
0.83 s `constraint`, 2.18 s `constraint_alter`, 0.53 s `constraint_alter0`.
**Note (pinned):** for `constraint_alter0` the change statistic c_j^(-ij)
is not exactly the difference of its statistic, because the tie i -> j
can also change the constraint of i's other alters (through i's degree).
So, like a covariate, it defines the choice probabilities directly; MoM
(statistics) and ML (change statistics) then use slightly different
versions of the effect. `constraint_alter` has no such problem. Keep
`constraint_alter0` with this documented, or drop it?
A: keep, documented; question added to `dev/MAINTAINERS_robert.md` §14.1.

- `constraint` (ego): s_i = c_i (with the `parameter` versions of 2b). A
  negative parameter means that actors change ties to lower their
  constraint (seek structural holes). Change statistic for i -> j is the
  constraint after the toggle minus before; this needs i's ties and the
  ties among i's alters, O(degree^2) per alter, so it is slower than most
  effects.
- `constraint_alter`: s_i = sum_j x_ij c_j: more or less constrained actors
  are more popular. Note: a tie i -> j also changes c_j (in the symmetrized
  form) and the constraint of i's other alters; the change statistic must
  include those changes, as `inPop` includes the +1 of the alter's
  indegree. **Q:** Or use the constraint of the alter on the network
  without the tie i -> j (simpler, as for covariates)? Proposal: include it,
  so that the statistic is a true function of the network.
  A: do both with parameter, one for including i-j and one for excluding i-j.
  **Objection (new):** an effect has one `parameter`, and it already
  chooses the version 1/2/3. Two ways to have both: (a) two short names,
  `constraint_alter` (with the tie i-j) and `constraint_alter0` (without),
  `parameter` = version; or (b) one name, `parameter` = version + 10 for
  "without". Proposal: (a), clearer in `includeEffects()` and the output.
  **Q:** (a) or (b)? (Same for the alter versions of 2e.)
  A: (a)

### 2d. Everett & Borgatti (2020) decomposition of constraint

**Done (2026-12-10)**: `constraintDens`, `constraintHier` (eval, versions
1/2/3 as `constraint`, 0 for isolates). The formulas below agree with the
paper's eq. (3) (PDF received); the paper's Fig. 1 values are in
`tests/constraint_network.R`. Note: in Fig. 1 the labels of term 2 and
term 3 are interchanged between the two panels (left: 0.2 + 2/15 + 11/225
= 0.382; right: 0.2 + 0.16 + 0.04 = 0.4, the printed totals).

"Unpacking Burt's constraint measure", Social Networks 62: for binary
networks constraint splits into three terms; the first is 1/degree (already
given by degree effects). Add the second and third terms as network
effects (ego), with the same `parameter` versions as 2b/2c. Before building
I read the paper and write the exact formulas here for your check.

**Not built; paper not accessible** (ScienceDirect 403). My own algebra
for binary ties (n = number of contacts N_i, d_q = number of contacts of
q, x_qj the (version) tie of contact q to contact j):

c_i = (1/n^2) sum_{j in N_i} (1 + a_j)^2, a_j = sum_{q in N_i} x_qj / d_q

  = 1/n                                  (term 1: size)
  + (2/n^2) sum_{q in N_i} t_q / d_q     (term 2: t_q = ties of q to
                                          other contacts of i)
  + (1/n^2) sum_{j in N_i} a_j^2         (term 3: concentration of the
                                          indirect ties on few contacts)

**Q (pinned):** are these the second and third terms of Everett &
Borgatti (please check against the paper, or send me a PDF), and which
names do you want (proposal: `constraintDens`, `constraintHier`)?

### 2e. Diversity of alters' attribute values

**Done (2026-12-10)**: network `egoDivX`, `egoVarX`, `altDivX`, `altVarX`,
`sameXVar`, `varXDiff`, `varXAbsDiff`; behavior `divXAlt`, `varXAlt`;
directed and non-directed networks; test `tests/diversity_effects.R`.
Choices made (**Q, pinned**, correct me):
- alters = out-ties (all ties for non-directed networks); alters with a
  missing V are left out; the variance divides by the number of alters
  and is 0 for fewer than two alters.
- `altDivX`/`altVarX` have no "without the tie" version: in a directed
  network D_j uses j's out-ties, which the tie i -> j does not change, so
  both versions are the same. In non-directed networks the change
  statistic includes the change of D_j.
- `varXDiff`/`varXAbsDiff`: `parameter` 1 = distinct values, 2 = variance
  (default 2, as the names say "var"); `sameXVar` always distinct values.
- eval only for the network effects; the behavior effects have eval,
  endow and creation like `avXAlt`.
  A (2026-12-10) "why not add creation and endowment?": they were left
  out because these statistics are not sums over ties, so the default
  endowment statistic does not apply. **Added**: the statistic is the
  sum of the change statistics over the ties lost (network at the start
  of the period) or gained (network at the end), the convention of the
  other network effects; tested in `tests/diversity_effects.R`. The
  constraint network effects now have them too (2026-12-10, asked),
  tested in `tests/constraint_network.R`.

Names proposed (**Q:** accept or change); V is an actor covariate or
behavior:

- `divXAlt` (network, ego): number of distinct values of V among i's alters
  (for categorical V). Actors change ties to have alters with more
  different values.
- `varXAlt` (network, ego): variance of V among i's alters (for numerical V).
- `altDivX` / `altVarX` (network, alter): sum_j x_ij D_j, where D_j is the
  diversity (count or variance) of j's own alters: actors are drawn to
  alters with diverse networks.
- `sameXVar` / `simXVar`: **Q:** What should these mean? My guess: ties
  are more likely when i and j have the same (similar) diversity of their
  alters, i.e. `sameX`/`simX` applied to D_i and D_j. Please say what you
  intend.
  A: yes, your assumption is correct
  **Note (new):** `simX` divides by the observed range of V. For
  `simXVar` the diversity D changes during the simulation, so its range is
  taken from the observed data (fixed). `sameXVar` only makes sense for
  the count of distinct values (integer D), `simXVar` for both.
- `varXAlt` (behavior, like `avXAlt`, `minXAlt`, `maxXAlt`): z_i times the
  variance (or distinct count) of V among i's alters: the effect on Z of
  the diversity of the alters' V. Existing `varAlt` is the behavior
  itself times the variance of the alters' Z, not of a covariate.
  
  A: This can create an issue where simXVar but varXDiff for difference and varXAbsDiff for absolute difference
  Read as: no `simXVar`; instead `varXDiff` (D_i - D_j, no range needed)
  and `varXAbsDiff` (|D_i - D_j|); `sameXVar` stays for the count version.
  Correct me here if that is not what you meant.
  
**Q:** For the change statistics of the alter versions: same question as
for `constraint_alter`.
A: same answer, make both

**Q (new), names:** not yet answered. Also `varXAlt` is proposed twice
(network ego effect and behavior effect). Proposal to keep them apart:
network ego `egoDivX` / `egoVarX`, network alter `altDivX` / `altVarX`,
dyadic `sameXVar` / `simXVar`, behavior `divXAlt` / `varXAlt` (like
`avXAlt`). Accept or change?
A: accept

### 2f. Literature search: constraint of actors without ties

What the literature (Burt 1992, Everett & Borgatti 2020, software such as
UCINET, igraph, networkx) does with constraint for isolates and degree 0,
and what is meaningful for the SAOM; result written here before 2b-2d are
final.

**Result (2026-12-10, partial):**
- networkx `constraint()`: NaN for isolates; directed graphs use the
  predecessors and successors, with mutual weight a_uv + a_vu.
- igraph `constraint()`: "For isolated vertices, constraint is
  undefined" (help page); directed ties combined as a_ij + a_ji.
- Everett & Borgatti (2020) and UCINET: not accessible.
So no package gives isolates a value; it is left undefined. For the
SAOM a value is needed. The observed mean (implemented) makes isolates
neutral; an alternative is 1 (an actor with one contact has constraint 1,
the maximum for a single tie). **Q (pinned):** keep the mean?
A (2026-12-10): 0 for now (done for all constraint effects; the behavior
effect centers on the mean over all actors); question in
`dev/MAINTAINERS_robert.md` §14.2. The paper (p. 50) notes that 0 is
often used, and that it is misleading (an isolate is not full of
structural holes).

---

## 3. Continue the review of the R files (alphabetical)

**All R files reviewed** (2026-12-10). Last round: sienaeffects.r,
sienaGOF.r, sienaModelCreate.r, sienaprint.r, sienaRI.r,
sienaRIDynamics.r, sienatable.r, Sienatest.r, sienaTimeTest.r,
sienautils.r, simstatsc.r, terminateFRAN.r, TransformScript.R, zzz.R;
bugs with tests and NEWS entries. Full test run (43 scripts), Rdiff and
R CMD check (2 NOTEs, as before) done on 2026-12-10; to be repeated
after the C++ review (§5). §9-§12 (GMoM step size, sienaGOF gradient, dead code,
time test plot line) are left to the maintainers in
`dev/MAINTAINERS_robert.md`; not on this list.

Results change (in the cases named in NEWS) for:
`interpret_size_dynamics()` (interval means) and `test_time()` with
unconditional estimation (fixed and excluded effects).

## 4. Intermittent C++ crash simulating bipartite networks

`tests/sparse_data.R` crashes now and then (access violation 0xC0000005;
4 of 60 runs), in the `siena07()` call on the two-mode network. Found
2026-12-10 after the review; not caused by it:

- also with the C++ code of the last commit (HEAD) and current R code;
- also without the structural-value fix in `unpackBipartite()`;
- also for a dense two-mode network without structural values (30 x 12,
  3 waves, `simOnly`, `n3 = 10`; about 3 of 8 sessions of 40 runs), with
  or without `returnDeps`;
- not seen for a one-mode network (0 of 8);
- not with `gc()` after each `siena07()` call (0 of 8);
- not caught by `-D_GLIBCXX_ASSERTIONS` (no out-of-range std container
  access), and not under `gctorture()` for a 12 x 5 network.

Probably heap corruption by raw arrays in the two-mode code. Next step:
a memory checker (Dr. Memory on Windows, or ASan/valgrind on Linux) on
`dev/crash_bipartite.R`.

2026-12-10: with the finalizers `clearData`/`clearModel` made no-ops
(C++ objects never deleted) 1 of 10 sessions crashed, against 4 of 10
without; so the deletion makes it more likely but is not the only cause.
Read without finding the cause: `setupBipartiteNetwork` (copies the R
data), `Network` copy/assignment/dense matrix, the two-mode indexing in
`NetworkVariable` (permitted, probabilities, contributions with the
no-change option m), the network change listeners (only settings use
them). **Q (pinned):** neither Dr. Memory nor WSL is installed here. May I
download and install Dr. Memory (github.com/DynamoRIO/drmemory releases,
about 30 MB) to run the script under it? Otherwise this needs a Linux
machine with valgrind or ASan.

**Solved (2026-12-10), Q withdrawn: Dr. Memory is not needed.** Found
with a debug build in the scratchpad (never in the package): a global
`operator new` that puts every block at the end of a page followed by a
no-access page, and an exception handler that logs the stack. The first
run faulted in `NetworkVariable::accumulateScores`: for two-mode networks
it called `outTieExists(j)` for the no-change option `j = m()`, but the
network cache has only `m()` entries (the same on `main`). The values read
did not change the scores (the contributions of the no-change option are
0), but the read is undefined behavior. Fixed by `j < m()` at both places.
With the fix: 0 of 12 page-heap runs fault, and the normal build crashes
0 of 30 sessions (before: 4 of 10). Test `tests/bipartite_scores.R`
(40 simulations, finite and identical `sf`) fails 3 of 10 times on the
old build. Not fully explained: why a 4-byte read past the end crashed a
normal build; possibly the compiler, assuming no undefined behavior,
optimized the loop in a way that breaks for that index. Also fixed on
the way: the `Data` leak of `lsimVariableData`.

## 5. Review of the C++ files

Done: `src/*.cpp` (siena07internals, siena07models, siena07setup,
siena07utilities, init); all of `src/data`; `src/network` (Network,
OneModeNetwork, TieList, IncidentTieIterator, NetworkUtils, PrimaryLayer);
the model core (State, EpochSimulation, SdeSimulation, Model memory
handling); `NetworkCache`, the two-path and configuration tables;
`NetworkVariable` (constructor, contributions, probabilities, scores,
derivatives, `makeChange`); `ml/Chain` and the memory handling of
`ml/MLSimulation`; `StatisticCalculator` and `BehaviorVariable` (memory
handling, value range); `Cache`; pattern scans over all effects (`abs` on
doubles, integer division, arrays allocated per period without delete).

Fixed, with NEWS (tests where R can see it): null pointer and unprotected
object in `getChangeContributionsList`; `simMean`/`simMeans`; index check
in `getChainProbabilities`; initialized network arrays and the diagonal in
the density of `NetworkLongitudinalData`; leaks in `Data` and `Model`; the
cache read above; the C++ maximum of continuous variables and covariates
(`numeric_limits::min`, test `continuous_range.R`); the map insertion in
`BehaviorLongitudinalData::observedDistribution` (thread race in ML);
`settingSizeActInv` (test `setting_size_inv.R`); endless loop and wrong
index in `Chain::connect`/`createInitialStateDifferences` (not reachable
from R); null-pointer guard in `EpochSimulation`; `State` not copyable;
per-period leaks in nine effect classes.
Questions for the maintainers: `dev/MAINTAINERS_robert.md` §13.

Checks after these fixes (2026-12-10, full `--preclean` reinstall): all 46
test scripts pass (118 s); Rdiff 0 for `multiSiena`; `newparallel` differed
only in test 14 (maximum likelihood with missing ties), entirely due to
the corrected density (verified by a build with only that fix undone,
which reproduces the old output exactly), so its `Rout.save` was
replaced; R CMD check: 2 NOTEs (pandoc not installed; files left by the
tests in the check directory), as before.

After the answers of 2026-12-10 (isolates 0, `constraintDens` and
`constraintHier`, endowment and creation for the diversity effects):
full `--preclean` reinstall, all 46 test scripts pass; Rdiff 0 for
`multiSiena`, `newparallel` only effect numbers shifted by the new rows
of `allEffects.csv` (`Rout.save` updated). R CMD check: the 2 known NOTEs
(pandoc; `PartialBayesResult.RData` written by a test in the check
directory) and a third, the `print.sienaBayesFit` example at 5.1 s;
fixed by `nmain = 60` (now 3.3 s). The `PartialBayesResult.RData` NOTE
was a bug: `multi_siena()` saved after phase 2 even with `saveFreq = 0`;
fixed, test in `tests/multi_siena_one.R`. After both fixes (full
`--preclean` reinstall): all 46 test scripts pass; R CMD check 1 NOTE
(pandoc not installed).

Endowment and creation for the constraint network effects (all five
kinds, test in `tests/constraint_network.R`).

Logic review, second round (2026-12-10): `StatisticCalculator`,
`DependentVariable` (rates, scores, sum terms), `ContinuousVariable`
(memory; the SDE score formulas not checked), `settings`, `filters`, the
remaining tables, and the Metropolis-Hastings steps of `MLSimulation`.
Fixed:
- `MixedTwoPathTable`: a first step "either" was computed as
  "reciprocated" (`transTrip.EE`, `WWX.EE`, `WXX.ER`, `XWX.ER`); test
  `tests/mixed_two_step.R`, which fails on the old build for exactly
  these four and passes for the other five variants; the manual now
  defines these effects.
- `StatisticCalculator`: copies of simulated networks not freed; setting
  distances stored as int (cut `normSetRates` fractions); unknown setting
  name read past the map.
- `MLSimulation::cancelDiagonalMiniStep`: sqrt factor for non-simple rates
  had the sign of an insertion; not reachable now (ML refuses
  non-constant rate effects).
To the maintainers: §13.4 (`HigherFilter` symmetric case reversed; only
reachable via `make_constraint()` on a mixed pair), §13.5 (small points).
Checked, no problem: `MeetingSetting::validate` (guarded by the size
check), `ComposableSetting`, `DyadicSetting`, the other filters,
`BetweennessTable`, `CriticalInStarTable`, `TwoPathTable`.

Third round (2026-12-11): every remaining C++ file read in full: the
generic functions, the effects, `network` (iterators, layers), `utils`,
`ml` (`MiniStep`, `NetworkChange`, `BehaviorChange`, `Option`, the rest of
`MLSimulation`), `BehaviorVariable`, `ContinuousVariable`, the value
tables, `Model`, `EffectInfo`, `SimulationActorSet`, `Function`.
Result-changing fixes, branch 1.7.2 only, each with a test that fails on
the old build (MAINTAINERS §15 items 25-28): `allDifCovNetNet(In)`;
`covariateN()` for behavior covariates; `nDist2ActIntn`; the distance-2
covariate functions with missing ego and observed-alter count.
No-change cleanups on both branches (commits 8f3898e / d98ea04, then the
simulation/ML batch). Decision points: `dev/QUESTIONS_robert.md`.

## Open questions from earlier work

- `summary.sienaBayesFit()` now returns an object of class
  `summary.sienaBayesFit` with a print method (done 2026-12-10).

- 2026-12-11: effect review finished (through XXWClosure). 1.7.2 fixes 20-23 (sameX/diffXTransRecTrip, simXTransTrip, varAlt endow, threshold endow) uncommitted with quad/reci fixes 18-19; question 14.7 transRecTrip2 for maintainers. Final checkpoint172 running.
- 2026-12-11 (later): committed 1.7.2 f11c4a1, 74d43b8 (item 24 ML insertMissing pr1), 497ca70 (14.8, manual mixed transTrip elementary); robert 81f5095 (14.6/14.7), b6aa1fb (14.8). Worktree of robert in scratchpad wt_robert. MLSimulation permute/insert/delete/missing reviewed. Next: extend dev/check_change_statistics.R to behavior, symmetric and two-mode effects, endowment/creation; rest of MLSimulation (createEndStateDifferences, neighbourhoodChange).

**2026-12-16 (branch robert, uncommitted in worktree wt_robert; moved from 1.7.2):** `interpret_size(getChangeStats=TRUE)`
also for the last observation (C++: `StatisticCalculator` predictor
observation, `getTargets(returnStaticChangeContributions = 2)`); `multi_siena`
`set_algorithm_mcmc(initialEstimation = "global"/"groups"/"none")`, `prevAns`
as list of group fits, `priorSigmaFromPrewarm`; `groupEstimates` in result.
Tests `interpret_size_last_wave.R`, `multi_siena_initial.R`. Not in the
manual (RSiena_Manual.tex) yet.

**Questions round (2026-12-11):** all answered. 1.7.2 29f4e9a (negative categories, items 29-31: behavior category sizes, sameXV rounding, sharedToU signed sqrt); robert 1b0e2ef (negative categories). Speed vs 497ca70: MoM about equal or faster, ML +4% (noise). Not pushed.

**2026-12-30 (1.7.2, uncommitted):** `effectName` always starts with
"<dependent variable>: " except for basic rates (added in `createEffects()`,
not in `allEffects.csv`), and all names in an effects object are different. `tests/effect_names.R`. Does not change estimates, so
it should also go to branch `robert`.
