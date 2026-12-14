# Open questions from the C++ review (2026-12-11)

Decision points found while reviewing the C++ code.
Branch 1.7.2 = result-changing fixes; branch robert (1.7.1) = everything else.

## Open

None.

## Answered (2026-12-11)

- 1, 2, 5: moved to `dev/MAINTAINERS_robert.md` 13.6, 13.7, 13.8.
- 9, 10: already questions in MAINTAINERS (14.8 and section 15, item 24).
- 3 (negative values): allowed, both branches. `sameXInPop` and related
  (parameter 3, 4): every integer value from -20 to 20 is a category.
  `homXOutAct2`, `sameXV`, `sameXVInPop`: values below 1 are not categories
  (as the manual defines); `homXOutAct2` uses the original values of a
  centered covariate (rounding centered values would shift the
  categories). Test `tests/negative_categories.R`.
- 4 (behavior category sizes): updated with the behavior, 1.7.2 item 29.
- 7 (`sameXV` rounding): neither value rounded, 1.7.2 item 30.
- 8 (gwesp/gwdsp weight tables): both branches, now a NEWS bug correction.
- 6 (`sharedToU`, `avAltU.2M.tie`, parameters 4-6): signed square root,
  1.7.2 item 31.
