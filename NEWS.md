# lrmap 0.2.0

## Changes in results
- p-values (`p`, `p_type`) are empirical: the share of shifted layouts whose score reaches the observed one.
  Before they came from a normal tail on z; shifted scores are right-skewed, and on null data the normal tail
  made false calls at the niche scale on sections of any size (11 to 13 of about 640 tests at 5 mm; 0 with
  empirical p). `z` and `z_type` are unchanged and reported as effect sizes. `p_emp` is gone (it is `p`).
- Tests with fewer than `min_exceed` exceedances after all their shifts get p from a generalised Pareto tail
  fitted to their largest shifted scores (`tail = TRUE`; column `tail`). Without it a count cannot go below
  1 / (1 + `max_shifts`), and a single true pair among about 600 tests was never called at 1,000 shifts.
- Every test gets `B` shifts; tests that fewer than `min_exceed` shifted layouts reach get more, doubling up
  to `max_shifts` (1,000; users can raise it). The new column `n_shifts` reports the shifts per test.
- A paracrine or niche scale is skipped, with a warning, when fewer than `min_blocks` (400) kernel-sized
  squares hold cells (a tissue under about 20 kernel widths across: 3 mm for the default niche kernel). On
  such sections the shift null is not valid whichever p-value is used. Between 20 and 30 kernel widths a
  warning says p-values are approximate. `settings$skipped` lists skipped scales.
- `fold` and `fold_type` are 0, not negative, when a leak-corrected score is negative.

## Leak
- `lrmap(leak = TRUE)` estimates the leak on the `spill_edges` and `k` it removes it on (before: always on
  the default graph).
- `lrmap_leak()`: `min_cells` defaults to twice the coefficients of the first-stage regression, at most 60,
  as in edgeICG (before: 60); new arguments `huber` and `max_k`. The table keeps the first-stage settings
  (attribute `design`), and `lrmap()` reuses them for the removal.
- `lrmap()`: new `leak_min_support`; the fit keeps the coefficients it removed (`fit$leak`).
- `lrmap_local()` takes `leak` and `spill_edges` and then returns the leak-corrected values.

## Other
- New arguments for values that were fixed: `n_var`, `min_density`, `contact_cap`.
- The shifts no longer change the caller's random number stream; the first shifts are the same for any
  number of shifts.
