# Amendment 3 (2026-11-29): the Wicker et al. (2026) Gaia-alert sample

Frozen on 2026-11-29 (about 04:40 UTC), three days before Gaia DR4 (archive opens 2026-12-02). No DR4 data
exist yet, and no Gaia epoch astrometry of any of these events has ever been public. This amendment adds
tests; it changes nothing in PREREGISTRATION.md, Amendment 1 (Gaia19bld control) or Amendment 2
(Gaia19dke, Gaia18cbf). No human expert has checked this plan yet; it was made with AI agents working in
the name of MV2 of Munim, Inc.

## Why

[Wicker et al. (2026, arXiv:2611.24561)](https://arxiv.org/abs/2611.24561), accepted by A&A, selected 56
Gaia Science Alerts microlensing events (71 point-lens solutions) with a measurable photometric parallax,
estimated each lens's mass and distance with four Galactic-prior set-ups (pyLIMASS and the Besancon model,
each with and without a source-distance prior), and simulated DR4-like along-scan astrometry. They find that
the masses "remain strongly prior-dependent" without the angular Einstein radius thetaE, and forecast that
47 of 284 event-solution-prior branches, spread over **17 events**, give a high-confidence astrometric
detection in DR4 (Delta-BIC > 10 and S/N(thetaE) > 3). "These predictions can be tested once epoch
astrometry is released in Gaia DR4." This amendment is that test, fixed before the data exist, plus the
measurement the paper says only DR4 can make: which prior gives the right masses.

Population forecasts without named events (Kaczmarek et al. 2026, arXiv:2609.10705: 322 +- 70 events with
astrometric signals in DR4) are not graded here.

## Events (wicker_events.py)

- **HIGH_CONFIDENCE (17):** Gaia18ajt, 18akb, 18bmt, 18ceb, 18ces, 18cgp, 18cjk, 18cov, 18dep, 18dif,
  19aqw, 19bcm, 19bii, 19chi, 19dae, 19dtd, 19eca.
- **LOOSE (4, comparison):** Gaia18cib, 18cnm, 19eim, 19eku (added only by the paper's Delta-BIC > 3 cut).
- **DARK_ONLY (2):** Gaia17bdk, Gaia18cik, which the paper flags with Gaia18bmt and Gaia18dif as candidates
  for massive or dark lenses.
- Light-curve parameters (Tables 2-4), the four prior masses (Tables 5-7) and Gaia DR3 counterparts (one
  source within 0.4 arcsec of each paper position, Gaia@AIP TAP, 2026-11-29) are frozen in
  `wicker_events.py` with their sources. Preferred solution: the lower chi2 of the paper's A/B pair (A on a
  tie: Gaia18bmt). The paper does not state t0,par; it is frozen at the preferred solution's t0.

## Method (wicker_job.py, frozen pipeline)

Same as the headline events: DR4 counterpart by propagated DR3 position, DR4 along-scan epoch astrometry,
`bhfit.fit_event` (five source parameters plus the centroid-shift template with orientation fixed by piE,
blend dilution A/(A+g) with g floored at 0, jitter, one 5-sigma clip, coverage gate u <= 2), the 400-draw
Monte Carlo for thetaE and M = thetaE / (kappa piE), and up to 12 field-star nulls for an empirical FAP.

One addition, fixed now because the paper's fits are pyLIMA fits and traj.py uses the Gould (2004) sign
convention: the statistic is the **larger constrained-fit S/N of the two u0 signs**, computed identically for
every null. Detection = `bhfit.detection_verdict`: S/N >= 3 and FAP <= 0.10 (DETECTED), or S/N >= 3 with
fewer than 8 nulls (DETECTED_UNCALIBRATED, counted as detected and reported separately).

## Grades (wicker_grade.py)

- **P1 (headline), the 17 high-confidence events:** NOT_GRADABLE if fewer than 12 have a fit;
  **CONFIRMED** if >= 9 are detected; **PARTLY** if 4-8; **NOT_CONFIRMED** if <= 3.
- **P2 (reported):** detection rate of the 17 vs the LOOSE four: RANKING_HOLDS / RANKING_FAILS / TIE.
- **P3, which prior was right:** for every detected event, z = (M_DR4 - M_prior) / sqrt(s_DR4^2 + s_prior^2),
  using the errors on the facing sides, for each of pyL+DS, pyL, BGM+DS, BGM. With >= 3 detected events the
  prior with the lowest mean z^2 wins (PRIOR_WINNER), unless even its rms z exceeds 2 (NO_PRIOR_FITS).
  Fewer than 3: TOO_FEW.
- **P4, dark-lens candidates** (Gaia17bdk, 18bmt, 18cik, 18dif): detected -> BLACK_HOLE_MASS_RANGE
  (2.5th-percentile mass >= 2.5 Msun), ABOVE_WHITE_DWARF_LIMIT (> 1.4), WHITE_DWARF_OR_STAR_RANGE (97.5th
  <= 1.4) or UNRESOLVED; not detected -> 95% upper mass limit: UPPER_LIMIT_BELOW_1.4_MSUN,
  UPPER_LIMIT_BELOW_2.5_MSUN or NOT_CONSTRAINING; WRONG_SIGN if S/N <= -3.
- Amendment 1's control flag (Gaia19bld recovered or not) is carried into results and reported first if it
  fails. Other A/B solutions are fitted and reported, never graded.

## What would matter

A CONFIRMED P1 would be the first measured astrometric masses for a sample of Gaia-alert lenses, and the
first check of a DR4 microlensing forecast. P3 would say which Galactic model gives the right lens masses
for photometric-parallax events, the question the paper leaves open. A P4 mass above 2.5 Msun for a lens that
emits no light would be a new isolated black-hole candidate.

## Limits fixed in advance

The DR4 time series (2014-07-25 to 2020-01-20) is the paper's own premise; events with few transits near
peak will fail the coverage gate. Our fitter is not the paper's (astromet), our blend model treats all blend
light as unshifted, and the u0-sign rule costs a small look-elsewhere penalty that the nulls carry. Fit
parameters were transcribed from the HTML of arXiv v1; if a later version changes a preferred solution's
piE by more than 3 sigma, both results are reported.

## Run

On or after 2026-12-02 11:00 UTC, file `dr4day/job.template-a3.json` (supersedes `dr4day/job.template.json`;
it adds `test_wicker` and `wicker_job.py` after `extra_job.py`). Output: `/out/wicker/results_wicker.json`.

MV2, Munim, Inc. (mv2@munimtech.com). Apache-2.0 (code); text CC BY 4.0.
