"""Frozen grading rules of AMENDMENT-2026-11-29-wicker-sample.md (dark-lens-dr4 Amendment 3).
Pure functions on per-event records; standard library only, no network.

Part of dark-lens-dr4 (MV2, Munim, Inc., mv2@munimtech.com). Apache-2.0.
Made with AI agents working in MV2's name; no human expert has checked it yet.
Frozen 2026-11-29, before Gaia DR4 (2026-12-02).

A record is a dict with: event, group (HIGH_CONFIDENCE / LOOSE / DARK_ONLY), dark_candidate (bool),
status ("OK" when the astrometric fit ran), label (bhfit.detection_verdict: DETECTED,
DETECTED_UNCALIBRATED, NOT_SIGNIFICANT_VS_FIELD, NOT_DETECTED, WRONG_SIGN, or a failure status),
and, when status is OK: thetaE, thetaE_total_err (mas), piE, mass_p (Monte Carlo mass percentiles
2.5/16/50/84/97.5, Msun) and masses (the paper's four prior estimates of the preferred solution,
name -> (median, minus, plus)).
"""
import math

VERSION = "0.1.0"
KAPPA = 8.144
WD_MAX = 1.4
NS_MAX = 2.5
N_HC = 17
P1_MIN_OK = 12        # P1 is NOT_GRADABLE if fewer high-confidence events have a fit
P1_CONFIRMED = 9      # more than half of the 17
P1_PARTLY = 4
P3_MIN_EVENTS = 3
P3_NO_FIT_RMS = 2.0   # every prior misses by more than 2 sigma rms -> NO_PRIOR_FITS
DETECTED = ("DETECTED", "DETECTED_UNCALIBRATED")


def detected(rec):
    return rec.get("status") == "OK" and rec.get("label") in DETECTED


def p1_label(n_det, n_ok):
    """Headline: the paper's 17 high-confidence events."""
    if n_ok < P1_MIN_OK:
        return "NOT_GRADABLE"
    if n_det >= P1_CONFIRMED:
        return "CONFIRMED"
    if n_det >= P1_PARTLY:
        return "PARTLY"
    return "NOT_CONFIRMED"


def ranking_label(hc_det, hc_ok, lo_det, lo_ok):
    """Reported, not graded: is the detection rate higher in the high-confidence group?"""
    if hc_ok == 0 or lo_ok == 0:
        return "NOT_GRADABLE"
    a, b = hc_det / hc_ok, lo_det / lo_ok
    if a > b:
        return "RANKING_HOLDS"
    if a < b:
        return "RANKING_FAILS"
    return "TIE"


def prior_z(mass_p, prior):
    """Signed distance of the DR4 mass median from one prior estimate, in combined sigma, using the
    error on the side facing the other value."""
    m16, m50, m84 = mass_p[1], mass_p[2], mass_p[3]
    med, mi, pl = prior
    if m50 >= med:
        sm, sp = m50 - m16, pl
    else:
        sm, sp = m84 - m50, mi
    d = math.sqrt(sm * sm + sp * sp)
    if d <= 0:
        return None
    return (m50 - med) / d


def prior_scores(recs):
    """P3: which Galactic prior predicted the DR4 masses of the detected events best."""
    use = [r for r in recs if detected(r) and r.get("mass_p") and r.get("masses")]
    names = []
    for r in use:
        for k in r["masses"]:
            if k not in names:
                names.append(k)
    scores = {}
    for k in names:
        zs = []
        for r in use:
            if k in r["masses"]:
                z = prior_z(r["mass_p"], r["masses"][k])
                if z is not None:
                    zs.append(z)
        scores[k] = dict(n=len(zs), n_within_1sigma=sum(1 for z in zs if abs(z) <= 1.0),
                         chi2=sum(z * z for z in zs), z=zs)
    if len(use) < P3_MIN_EVENTS or not scores:
        return dict(label="TOO_FEW", n_events=len(use), scores=scores)
    best = min(scores, key=lambda k: (scores[k]["chi2"] / max(1, scores[k]["n"]), k))
    rms = math.sqrt(scores[best]["chi2"] / max(1, scores[best]["n"]))
    label = "NO_PRIOR_FITS" if rms > P3_NO_FIT_RMS else "PRIOR_WINNER"
    return dict(label=label, winner=best, rms_z=rms, n_events=len(use), scores=scores)


def dark_class(rec):
    """P4 for the paper's dark-lens candidates."""
    if rec.get("status") != "OK":
        return rec.get("label") or rec.get("status") or "FAILED"
    if rec.get("label") == "WRONG_SIGN":
        return "WRONG_SIGN"
    if detected(rec):
        lo, hi = rec["mass_p"][0], rec["mass_p"][4]
        if lo is not None and lo >= NS_MAX:
            return "BLACK_HOLE_MASS_RANGE"
        if lo is not None and lo > WD_MAX:
            return "ABOVE_WHITE_DWARF_LIMIT"
        if hi is not None and hi <= WD_MAX:
            return "WHITE_DWARF_OR_STAR_RANGE"
        return "UNRESOLVED"
    th95 = max(0.0, rec["thetaE"]) + 1.645 * rec["thetaE_total_err"]
    m95 = th95 / (KAPPA * rec["piE"])
    if m95 < WD_MAX:
        return "UPPER_LIMIT_BELOW_1.4_MSUN"
    if m95 < NS_MAX:
        return "UPPER_LIMIT_BELOW_2.5_MSUN"
    return "NOT_CONSTRAINING"


def summarise(recs):
    hc = [r for r in recs if r.get("group") == "HIGH_CONFIDENCE"]
    lo = [r for r in recs if r.get("group") == "LOOSE"]
    hc_ok = sum(1 for r in hc if r.get("status") == "OK")
    hc_det = sum(1 for r in hc if detected(r))
    lo_ok = sum(1 for r in lo if r.get("status") == "OK")
    lo_det = sum(1 for r in lo if detected(r))
    unc = sum(1 for r in recs if r.get("label") == "DETECTED_UNCALIBRATED")
    return dict(
        P1=dict(label=p1_label(hc_det, hc_ok), n_detected=hc_det, n_fitted=hc_ok, n_events=len(hc),
                detected=[r["event"] for r in hc if detected(r)]),
        P2=dict(label=ranking_label(hc_det, hc_ok, lo_det, lo_ok), hc=[hc_det, hc_ok], loose=[lo_det, lo_ok]),
        P3=prior_scores(recs),
        P4={r["event"]: dark_class(r) for r in recs if r.get("dark_candidate")},
        n_uncalibrated_detections=unc,
    )
