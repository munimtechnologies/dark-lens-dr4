#!/usr/bin/env python3
"""Gaia DR4 release-day step for Amendment 3 of dark-lens-dr4: fit the Wicker et al. (2026) Gaia
Science Alerts sample with the frozen pipeline (bhfit, traj) and grade it as frozen in
AMENDMENT-2026-11-29-wicker-sample.md.

MV2, Munim, Inc. (mv2@munimtech.com). Apache-2.0. Made with AI agents working in MV2's name.
Frozen on 2026-11-29, before DR4 (2026-12-02). Runs after bh_job.py, control_job.py and
extra_job.py in the same job; follows their trajectory choice and carries the control flag.
Usage: python wicker_job.py --data-dir /data --out-dir /out [--release "Gaia DR4"]

u0 sign: the paper's fits are pyLIMA fits, whose u0 sign convention may differ from the Gould (2004)
convention of traj.py. The frozen statistic is therefore the larger constrained-fit S/N of the two
u0 signs, for the events and, identically, for every field-star null.
"""
import argparse
import json
import math
import os
import time

import bh_job as J
import bhfit as B
import control_job as CJ
import wicker_events as W
import wicker_grade as G

T0 = time.time()


def log(msg):
    print("[%7.1fs] wicker: %s" % (time.time() - T0, msg), flush=True)


def flipped(sol, sign):
    s = dict(sol)
    s["u0"] = sign * sol["u0"]
    return s


def best_fit(pts, sol, ev, use_mulens):
    """Constrained fits with u0 as printed (+1) and flipped (-1); the higher S/N wins."""
    fits = {}
    for sign in (1, -1):
        s = flipped(sol, sign)
        try:
            fits[sign] = (B.fit_event(pts, s, ev["ra"], ev["dec"], t0par_jd=ev["t0par_jd"],
                                      tb=CJ.tb_for(pts, s, ev, use_mulens)), s)
        except Exception as ex:
            fits[sign] = (dict(status="ERROR", error=str(ex)[:300]), s)
    ok = [k for k in fits if fits[k][0].get("status") == "OK"]
    if not ok:
        return fits[1][0], fits[1][1], 1, fits
    k = max(ok, key=lambda k: (fits[k][0]["snr"], k))
    return fits[k][0], fits[k][1], k, fits


def analyse(ev, data_dir, release, use_mulens, out_dir=None):
    rec = dict(event=ev["name"], group=ev["group"], dark_candidate=ev["dark_candidate"], dr3=str(ev["dr3"]),
               preferred=ev["preferred"])
    src = CJ.counterpart(ev)
    rec["dr4_source"] = None if src is None else dict(src, source_id=str(src["source_id"]))
    sid = src["source_id"] if src else ev["dr3"]
    rows = J.fetch_rows(sid, data_dir, release)
    if rows is None and src is not None and sid != ev["dr3"]:
        rows = J.fetch_rows(ev["dr3"], data_dir, release)
        sid = ev["dr3"]
    if not rows:
        rec.update(status="NO_EPOCHS", label="NO_EPOCHS")
        return rec
    rec["epoch_source_id"] = str(sid)
    pts, counts = J.points_from_rows(rows)
    rec["epoch_counts"] = counts
    sol = ev["sols"][ev["preferred"]]
    fr, s_best, sign, fits = best_fit(pts, sol, ev, use_mulens)
    rec["fits"] = {str(k): CJ.strip(v[0]) for k, v in fits.items()}
    rec["u0_sign_used"] = sign
    rec["status"] = fr.get("status", "FAILED")
    if rec["status"] != "OK":
        rec["label"] = rec["status"]
        return rec
    mc = B.monte_carlo(pts, fr, s_best, ev["ra"], ev["dec"], t0par_jd=ev["t0par_jd"])
    nulls = []
    if src is not None:
        for nid in J.neighbours(src, src["g"] if src.get("g") is not None else ev["g_dr3"]):
            try:
                nrows = J.fetch_rows(nid, data_dir, release)
                if not nrows:
                    continue
                npts, _ = J.points_from_rows(nrows)
                nf, _, _, _ = best_fit(npts, sol, ev, use_mulens)
                if nf.get("status") == "OK":
                    nulls.append(nf["snr"])
            except Exception as ex:
                log("null %s failed: %s" % (nid, str(ex)[:160]))
    fap = B.empirical_fap(fr["snr"], nulls) if fr["snr"] > 0 else None
    rec.update(label=B.detection_verdict(fr, fap), fap=fap, null_snrs=nulls, monte_carlo=mc,
               thetaE=fr["thetaE"], thetaE_err=fr["thetaE_err"], snr=fr["snr"],
               thetaE_total_err=mc["thetaE_total_err"], mass_p=mc["mass_p"],
               piE=math.hypot(s_best["piEN"], s_best["piEE"]), masses=sol["masses"])
    # reported, never graded: the other A/B solution
    for name, other in ev["sols"].items():
        if name != ev["preferred"]:
            ofr, _, osign, _ = best_fit(pts, other, ev, use_mulens)
            rec["other_solution_" + name] = dict(CJ.strip(ofr), u0_sign_used=osign)
    if out_dir:
        try:
            CJ._points_csv(os.path.join(out_dir, "points_%s.csv" % ev["name"].lower()), pts, fr, s_best, ev,
                           use_mulens)
        except Exception as ex:
            log("points csv %s failed: %s" % (ev["name"], str(ex)[:160]))
    return rec


def control_flag(out_dir):
    try:
        with open(os.path.join(out_dir, "control", "results_control.json")) as f:
            return json.load(f).get("headline_flag")
    except Exception:
        return None


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--release", default="Gaia DR4")
    a = ap.parse_args(argv)
    out_dir = os.path.join(a.out_dir, "wicker")
    os.makedirs(out_dir, exist_ok=True)
    use_mulens = False
    try:
        with open(os.path.join(a.out_dir, "results.json")) as f:
            use_mulens = json.load(f).get("trajectories") == "MulensModel"
    except Exception:
        pass
    res = dict(project="dark-lens-dr4", part="amendment-3-wicker", events_version=W.VERSION,
               grade_version=G.VERSION, bhfit_version=B.VERSION, release=a.release,
               trajectories="MulensModel" if use_mulens else "traj.py", control_flag=control_flag(a.out_dir),
               events=[])
    for ev in W.EVENTS:
        try:
            rec = analyse(ev, a.data_dir, a.release, use_mulens, out_dir)
        except Exception as ex:  # one bad event must not stop the others
            rec = dict(event=ev["name"], group=ev["group"], dark_candidate=ev["dark_candidate"],
                       status="ERROR", label="ERROR", error=str(ex)[:500])
        log("%s: %s %s" % (ev["name"], rec.get("label"), rec.get("snr")))
        res["events"].append(rec)
    res["grades"] = G.summarise(res["events"])
    res["runtime_s"] = round(time.time() - T0, 1)
    with open(os.path.join(out_dir, "results_wicker.json"), "w") as f:
        json.dump(res, f, indent=1, default=str)
    log("P1 %s; P3 %s" % (res["grades"]["P1"]["label"], res["grades"]["P3"]["label"]))
    return res


if __name__ == "__main__":
    main()
