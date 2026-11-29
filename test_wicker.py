"""Tests of Amendment 3 (Wicker et al. 2026 sample): the frozen event table and the grading rules.
No network. Run: python -m unittest -v test_wicker

Part of dark-lens-dr4 (MV2, Munim, Inc., mv2@munimtech.com). Apache-2.0.
Made with AI agents working in MV2's name.
"""
import math
import unittest

import wicker_events as W
import wicker_grade as G


def sep_arcsec(ra1, dec1, ra2, dec2):
    d = math.radians
    x = (ra1 - ra2) * math.cos(d(0.5 * (dec1 + dec2)))
    return math.hypot(x, dec1 - dec2) * 3600.0


class TestEvents(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(len(W.EVENTS), 23)
        self.assertEqual(len(W.HIGH_CONFIDENCE), 17)
        self.assertEqual(len(W.LOOSE), 4)
        self.assertEqual(set(W.DARK_CANDIDATES), {"Gaia17bdk", "Gaia18bmt", "Gaia18cik", "Gaia18dif"})
        self.assertEqual(len({e["name"] for e in W.EVENTS}), 23)
        self.assertEqual(len({e["dr3"] for e in W.EVENTS}), 23)

    def test_high_confidence_list_as_in_paper(self):
        paper = ("Gaia18ajt Gaia18akb Gaia18bmt Gaia18ceb Gaia18ces Gaia18cgp Gaia18cjk Gaia18cov Gaia18dep "
                 "Gaia18dif Gaia19aqw Gaia19bcm Gaia19bii Gaia19chi Gaia19dae Gaia19dtd Gaia19eca").split()
        self.assertEqual(sorted(W.HIGH_CONFIDENCE), sorted(paper))
        self.assertEqual(sorted(W.LOOSE), ["Gaia18cib", "Gaia18cnm", "Gaia19eim", "Gaia19eku"])

    def test_preferred_is_lowest_chi2(self):
        pref = {e["name"]: e["preferred"] for e in W.EVENTS}
        self.assertEqual(pref["Gaia18dif"], "B")
        self.assertEqual(pref["Gaia19chi"], "B")
        self.assertEqual(pref["Gaia19dae"], "B")
        self.assertEqual(pref["Gaia19dtd"], "A")
        self.assertEqual(pref["Gaia18cik"], "A")
        self.assertEqual(pref["Gaia18bmt"], "A")
        self.assertEqual(pref["Gaia19eca"], "A")

    def test_t0par_is_preferred_t0(self):
        for e in W.EVENTS:
            self.assertAlmostEqual(e["t0par_jd"], e["sols"][e["preferred"]]["t0"] + 2450000.0, places=6)
            self.assertTrue(2456863.5 < e["t0par_jd"] < 2458868.5)   # peak inside the DR4 window

    def test_solution_fields(self):
        for e in W.EVENTS:
            for s in e["sols"].values():
                for k in ("t0", "u0", "tE", "piEN", "piEE", "g"):
                    err = s[k + "_err"]
                    self.assertEqual(len(err), 2)
                    self.assertTrue(err[0] >= 0 and err[1] >= 0, (e["name"], k))
                self.assertTrue(s["tE"] > 0)
                self.assertTrue(math.hypot(s["piEN"], s["piEE"]) > 0)
                self.assertEqual(sorted(s["masses"]), sorted(W.PRIORS))
                for m in s["masses"].values():
                    self.assertEqual(len(m), 3)
                    self.assertTrue(m[0] > 0)

    def test_dr3_positions_match_paper(self):
        for e in W.EVENTS:
            self.assertLess(sep_arcsec(e["ra"], e["dec"], e["paper_radec"][0], e["paper_radec"][1]), 0.5, e["name"])

    def test_spot_values(self):
        ev = {e["name"]: e for e in W.EVENTS}
        s = ev["Gaia19bcm"]["sols"]["A"]
        self.assertEqual((s["t0"], s["u0"], s["tE"], s["piEN"], s["piEE"]), (8551.198, -0.271, 31.93, -0.174, 0.498))
        self.assertEqual(s["masses"]["pyL+DS"], (0.64, 0.10, 0.13))
        self.assertEqual(ev["Gaia19bcm"]["dr3"], 5230425299224777088)


class TestGrade(unittest.TestCase):
    def test_p1(self):
        self.assertEqual(G.p1_label(9, 17), "CONFIRMED")
        self.assertEqual(G.p1_label(8, 17), "PARTLY")
        self.assertEqual(G.p1_label(4, 12), "PARTLY")
        self.assertEqual(G.p1_label(3, 17), "NOT_CONFIRMED")
        self.assertEqual(G.p1_label(17, 11), "NOT_GRADABLE")

    def test_ranking(self):
        self.assertEqual(G.ranking_label(5, 10, 1, 4), "RANKING_HOLDS")
        self.assertEqual(G.ranking_label(1, 4, 2, 4), "RANKING_FAILS")
        self.assertEqual(G.ranking_label(1, 2, 2, 4), "TIE")
        self.assertEqual(G.ranking_label(1, 2, 0, 0), "NOT_GRADABLE")

    def test_prior_z(self):
        mp = [0.2, 0.4, 0.5, 0.7, 0.9]
        self.assertAlmostEqual(G.prior_z(mp, (0.3, 0.1, 0.1)), math.sqrt(2.0), places=6)
        self.assertAlmostEqual(G.prior_z(mp, (0.9, 0.3, 0.1)), -0.4 / math.sqrt(0.13), places=6)

    @staticmethod
    def _det(masses, label="DETECTED"):
        return dict(event="x", group="HIGH_CONFIDENCE", status="OK", label=label,
                    mass_p=[0.1, 0.4, 0.5, 0.6, 0.9], masses=masses)

    def test_prior_scores(self):
        m = {"pyL": (0.5, 0.1, 0.1), "BGM": (1.0, 0.1, 0.1)}
        recs = [self._det(m) for _ in range(3)] + [self._det(m, label="NOT_DETECTED")]
        r = G.prior_scores(recs)
        self.assertEqual(r["label"], "PRIOR_WINNER")
        self.assertEqual(r["winner"], "pyL")
        self.assertEqual(r["n_events"], 3)
        self.assertEqual(r["scores"]["pyL"]["n_within_1sigma"], 3)
        self.assertAlmostEqual(r["scores"]["pyL"]["chi2"], 0.0, places=9)
        self.assertAlmostEqual(r["scores"]["BGM"]["chi2"], 37.5, places=6)
        self.assertEqual(r["scores"]["BGM"]["n_within_1sigma"], 0)

    def test_prior_scores_too_few_and_no_fit(self):
        m = {"pyL": (0.5, 0.1, 0.1)}
        self.assertEqual(G.prior_scores([self._det(m), self._det(m)])["label"], "TOO_FEW")
        r = G.prior_scores([self._det({"BGM": (1.0, 0.1, 0.1)}) for _ in range(3)])
        self.assertEqual(r["label"], "NO_PRIOR_FITS")
        self.assertEqual(r["winner"], "BGM")
        self.assertAlmostEqual(r["rms_z"], 0.5 / math.sqrt(0.02), places=6)

    def test_dark_class(self):
        def d(mp):
            return dict(status="OK", label="DETECTED", mass_p=mp)
        self.assertEqual(G.dark_class(d([2.6, 3, 4, 5, 6])), "BLACK_HOLE_MASS_RANGE")
        self.assertEqual(G.dark_class(d([1.5, 2, 3, 4, 5])), "ABOVE_WHITE_DWARF_LIMIT")
        self.assertEqual(G.dark_class(d([0.2, 0.3, 0.5, 0.8, 1.2])), "WHITE_DWARF_OR_STAR_RANGE")
        self.assertEqual(G.dark_class(d([0.5, 1, 2, 3, 4])), "UNRESOLVED")

        def n(th, err, pie, label="NOT_DETECTED"):
            return dict(status="OK", label=label, thetaE=th, thetaE_total_err=err, piE=pie)
        self.assertEqual(G.dark_class(n(0.1, 0.2, 0.1)), "UPPER_LIMIT_BELOW_1.4_MSUN")
        self.assertEqual(G.dark_class(n(0.1, 0.2, 0.03)), "UPPER_LIMIT_BELOW_2.5_MSUN")
        self.assertEqual(G.dark_class(n(0.1, 0.2, 0.01)), "NOT_CONSTRAINING")
        self.assertEqual(G.dark_class(n(-0.5, 0.2, 0.1)), "UPPER_LIMIT_BELOW_1.4_MSUN")
        self.assertEqual(G.dark_class(n(-0.9, 0.2, 0.1, label="WRONG_SIGN")), "WRONG_SIGN")
        self.assertEqual(G.dark_class(dict(status="NO_EPOCHS", label="NO_EPOCHS")), "NO_EPOCHS")

    def test_summarise(self):
        recs = []
        for i in range(17):
            if i < 9:
                recs.append(dict(event="h%d" % i, group="HIGH_CONFIDENCE", status="OK", label="DETECTED"))
            elif i < 12:
                recs.append(dict(event="h%d" % i, group="HIGH_CONFIDENCE", status="OK", label="NOT_DETECTED"))
            else:
                recs.append(dict(event="h%d" % i, group="HIGH_CONFIDENCE", status="NO_EPOCHS", label="NO_EPOCHS"))
        recs += [dict(event="l%d" % i, group="LOOSE", status="OK", label="NOT_DETECTED") for i in range(2)]
        recs.append(dict(event="u", group="LOOSE", status="OK", label="DETECTED_UNCALIBRATED"))
        s = G.summarise(recs)
        self.assertEqual(s["P1"]["label"], "CONFIRMED")
        self.assertEqual((s["P1"]["n_detected"], s["P1"]["n_fitted"], s["P1"]["n_events"]), (9, 12, 17))
        self.assertEqual(s["P2"]["label"], "RANKING_HOLDS")   # 9/12 > 1/3
        self.assertEqual(s["P2"]["loose"], [1, 3])
        self.assertEqual(s["P3"]["label"], "TOO_FEW")
        self.assertEqual(s["P4"], {})
        self.assertEqual(s["n_uncalibrated_detections"], 1)


if __name__ == "__main__":
    unittest.main()
