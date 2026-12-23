"""阶段 5.7 和 5.9 的独立回归值、分组约束及反演可行域。"""

import json
import unittest
from copy import deepcopy
from pathlib import Path

from neutralization.calibration import calibrate


DATA = Path(__file__).resolve().parents[1] / "data" / "windows.json"


class CalibrationTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads(DATA.read_text(encoding="utf-8"))
        cls.report = calibrate(cls.rows)

    def test_window_screening(self):
        train, hold = self.report["training"], self.report["holdout"]
        for group, expected in [(train, (64, 59, 54, 9)), (hold, (29, 29, 19, 5))]:
            self.assertEqual((group["initial"], group["complete"], group["selected"],
                              group["above_90_c"]), expected)
            self.assertEqual(len(group["predictions"]), group["selected"])
        reasons = {row["date"]: row["reason"] for row in train["excluded"]}
        self.assertEqual(reasons["2026-07-09 13:00"], "incomplete")
        self.assertEqual(reasons["2026-05-20 13:00"], "FT2500")
        self.assertEqual(train["original"]["s15_moisture_pct"]["n"], 52)
        self.assertEqual(hold["original"]["s15_moisture_pct"]["n"], 17)
        json.dumps(self.report, allow_nan=False)

    def test_sequential_inversion(self):
        params = self.report["parameters"]
        self.assertAlmostEqual(params["soap_efficiency"], 0.97975009, places=8)
        self.assertAlmostEqual(params["soap_partition"], 51.28563, places=5)
        inv = self.report["inversions"]
        self.assertEqual(len(inv), 54)
        may4 = next(r for r in inv if r["date"] == "2026-05-04 08:00")
        self.assertAlmostEqual(may4["soap_efficiency"], 0.970099, places=6)
        self.assertAlmostEqual(may4["soap_partition"], 43.344, places=3)
        train = self.report["training"]
        for key, initial, corrected in [("s14_soap_ppm", 162.82, 77.20),
                                        ("s25_soap_ppm", 57.09, 18.15)]:
            self.assertAlmostEqual(train["original"][key]["mae"], initial, places=2)
            self.assertAlmostEqual(train["calibrated"][key]["mae"], corrected, places=2)

    def test_holdout_quality(self):
        hold = self.report["holdout"]
        for route, mae in [("original", 120.23), ("calibrated", 45.68),
                           ("feed_only_original", 143.95), ("feed_only_calibrated", 62.37)]:
            self.assertAlmostEqual(hold[route]["s25_soap_ppm"]["mae"], mae, places=2)
        corrected = hold["calibrated"]
        self.assertAlmostEqual(corrected["s25_soap_ppm"]["bias"], 44.64, places=2)
        self.assertAlmostEqual(corrected["s25_soap_ppm"]["rmse"], 56.68, places=2)
        for key, mae, places in [
            ("s14_soap_ppm", 108.43, 2), ("s14_ffa_pct", 0.05711, 5),
            ("s25_ffa_pct", 0.04427, 5), ("s25_phosphorus_ppm", 0.55, 2),
            ("s25_moisture_pct", 0.00497, 5), ("s25_impurities_pct", 0.00272, 5),
            ("s15_moisture_pct", 3.87375, 5),
        ]:
            with self.subTest(metric=key):
                self.assertAlmostEqual(corrected[key]["mae"], mae, places=places)
                self.assertEqual(corrected[key]["unit"], "pp" if key.endswith("_pct") else "ppm")

    def test_holdout_diagnostics(self):
        diag = self.report["diagnostics"]
        self.assertEqual(diag["all_complete"]["calibrated"]["n"], 29)
        self.assertAlmostEqual(diag["all_complete"]["calibrated"]["mae"], 40.73, places=2)
        self.assertEqual(diag["above_training_ffa"]["n"], 7)
        self.assertAlmostEqual(diag["above_training_ffa"]["mae"], 84.22, places=2)
        self.assertAlmostEqual(diag["at_or_below_training_ffa"]["mae"], 23.20, places=2)
        self.assertEqual(diag["above_80_ppm"], dict(observed=0, original=17, calibrated=8))
        self.assertEqual(diag["overestimated"], dict(original=19, calibrated=17))
        self.assertEqual((diag["negative_excess"], diag["ffa_limited"]), (12, 7))

    def test_no_holdout_leakage(self):
        # 单窗训练有封闭解。改变 8 月两项化验，只应改变误差。
        train = self.rows[0]
        aug = deepcopy(next(r for r in self.rows if r["date"] == "2026-08-03 08:00"))
        before = calibrate([train, aug])
        aug["observed"].update(s14_soap_ppm=1, s25_soap_ppm=2)
        after = calibrate([aug, train])
        self.assertEqual(before["parameters"], after["parameters"])
        for route in ("original", "calibrated", "feed_only_original", "feed_only_calibrated"):
            self.assertEqual(before["holdout"]["predictions"][0][route],
                             after["holdout"]["predictions"][0][route])
        self.assertNotEqual(before["holdout"]["calibrated"], after["holdout"]["calibrated"])
        for key in ("s14_soap_ppm", "s25_soap_ppm"):
            self.assertLess(before["training"]["calibrated"][key]["mae"], 1e-7)

    def test_missing_holdout_soap_is_not_a_zero_measurement(self):
        aug = deepcopy(next(r for r in self.rows if r["date"] == "2026-08-03 08:00"))
        aug["observed"]["s25_soap_ppm"] = None
        result = calibrate([self.rows[0], aug])
        self.assertIsNone(result["holdout"]["original"]["s25_soap_ppm"]["mae"])
        self.assertEqual(result["diagnostics"]["soap_comparison_n"], 0)
        self.assertEqual(result["holdout"]["original"]["s25_ffa_pct"]["n"], 1)

    def test_infeasible_or_duplicate_data(self):
        with self.assertRaises(ValueError):
            calibrate([])
        with self.assertRaisesRegex(ValueError, "重复"):
            calibrate([self.rows[0], self.rows[0]])
        for key in ("s14_soap_ppm", "s25_soap_ppm"):
            invalid = deepcopy(self.rows[0])
            invalid["observed"][key] = 900000
            with self.assertRaisesRegex(ValueError, invalid["date"]):
                calibrate([invalid])


if __name__ == "__main__":
    unittest.main()
