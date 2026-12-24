"""阶段 5.7 和 5.9 的独立回归值、分组约束及反演可行域。"""

import json
import unittest
from copy import deepcopy
from tests.cases import historical_rows, CANDIDATE

from neutralization.分析.历史标定 import calibrate, compare_ffa, _case


class CalibrationTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        """功能　准备训练和留出月份的共享基准。
        输入　cls 为历史标定测试类。
        输出　把窗口和基准回放结果存入类属性，无返回值。
        """
        cls.rows = historical_rows()
        # 0.4 版回归基准。legacy 只切换脂肪酸反应，磷酸调理仍按平推流计算。
        cls.report = calibrate(cls.rows, ffa_model="legacy")

    def test_window_screening(self):
        """功能　检查运行筛选与月份划分。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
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
        """功能　核对先离心后水洗的参数反演。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        params = self.report["parameters"]
        self.assertAlmostEqual(params["soap_efficiency"], 0.97975273, places=8)
        self.assertAlmostEqual(params["soap_partition"], 51.29244, places=5)
        inv = self.report["inversions"]
        self.assertEqual(len(inv), 54)
        may4 = next(r for r in inv if r["date"] == "2026-05-04 08:00")
        self.assertAlmostEqual(may4["soap_efficiency"], 0.970151, places=6)
        self.assertAlmostEqual(may4["soap_partition"], 42.649, places=3)
        train = self.report["training"]
        for key, initial, corrected in [("s14_soap_ppm", 163.10, 77.28),
                                        ("s25_soap_ppm", 57.04, 18.09)]:
            self.assertAlmostEqual(train["original"][key]["mae"], initial, places=2)
            self.assertAlmostEqual(train["calibrated"][key]["mae"], corrected, places=2)

    def test_holdout_quality(self):
        """功能　核对留出月份各指标预测误差。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        hold = self.report["holdout"]
        for route, mae in [("original", 120.12), ("calibrated", 45.57),
                           ("feed_only_original", 141.89), ("feed_only_calibrated", 60.44)]:
            self.assertAlmostEqual(hold[route]["s25_soap_ppm"]["mae"], mae, places=2)
        corrected = hold["calibrated"]
        self.assertAlmostEqual(corrected["s25_soap_ppm"]["bias"], 44.47, places=2)
        self.assertAlmostEqual(corrected["s25_soap_ppm"]["rmse"], 56.53, places=2)
        for key, mae, places in [
            ("s14_soap_ppm", 108.37, 2), ("s14_ffa_pct", 0.05711, 5),
            ("s25_ffa_pct", 0.04436, 5), ("s25_phosphorus_ppm", 0.63, 2),
            ("s25_moisture_pct", 0.00497, 5), ("s25_impurities_pct", 0.00272, 5),
            ("s15_moisture_pct", 3.86779, 5),
        ]:
            with self.subTest(metric=key):
                self.assertAlmostEqual(corrected[key]["mae"], mae, places=places)
                self.assertEqual(corrected[key]["unit"], "pp" if key.endswith("_pct") else "ppm")

    def test_holdout_diagnostics(self):
        """功能　复核高酸度分组和超限统计。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        diag = self.report["diagnostics"]
        self.assertEqual(diag["all_complete"]["calibrated"]["n"], 29)
        self.assertAlmostEqual(diag["all_complete"]["calibrated"]["mae"], 40.65, places=2)
        self.assertEqual(diag["above_training_ffa"]["n"], 7)
        self.assertAlmostEqual(diag["above_training_ffa"]["mae"], 84.01, places=2)
        self.assertAlmostEqual(diag["at_or_below_training_ffa"]["mae"], 23.14, places=2)
        self.assertEqual(diag["above_80_ppm"], dict(observed=0, original=17, calibrated=8))
        self.assertEqual(diag["overestimated"], dict(original=19, calibrated=17))
        self.assertEqual((diag["negative_excess"], diag["ffa_limited"]), (12, 7))

    def test_no_holdout_leakage(self):
        """功能　确保留出化验不参与训练。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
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

    def test_cstr_window_matching_and_baselines(self):
        """功能　检查电流配对与三种中和路径。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        report = compare_ffa(self.rows)
        self.assertEqual(len(report["samples"]), 60)
        self.assertTrue(all(r["date"] < "2026-08-17" for r in report["samples"]))
        self.assertLess(max(r["mass_error_pct"] for r in report["samples"]), 1e-9)
        for row in report["samples"]:
            self.assertLessEqual(row["ffa_conversion"], row["stoich_ceiling"] + 1e-12)
            self.assertLess(abs(row["cstr_residual"]), 1e-10)
        self.assertGreater(len(set(round(r["ffa_conversion"], 5) for r in report["samples"])), 40)
        for group, n in (("training", 54), ("holdout", 6)):
            for mode in ("legacy", "fixed_mixing", "cstr"):
                self.assertEqual(report["summary"][group][mode]["s14_ffa_pct"]["n"], n)
        overall = report["summary"]["all"]
        self.assertAlmostEqual(overall["legacy"]["s14_ffa_pct"]["mae"], 0.01891007)
        self.assertAlmostEqual(overall["cstr"]["s14_ffa_pct"]["mae"], 0.01626305)

    def test_current_is_optional_and_not_a_feed_property(self):
        """功能　验证缺失电流按参考混合处理。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        row = deepcopy(self.rows[0])
        self.assertIn("nano_current_a", _case(row))
        self.assertNotIn("nano_current_a", _case(row, feed_only=True))
        row["operation"].pop("nano_current_a")
        report = calibrate([row])
        self.assertEqual(report["training"]["predictions"][0]["mixing_source"], "reference")
        self.assertIsNone(compare_ffa([row])["summary"]["all"]["cstr"]["s14_ffa_pct"]["mae"])

    def test_candidate_matches_cstr_training_only(self):
        """功能　核对训练组候选参数与留出缺测数。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        report = calibrate(self.rows)
        self.assertEqual(set(report["parameters"]), set(CANDIDATE))
        for key, value in report["parameters"].items():
            self.assertAlmostEqual(CANDIDATE[key], value, places=9)
        self.assertEqual(sum(r["mixing_source"] == "reference"
                             for r in report["holdout"]["predictions"]), 13)

    def test_missing_holdout_soap_is_not_a_zero_measurement(self):
        """功能　确保残皂缺测不会计为实测零值。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        aug = deepcopy(next(r for r in self.rows if r["date"] == "2026-08-03 08:00"))
        aug["observed"]["s25_soap_ppm"] = None
        result = calibrate([self.rows[0], aug])
        self.assertIsNone(result["holdout"]["original"]["s25_soap_ppm"]["mae"])
        self.assertEqual(result["diagnostics"]["soap_comparison_n"], 0)
        self.assertEqual(result["holdout"]["original"]["s25_ffa_pct"]["n"], 1)

    def test_infeasible_or_duplicate_data(self):
        """功能　验证无解或重复窗口会被拒绝。
        输入　历史验证窗口与构造的对照行。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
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
