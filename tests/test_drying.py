"""真空干燥的现场算例回归、分支和热量边界。仅依赖标准库。"""

import json
import unittest

from neutralization.工艺流程 import simulate


CASE = dict(feed_t_h=33.108177534490814, ffa_pct=0.86, phosphorus_ppm=145,
            moisture_pct=0.14, impurities_pct=0.08)


class DryingTests(unittest.TestCase):
    def test_stage5_reference(self):
        """功能　核对主例的干燥温度和热耗。
        输入　干燥测试工况与对应的水分或热量条件。
        输出　通过时无返回值，失败时由测试框架报告断言差异。

        式 5-32 至 5-37。回归联立副皂化升级后的计算值，罐温测点仅用于核对。
        """
        result = simulate(dict(
            CASE, acid_solution_kg_h=13.249494361815357,
            lye_stock_kg_h=145.99089624239133, dilution_water_kg_h=346.08763986031215,
            wash_water_kg_h=1815.2333333333333, separator_temp_c=84.95126,
            wash_temp_c=86.91917, preheat_temp_c=94.99199, dryer_observed_temp_c=91.84168))
        d = result["drying"]
        expected = dict(evaporation_kg_h=78.368042, outlet_temp_c=92.243564,
                        preheat_kw=146.067636, evaporation_kw=49.729353,
                        observed_net_kw=-7.235018, steam_kg_h=273.91962)
        for key, value in expected.items():
            self.assertAlmostEqual(d[key], value, delta=1e-5, msg=key)
        self.assertAlmostEqual(d["energy_residual_kw"], 0, places=9)
        self.assertAlmostEqual(result["streams"]["S25"]["mass_kg_h"], 32387.475868, places=5)
        json.dumps(d, allow_nan=False)

    def test_target_and_dry_matter(self):
        """功能　验证目标水分与干物质守恒。
        输入　干燥测试工况与对应的水分或热量条件。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(dict(CASE, product_moisture_target_pct=0.025))
        streams = result["streams"]
        self.assertAlmostEqual(streams["S25"]["moisture_pct"], 0.025)
        incoming, hot, out, vapor = [streams[k]["components_kg_h"]
                                     for k in ("S19", "S24", "S25", "S26")]
        self.assertEqual(incoming, hot)
        for key in hot:
            if key != "W":
                self.assertEqual(out[key], hot[key])
                self.assertEqual(vapor[key], 0)
        self.assertAlmostEqual(hot["W"], out["W"] + vapor["W"])
        self.assertAlmostEqual(result["drying"]["evaporation_fraction"], vapor["W"] / hot["W"])

    def test_target_does_not_add_water(self):
        """功能　检查干燥器不会为达到目标而补水。
        输入　干燥测试工况与对应的水分或热量条件。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(dict(CASE, product_moisture_target_pct=3))
        self.assertEqual(result["drying"]["evaporation_kg_h"], 0)
        self.assertLess(result["streams"]["S25"]["moisture_pct"], 3)
        self.assertAlmostEqual(result["drying"]["outlet_temp_c"], 95)

    def test_no_inlet_water(self):
        """功能　核对零水分入口时的蒸发量。
        输入　干燥测试工况与对应的水分或热量条件。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(dict(CASE, wash_water_carry=0, product_moisture_target_pct=0))
        self.assertIsNone(result["drying"]["evaporation_fraction"])
        self.assertEqual(result["drying"]["evaporation_kw"], 0)
        self.assertEqual(result["streams"]["S26"]["mass_kg_h"], 0)
        self.assertEqual(result["streams"]["S25"]["moisture_pct"], 0)

    def test_measured_temperature_is_diagnostic(self):
        """功能　验证实测温度仅参与核对。
        输入　干燥测试工况与对应的水分或热量条件。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        base = simulate(CASE)["drying"]
        self.assertIsNone(base["observed_net_kw"])
        d = simulate(dict(CASE, dryer_observed_temp_c=base["outlet_temp_c"],
                          dryer_heat_kw=8, dryer_loss_kw=3))["drying"]
        self.assertGreater(d["outlet_temp_c"], base["outlet_temp_c"])
        self.assertAlmostEqual(d["dryer_net_kw"], 5)
        self.assertAlmostEqual(d["energy_residual_kw"], 0)
        self.assertAlmostEqual(d["observed_net_kw"], 0)
        self.assertAlmostEqual(d["observed_residual_kw"], -5)
        self.assertEqual(d["steam_kg_h"], base["steam_kg_h"])
        self.assertAlmostEqual(d["total_steam_equivalent_kg_h"] - d["steam_kg_h"],
                               8 * 3600 / (0.9 * 2133))

    def test_recovery_limited_to_preheater(self):
        """功能　检查回收热只抵扣预热需求。
        输入　干燥测试工况与对应的水分或热量条件。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        d = simulate(dict(CASE, recovered_heat_kw=500))["drying"]
        self.assertEqual(d["recovered_heat_used_kw"], d["preheat_kw"])
        self.assertEqual(d["steam_kg_h"], 0)
        self.assertGreater(d["evaporation_kw"], 0)

    def test_infeasible_heat_balance(self):
        """功能　验证不可行热平衡被拒绝。
        输入　干燥测试工况与对应的水分或热量条件。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        with self.assertRaisesRegex(ValueError, "干燥能量不可行"):
            simulate(dict(CASE, dryer_loss_kw=2000))


if __name__ == "__main__":
    unittest.main()
