"""独立复核单罐 FFA 中和的方程、投料和混合条件。"""

import json
import unittest
from math import sqrt
from tests.cases import example

from neutralization import simulate
from neutralization.公共.组分与物性 import M


class FfaCstrTest(unittest.TestCase):
    def setUp(self):
        """功能　建立当前测试独立使用的样本。
        输入　self 为本次测试实例。
        输出　将本项所需的工况或临时路径保存到实例，无返回值。
        """
        self.case = example("replay")
        self.case.pop("nano_current_a", None)

    def test_independent_quadratic_and_single_naoh_debit(self):
        """功能　用独立二次方程核对转化率和单次扣碱。
        输入　单罐实投基准与本项设置的扰动。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        # 交叉相乘后得到二次方程，取较小的物理解，独立复核迭代结果。
        for stock in (120, 146, 165):
            with self.subTest(stock=stock):
                r = simulate(dict(self.case, lye_stock_kg_h=stock, mixing_factor=0.9,
                                  ffa_k_mix_ref_min=3000, reaction_time_min=4))
                rx = r["reaction"]
                c = rx["cstr"]
                f = r["streams"]["S11"]["components_kg_h"]["HA"] / M["HA"]
                b = rx["remaining_naoh_kmol_h"]["phosphatidic"]
                q = r["lye"]["solution_kg_h"] / r["inputs"]["lye_density_kg_m3"]
                oil = r["streams"]["S6"]["mass_kg_h"] / r["inputs"]["oil_density_kg_m3"]
                d = 3000 * 4 * (q / oil) * 0.9
                self.assertAlmostEqual(c["da_max"], d)
                kb = r["inputs"]["ffa_kb_kmol_m3"]
                linear = d * (b + f) + b + kb * q
                disc = linear ** 2 - 4 * (d + 1) * f * d * b
                x = 2 * d * b / (linear + sqrt(disc))
                cb = (b - f * x) / q
                self.assertAlmostEqual(c["ffa_in_kmol_h"], f)
                self.assertAlmostEqual(c["available_naoh_kmol_h"], b)
                self.assertAlmostEqual(c["lye_m3_h"], q)
                self.assertAlmostEqual(rx["ffa_conversion"], x, places=10)
                self.assertAlmostEqual(rx["extents_kmol_h"]["ffa"], f * x)
                self.assertAlmostEqual(rx["remaining_naoh_kmol_h"]["ffa"], b - f * x)
                self.assertAlmostEqual(c["effective_naoh_kmol_m3"], cb)
                self.assertAlmostEqual(c["base_factor"], cb / (kb + cb))
                self.assertLessEqual(rx["extents_kmol_h"]["ffa"], min(f, b))
                self.assertLess(r["balance"]["relative_error_pct"], 1e-9)

    def test_water_and_dose_are_distinct(self):
        """功能　区分稀释水和投碱量的影响。
        输入　单罐实投基准与本项设置的扰动。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        ref = simulate(self.case)
        dilute = simulate(dict(self.case, dilution_water_kg_h=438))
        a, b = ref["reaction"]["cstr"], dilute["reaction"]["cstr"]
        self.assertEqual(ref["lye"]["pure_naoh_kg_h"], dilute["lye"]["pure_naoh_kg_h"])
        self.assertLess(dilute["lye"]["working_pct"], ref["lye"]["working_pct"])
        self.assertGreater(b["lye_m3_h"], a["lye_m3_h"])
        self.assertLess(b["base_factor"], a["base_factor"])
        self.assertAlmostEqual(b["da_max"] / a["da_max"], b["lye_m3_h"] / a["lye_m3_h"])
        self.assertGreater(dilute["reaction"]["ffa_conversion"], ref["reaction"]["ffa_conversion"])
        # 保持配碱浓度不变，仅减少供碱总量。
        low = simulate(dict(self.case, lye_stock_kg_h=self.case["lye_stock_kg_h"] * 0.8,
                            dilution_water_kg_h=self.case["dilution_water_kg_h"] * 0.8))
        self.assertAlmostEqual(low["lye"]["working_pct"], ref["lye"]["working_pct"])
        self.assertLess(low["reaction"]["ffa_conversion"], ref["reaction"]["ffa_conversion"])

    def test_mixing_sources_and_load(self):
        """功能　核对混合来源及处理量修正。
        输入　单罐实投基准与本项设置的扰动。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        ref = simulate(self.case)["reaction"]
        self.assertEqual(ref["cstr"]["mixing_source"], "reference")
        self.assertEqual(ref["cstr"]["mixing_factor"], 1)
        current = simulate(dict(self.case, nano_current_a=100))["reaction"]
        g = current["cstr"]["mixing_factor"]
        direct = simulate(dict(self.case, mixing_factor=g))["reaction"]
        self.assertEqual(current["cstr"]["mixing_source"], "current_proxy")
        self.assertEqual(direct["cstr"]["mixing_source"], "specified")
        self.assertAlmostEqual(direct["ffa_conversion"], current["ffa_conversion"])
        stronger = simulate(dict(self.case, nano_current_a=130))["reaction"]
        self.assertAlmostEqual(stronger["cstr"]["mixing_factor"] / g, 1.3 ** 0.30)
        self.assertGreater(stronger["ffa_conversion"], current["ffa_conversion"])
        loaded = simulate(dict(self.case, nano_current_a=100, feed_t_h=38))["reaction"]
        self.assertLess(loaded["cstr"]["mixing_factor"], g)

    def test_reference_transfer_stays_fixed_when_kb_changes(self):
        """功能　检查改变供碱参数时参考传质系数保持固定。
        输入　单罐实投基准与本项设置的扰动。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        ref = simulate(self.case)["reaction"]
        alt = simulate(dict(self.case, ffa_kb_kmol_m3=0.1))["reaction"]
        self.assertAlmostEqual(ref["ffa_conversion"], 0.97)
        self.assertEqual(alt["cstr"]["k_mix_ref_min"], ref["cstr"]["k_mix_ref_min"])
        self.assertLess(alt["ffa_conversion"], ref["ffa_conversion"])

    def test_zero_limits(self):
        """功能　检查零时间、零碱、零酸度边界。
        输入　单罐实投基准与本项设置的扰动。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        for change in (dict(reaction_time_min=0), dict(lye_stock_kg_h=0),
                       dict(lye_stock_kg_h=0, dilution_water_kg_h=0), dict(ffa_pct=0)):
            with self.subTest(change=change):
                result = simulate(dict(self.case, **change))
                rx = result["reaction"]
                self.assertEqual(rx["extents_kmol_h"]["ffa"], 0)
                self.assertEqual(rx["ffa_conversion"], None if "ffa_pct" in change else 0)
                json.dumps(result, allow_nan=False)

    def test_invalid_mixing_and_kinetics(self):
        """功能　检查混合参数互斥及动力学边界。
        输入　单罐实投基准与本项设置的扰动。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        for change in (dict(nano_current_a=100, mixing_factor=1), dict(nano_current_a=0),
                       dict(nano_current_a=-999.9), dict(mixing_factor=0),
                       dict(ffa_kb_kmol_m3=0), dict(ffa_model="unknown"),
                       dict(ffa_k_mix_ref_min=3000, ffa_conversion=0.96)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                simulate(dict(self.case, **change))

    def test_legacy_comparison_at_fixed_time(self):
        """功能　对比固定接触时间下两种中和模型。
        输入　单罐实投基准与本项设置的扰动。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        diluted = dict(self.case, dilution_water_kg_h=438)
        old = simulate(dict(diluted, ffa_model="legacy"))
        new = simulate(diluted)
        self.assertAlmostEqual(old["reaction"]["ffa_conversion"], 0.97)
        self.assertNotAlmostEqual(new["reaction"]["ffa_conversion"], 0.97)


if __name__ == "__main__":
    unittest.main()
