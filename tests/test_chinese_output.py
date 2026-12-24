"""核对展示口径、参考工况和运行工况的独立性。"""

import re
import unittest

from neutralization import simulate
from neutralization.接口.中文字段 import chinese, STREAMS, COMPONENTS
from neutralization.公共.参数校验 import FIELDS
from neutralization.接口.计算报告 import render_report
from tests.cases import example


class OutputTests(unittest.TestCase):
    def setUp(self):
        """功能　建立当前测试独立使用的样本。
        输入　self 为本次测试实例。
        输出　将本项所需的工况或临时路径保存到实例，无返回值。
        """
        self.case = example("replay")

    def test_all_streams_preserve_components_and_units(self):
        """功能　核对全部物流组成、数值和中文单位。
        输入　主例结果及指定的参数变化。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        raw = simulate(self.case)
        result = chinese(raw)
        self.assertEqual(len(result["各股物流"]), 29)
        self.assertEqual(len(set(STREAMS.values())), 29)
        for tag, text in STREAMS.items():
            src = raw["streams"][tag]
            out = result["各股物流"][text]
            self.assertEqual(src["mass_kg_h"], out["质量流量（kg/h）"])
            for code, mass in src["components_kg_h"].items():
                self.assertEqual(mass, out["组分流量（kg/h）"][COMPONENTS[code]])
        self.assertEqual(result["碱炼反应"]["实际中和转化率（分率）"], raw["reaction"]["ffa_conversion"])
        self.assertIn("参考中和转化率（分率）", result["完整输入及默认值"])
        self.assertEqual(result["物料衡算"]["元素与酰基摩尔流量差（kmol/h）"]["钙"],
                         raw["balance"]["element_residuals_kmol_h"]["Ca"])

    def test_reference_is_independent(self):
        """功能　验证本次投料不改变参考传质系数。
        输入　主例结果及指定的参数变化。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        a = simulate(self.case)["reaction"]
        b = simulate(dict(self.case, nano_current_a=95, dilution_water_kg_h=420))["reaction"]
        self.assertAlmostEqual(a["cstr"]["k_mix_ref_min"], 650.584156522, places=7)
        self.assertEqual(a["cstr"]["k_mix_ref_min"], b["cstr"]["k_mix_ref_min"])
        self.assertNotEqual(a["ffa_conversion"], b["ffa_conversion"])
        c = simulate(dict(self.case, ref_time_min=10))["reaction"]["cstr"]
        self.assertAlmostEqual(2*c["k_mix_ref_min"], a["cstr"]["k_mix_ref_min"])
        with self.assertRaises(ValueError):
            simulate(dict(self.case, ref_base_kmol_h=0.01))

    def test_explicit_transfer_bypasses_reference(self):
        """功能　检查直接指定传质系数时跳过参考反算。
        输入　主例结果及指定的参数变化。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        r = simulate(dict(self.case, ref_base_kmol_h=0.01, ffa_k_mix_ref_min=470))
        self.assertEqual(r["reaction"]["cstr"]["k_mix_ref_min"], 470)
        html = render_report(r, True)
        self.assertIn("跳过参考转化率反算", html)
        self.assertNotIn("97.00%", html)

    def test_output_labels_and_empty_streams(self):
        """功能　检查中文展示及零流量标签。
        输入　主例结果及指定的参数变化。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        for case in [self.case, dict(self.case, ffa_pct=0)]:
            html = render_report(simulate(case), True)
            for word in ("预热脱胶油", "磷酸溶液", "供碱因子", "中性油皂化", "按电流和处理量估计"):
                self.assertIn(word, html)
            self.assertNotRegex(html, r"\bS\d+|[a-z]+_[a-z]+|True|False|None")
        data = chinese({k: dict(v._asdict()) for k, v in FIELDS.items()}, "fields")
        self.assertEqual(len(data), len(FIELDS))
        self.assertTrue(all(re.search(r"[\u4e00-\u9fff]", k) for k in data))


if __name__ == "__main__":
    unittest.main()
