"""核对展示口径、参考工况和运行工况的独立性。"""

import io
import re
import unittest
from contextlib import redirect_stdout

from neutralization import simulate
from neutralization.display import chinese, STREAMS, COMPONENTS, show_reaction
from neutralization.parameters import FIELDS
from read_model import read_json, trace_case, compare


class OutputTests(unittest.TestCase):
    def setUp(self):
        self.case = read_json("examples/replay.json")

    def test_all_streams_preserve_components_and_units(self):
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
        r = simulate(dict(self.case, ref_base_kmol_h=0.01, ffa_k_mix_ref_min=470))
        self.assertEqual(r["reaction"]["cstr"]["k_mix_ref_min"], 470)
        out = io.StringIO()
        with redirect_stdout(out):
            show_reaction(r)
        self.assertIn("跳过", out.getvalue())
        self.assertNotIn("97.00%", out.getvalue())

    def test_output_labels_and_empty_streams(self):
        out = io.StringIO()
        with redirect_stdout(out):
            trace_case(simulate(self.case))
            compare(self.case)
            trace_case(simulate(dict(self.case, ffa_pct=0)))
        value = out.getvalue()
        for word in ("预热脱胶油", "磷酸溶液", "供碱因子", "中性油皂化", "按电流和处理量估计"):
            self.assertIn(word, value)
        self.assertNotRegex(value, r"\bS\d+|[a-z]+_[a-z]+|True|False|None")
        data = chinese({k: dict(v._asdict()) for k, v in FIELDS.items()}, "fields")
        self.assertEqual(len(data), len(FIELDS))
        self.assertTrue(all(re.search(r"[\u4e00-\u9fff]", k) for k in data))


if __name__ == "__main__":
    unittest.main()
