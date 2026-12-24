"""独立核对平均磷脂、投酸反算、平推流沿程积分与上下游连接。"""

import unittest

from neutralization import simulate
from neutralization.公共.组分与物性 import M
from neutralization.工序02_磷酸反应.平推流 import extent_mmol_kg
from neutralization.分析.敏感性 import acid_dose_response
from tests.cases import example


def integrate(n, a, rate, minutes):
    """功能　通过四阶数值积分独立复核平推流解析解。
    输入　n 和 a 为初始浓度 mmol/kg，rate 为表观系数，minutes 为积分时间。
    输出　返回数值积分得到的共同反应量 mmol/kg。
    """
    step = minutes / 2000
    x = 0.0

    def increment(v):
        """功能　评估数值积分当前步的反应增量。
        输入　v 为当前累计反应量，读取外层步长、速率和初始浓度。
        输出　返回该步反应增量 mmol/kg。
        """
        return step * rate * (n - v) * (a - v)

    for _ in range(2000):
        d1 = increment(x)
        d2 = increment(x + d1 / 2)
        d3 = increment(x + d2 / 2)
        d4 = increment(x + d3)
        x += (d1 + 2*d2 + 2*d3 + d4) / 6
    return x


class AcidTest(unittest.TestCase):
    def setUp(self):
        """功能　建立当前测试独立使用的样本。
        输入　self 为本次测试实例。
        输出　将本项所需的工况或临时路径保存到实例，无返回值。
        """
        self.case = example("replay")

    def test_average_and_estimate(self):
        """功能　核对平均磷脂折算和实投反算。
        输入　实投主例与酸反应边界工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(self.case)
        feed = result["feed"]
        oil = self.case["feed_t_h"] * 1000
        n = self.case["acid_solution_kg_h"] * 0.55 / 98
        self.assertAlmostEqual(feed["nhp_kmol_h"], n)
        self.assertAlmostEqual(feed["nhp_p_ppm"], n * 30.974 / oil * 1e6)
        self.assertAlmostEqual(feed["nhp_p_ppm"] + feed["hp_p_ppm"], 145)
        self.assertAlmostEqual(feed["pl_equiv_pct"], 0.381495)
        self.assertAlmostEqual(feed["nhp_equiv_kg_h"] + feed["hp_equiv_kg_h"], oil*145e-6*26.31)
        self.assertAlmostEqual(result["streams"]["S1"]["mass_kg_h"], oil)
        self.assertAlmostEqual(result["streams"]["S1"]["phosphorus_ppm"], 145)
        self.assertEqual(result["acid"]["pfr"]["acid_time_min"], 60)
        self.assertAlmostEqual(result["acid"]["conversion"], 0.923107352)

    def test_integral(self):
        """功能　比较平推流解析解与独立积分。
        输入　实投主例与酸反应边界工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        for n, a in [(1, 0.2), (2.2, 2.2), (2.2, 2.2+1e-12), (1.2, 4), (4, 1.2)]:
            with self.subTest(n=n, a=a):
                result = extent_mmol_kg(n, a, 0.09, 60)
                self.assertAlmostEqual(result, integrate(n, a, 0.09, 60), places=10)
                self.assertTrue(0 <= result <= min(n, a))

    def test_freeze_feed_and_vary_acid(self):
        """功能　验证固定进料后增加投酸的响应。
        输入　实投主例与酸反应边界工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        n = simulate(self.case)["feed"]["nhp_p_ppm"]
        base = dict(self.case, nhp_p_ppm=n)
        previous = -1
        for factor in (0, 0.8, 1, 1.2, 2):
            result = simulate(dict(base, acid_solution_kg_h=self.case["acid_solution_kg_h"]*factor))
            feed, acid = result["feed"], result["acid"]
            self.assertEqual(feed["nhp_p_ppm"], n)
            self.assertGreater(acid["conversion"], previous)
            previous = acid["conversion"]
            self.assertAlmostEqual(acid["extent_kmol_h"] + acid["remaining_nhp_kmol_h"], feed["nhp_kmol_h"])
            self.assertAlmostEqual(acid["extent_kmol_h"] + acid["free_acid_kmol_h"],
                                   acid["pure_acid_kg_h"] / M["A"])
            self.assertAlmostEqual(result["lye"]["demand_kg_h"]["phosphoric"],
                                   2 * M["B"] * acid["free_acid_kmol_h"])
            self.assertAlmostEqual(result["balance"]["relative_error_pct"], 0)

    def test_scan_is_independent_of_dose_estimate(self):
        """功能　验证扫描只在基准点估计进料。
        输入　实投主例与酸反应边界工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        raw = simulate(self.case)
        self.assertIsNone(raw["acid"]["actual_excess_pct"])
        before = self.case.copy()
        low, mid, high = acid_dose_response(self.case)
        self.assertEqual(self.case, before)
        self.assertEqual(low["nhp_p_ppm"], high["nhp_p_ppm"])
        self.assertAlmostEqual(mid["conversion"], raw["acid"]["conversion"])
        self.assertLess(low["conversion"], mid["conversion"])
        self.assertGreater(high["conversion"], mid["conversion"])

    def test_reference_and_zero_limits(self):
        """功能　核对零反应极限和互斥参数。
        输入　实投主例与酸反应边界工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        for key in ("acid_time_min", "acid_k", "acid_solution_kg_h"):
            result = simulate(dict(self.case, **{key: 0}))
            self.assertEqual(result["acid"]["conversion"], 0)
        self.assertIsNone(simulate(dict(self.case, nhp_p_ppm=0))["acid"]["conversion"])
        for change in (dict(nhp_p_ppm=146), dict(nhp_p_ppm=50, nhp_fraction=0.4),
                       dict(acid_k=-1), dict(acid_k=1, acid_conversion=0.95), dict(acid_conversion=1)):
            with self.assertRaises(ValueError):
                simulate(dict(self.case, **change))
        self.assertAlmostEqual(extent_mmol_kg(1, 1, 0.2, 45), 0.9)

    def test_missing_dose_and_cap(self):
        """功能　检查缺测回退与非水化磷脂上限。
        输入　实投主例与酸反应边界工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        case = example("feed")
        result = simulate(case)
        self.assertAlmostEqual(result["acid"]["pure_acid_kg_h"], case["feed_t_h"]*1000*145e-6*1.7)
        self.assertAlmostEqual(result["feed"]["nhp_fraction"], 1.7*30.974/98)
        high = simulate(dict(self.case, acid_solution_kg_h=40))
        self.assertEqual(high["feed"]["nhp_p_ppm"], 145)
        self.assertGreater(high["feed"]["inferred_p_ppm"], 145)
        self.assertTrue(any("封顶" in warning for warning in high["warnings"]))
