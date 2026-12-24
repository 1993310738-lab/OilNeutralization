"""复核真实窗口、极限工况、单位换算、误输入及守恒。"""

import json
import random
import unittest

from neutralization import simulate
from neutralization.核算.得率与单耗 import empirical_loss
from neutralization.公共.组分与物性 import M
from neutralization.分析.敏感性 import sensitivity
from neutralization.分析.工况预测 import evaluate_plan

from tests.cases import example


class ModelTest(unittest.TestCase):
    def setUp(self):
        """功能　建立当前测试独立使用的样本。
        输入　self 为本次测试实例。
        输出　将本项所需的工况或临时路径保存到实例，无返回值。
        """
        self.feed = example("feed")
        self.replay = example("replay")

    def test_stage5_replay(self):
        """功能　复核实投全流程的产量和质量指标。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(self.replay)
        self.assertAlmostEqual(result["summary"]["yield_pct"], 97.82319137, places=6)
        self.assertAlmostEqual(result["summary"]["product_kg_h"], 32387.47587, places=4)
        self.assertAlmostEqual(result["lye"]["theoretical_kg_h"], 43.639959, places=5)
        self.assertAlmostEqual(result["reaction"]["tag_loss_kg_h"], 4.180960, places=5)
        self.assertAlmostEqual(result["streams"]["S14"]["soap_ppm"], 281.54339, places=3)
        self.assertAlmostEqual(result["streams"]["S15"]["mass_kg_h"], 1203.58940, places=3)
        self.assertAlmostEqual(result["streams"]["S25"]["phosphorus_ppm"], 2.937837, places=4)
        self.assertAlmostEqual(result["streams"]["S25"]["soap_ppm"], 26.347603, places=4)
        self.assertAlmostEqual(result["summary"]["empirical_loss_pct"], 2.306957, places=5)
        self.assertAlmostEqual(result["balance"]["input_kg_h"], 35478.401165, places=5)
        self.assertEqual(len(result["streams"]), 29)
        self.assertAlmostEqual(result["streams"]["S23"]["mass_kg_h"], 1808.96785, places=4)
        json.dumps(result, allow_nan=False)

    def test_feed_only_and_independent_state(self):
        """功能　检查配方预测及相邻求解互不影响。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(self.feed)
        old = simulate(dict(self.feed, ffa_model="legacy"))
        self.assertAlmostEqual(old["summary"]["yield_pct"], 97.83296506, places=6)
        self.assertAlmostEqual(old["streams"]["S25"]["soap_ppm"], 21.286069, places=5)
        self.assertAlmostEqual(result["summary"]["yield_pct"], 97.83574119, places=6)
        self.assertAlmostEqual(result["streams"]["S25"]["soap_ppm"], 21.404222, places=5)
        result["streams"]["S1"]["components_kg_h"]["W"] = 0
        self.assertGreater(result["streams"]["S2"]["components_kg_h"]["W"], 0)
        self.assertEqual(self.feed, example("feed"))
        self.assertEqual(simulate(self.feed), simulate(self.feed))

    def test_acid_value_and_ppm(self):
        """功能　核对酸价与百万分浓度换算。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        case = dict(self.feed, acid_value=1.81, other_acid_value=0.10)
        del case["ffa_pct"]
        feed = simulate(case)["streams"]["S1"]
        self.assertAlmostEqual(feed["ffa_pct"], 1.71 * 282.468 / 561.05)
        self.assertAlmostEqual(feed["phosphorus_ppm"], 145)
        self.assertAlmostEqual(feed["ffa_av_mg_koh_g"], 1.71)
        self.assertAlmostEqual(simulate(dict(self.feed, acid_value=1.71))["inputs"]["ffa_pct"], 0.86)

    def test_metal_substitution_and_acid_limit(self):
        """功能　验证钙镁分摊及有限磷酸守恒。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(dict(self.feed, calcium_fraction=0.25, nhp_p_ppm=70, acid_solution_kg_h=2))
        self.assertLess(result["acid"]["extent_kmol_h"], 1.1 / M["A"])
        acid = result["streams"]["S5"]["components_kg_h"]
        self.assertAlmostEqual(acid["Ca"] / M["Ca"] * 3, acid["Mg"] / M["Mg"])
        self.assertAlmostEqual(acid["A"] + result["acid"]["extent_kmol_h"] * M["A"], 1.1)
        self.assertAlmostEqual(result["balance"]["element_residuals_kmol_h"]["Mg"], 0)

    def test_no_acid_no_base_no_soap(self):
        """功能　核对无酸无碱时的产皂量。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        r = simulate(dict(self.feed, ffa_pct=0, phosphorus_ppm=0, excess_naoh_pct=0))
        self.assertIsNone(r["lye"]["working_pct"])
        self.assertEqual(r["reaction"]["soap_kg_h"], 0)
        self.assertIsNone(r["wash"]["apparent_soap_efficiency"])
        self.assertIsNone(r["streams"]["S3"]["soap_ppm"])

    def test_no_lye_or_acidulation(self):
        """功能　检查无碱或无酸化能力的边界。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(dict(self.replay, lye_stock_kg_h=0, dilution_water_kg_h=0,
                               citric_solution_kg_h=0))
        self.assertTrue(result["reaction"]["ffa_limited"])
        self.assertEqual(result["reaction"]["soap_kg_h"], 0)
        self.assertEqual(result["wash"]["soap_to_acid_kmol_h"], 0)
        self.assertGreater(result["streams"]["S25"]["ffa_pct"], 0.8)

    def test_premixed_lye(self):
        """功能　比对预配碱与在线配碱路径。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        r = simulate(self.replay)
        case = dict(self.replay, lye_stock_kg_h=0, dilution_water_kg_h=0,
                    premix_kg_h=r["lye"]["solution_kg_h"], premix_pct=r["lye"]["working_pct"])
        self.assertAlmostEqual(simulate(case)["summary"]["product_kg_h"],
                               r["summary"]["product_kg_h"])

    def test_three_foots_modes(self):
        """功能　验证三种皂脚含油口径。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        dry = simulate(self.replay)
        wet = simulate(dict(self.replay, foots_basis="wet", foots_oil_pct=39.64))
        self.assertAlmostEqual(wet["summary"]["yield_pct"], 96.84964, places=5)
        self.assertAlmostEqual(wet["primary"]["oil_wet_pct"], 39.64)
        self.assertAlmostEqual(dry["primary"]["oil_dry_pct"], 39.64)
        fixed = simulate(dict(self.replay, foots_basis="entrainment", foots_oil_pct=0.5))
        oils = fixed["streams"]["S13"]["components_kg_h"]
        total_oil = sum(oils[j] for j in ("TAG", "DAG", "MAG"))
        self.assertAlmostEqual(fixed["primary"]["oil_kg_h"], 0.005 * total_oil)

    def test_citric_stoichiometry(self):
        """功能　核对柠檬酸当量及再生游离脂肪酸。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        r = simulate(self.replay)
        inlet = r["streams"]["S14"]["components_kg_h"]
        outlet = r["streams"]["S18"]["components_kg_h"]
        acid = r["wash"]["soap_to_acid_kmol_h"]
        self.assertAlmostEqual((inlet["NaA"] - outlet["NaA"]) / M["NaA"], acid)
        self.assertAlmostEqual((outlet["HA"] - inlet["HA"]) / M["HA"], acid)
        self.assertAlmostEqual(r["wash"]["acid_capacity_kmol_eq_h"], r["wash"]["acid_used_kmol_eq_h"])
        self.assertEqual(r["streams"]["S20"], r["streams"]["S23"])

    def test_reverse_foots_water(self):
        """功能　用皂脚水分反算一次离心分水。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        original = simulate(self.replay)
        moisture = original["streams"]["S15"]["moisture_pct"]
        result = simulate(dict(self.replay, foots_moisture_target_pct=moisture))
        self.assertAlmostEqual(result["summary"]["yield_pct"], original["summary"]["yield_pct"])
        with self.assertRaises(ValueError):
            simulate(dict(self.replay, foots_moisture_target_pct=85))

    def test_reverse_wash(self):
        """功能　核对洗后水分反推水相夹带。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        observed = simulate(self.feed)["streams"]["S19"]["moisture_pct"]
        r = simulate(dict(self.feed, wet_oil_target_pct=observed))
        self.assertAlmostEqual(r["wash"]["water_carry"], 0.05)
        self.assertAlmostEqual(r["balance"]["residual_kg_h"], 0)

    def test_zero_alkali_contact(self):
        """功能　核对零接触时间时的反应进度。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(dict(self.replay, reaction_time_min=0))
        self.assertEqual(result["streams"]["S11"]["components_kg_h"],
                         result["streams"]["S12"]["components_kg_h"])
        self.assertEqual(result["reaction"]["soap_kg_h"], 0)
        self.assertTrue(all(x == 0 for x in result["reaction"]["extents_kmol_h"].values()))
        self.assertTrue(result["warnings"])

    def test_capacity_warning(self):
        """功能　确认超出历史负荷时产生提示。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        result = simulate(dict(self.feed, feed_t_h=1))
        self.assertTrue(any("25–40" in w for w in result["warnings"]))

    def test_invalid_cases(self):
        """功能　检查不合理输入被拒绝。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        for change in [
            {"feed_t_h": 0}, {"ffa_pct": -1}, {"soap_efficiency": 97},
            {"working_pct": 35}, {"acid_value": 5}, {"moisture_pct": float("nan")},
            {"wrong_name": 1}, {"lye_stock_kg_h": 125}, {"feed_t_h": True},
            {"phosphorus_ppm": 100000}, {"wet_oil_target_pct": 90},
            {"foots_oil_pct": 99.99}, {"foots_basis": "wet"},
            {"wash_water_kg_h": 0, "wash_water_pct": 5},
            {"product_moisture_target_pct": 0.1, "evaporation_fraction": 0.8},
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                simulate(dict(self.feed, **change))

    def test_empirical_boundary(self):
        """功能　核对经验炼耗分段交点。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        self.assertAlmostEqual(empirical_loss(3.9), 0.30 + 1.25 * 3.9)
        self.assertAlmostEqual(empirical_loss(4), 5.4)

    def test_random_conservation(self):
        """功能　在随机工况下检查质量及元素守恒。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        rng = random.Random(2500)
        for _ in range(120):
            case = dict(self.feed, feed_t_h=rng.uniform(25, 40), ffa_pct=rng.uniform(0.1, 2.6),
                        phosphorus_ppm=rng.uniform(0, 250), calcium_fraction=rng.random(),
                        reaction_temp_c=rng.uniform(68, 83), excess_naoh_pct=rng.uniform(-0.01, 0.03),
                        soap_efficiency=rng.uniform(0.95, 0.995), citric_equivalents=3 * rng.random(),
                        primary_contact_kg_h=50 * rng.random(), wash_contact_kg_h=50 * rng.random(),
                        pl_bond_k=rng.uniform(0, 0.08), tag_bond_k=rng.uniform(0, 0.001))
            r = simulate(case)
            self.assertLess(r["balance"]["relative_error_pct"], 1e-9)
            self.assertLess(max(map(abs, r["balance"]["element_residuals_kmol_h"].values())), 1e-8)
            for st in r["streams"].values():
                self.assertGreaterEqual(min(st["components_kg_h"].values()), -1e-10)
            self.assertAlmostEqual(r["summary"]["loss_pct"] + r["summary"]["yield_pct"], 100)


class SensitivityTest(unittest.TestCase):
    def test_dosing_modes_have_same_center(self):
        """功能　检查配方与实投扫描的中心一致性。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        scan = sensitivity(example("replay"))
        for curve in list(scan["scans"].values()) + [scan["fixed_dose_ffa"]]:
            self.assertEqual(len(curve["points"]), 5)
            for name, value in scan["baseline"].items():
                self.assertAlmostEqual(curve["points"][2]["outputs"][name], value)
        self.assertGreater(scan["scans"]["ffa_pct"]["local_slope"]["soap_ppm"], 0)
        self.assertLess(scan["fixed_dose_ffa"]["local_slope"]["soap_ppm"], 0)
        old = sensitivity(dict(example("replay"), ffa_model="legacy"))
        self.assertAlmostEqual(old["fixed_dose_ffa"]["points"][4]["outputs"]["soap_ppm"],
                               20.784257, places=4)
        self.assertAlmostEqual(scan["fixed_dose_ffa"]["points"][4]["outputs"]["soap_ppm"],
                               21.832213, places=4)
        self.assertGreater(scan["scans"]["mixing_factor"]["local_slope"]["ffa_conversion"], 0)
        self.assertLess(scan["scans"]["working_pct"]["local_slope"]["ffa_conversion"], 0)

    def test_candidate_changes_wash_limit(self):
        """功能　检查候选参数改变水洗限制因素。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        for case, expected in [("replay", "acid"), ("candidate", "soap")]:
            scan = sensitivity(example(case))
            self.assertEqual(scan["scans"]["ffa_pct"]["points"][2]["acidulation_limiter"], expected)

    def test_steady_plan_independent_points(self):
        """功能　确认候选计划各点独立求解。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        base = example("feed")
        plan = [{"d": {"ffa_pct": 1.2}, "u": {"working_pct": 8.5}}, {}]
        y = evaluate_plan(base, plan)
        self.assertAlmostEqual(y[1]["y"]["soap_ppm"], simulate(base)["streams"]["S25"]["soap_ppm"])
        self.assertNotEqual(y[0]["y"]["pure_naoh_kg_h"], y[1]["y"]["pure_naoh_kg_h"])
        with self.assertRaises(ValueError):
            evaluate_plan(base, [{"u": {"soap_efficiency": 0.99}}])
        with self.assertRaises(ValueError):
            evaluate_plan(example("replay"), plan)

    def test_analytical_limits_match_forward_solver(self):
        """功能　将计量交点与正向模拟分支比较。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        case = example("replay")
        limits = sensitivity(case)["limits"]
        x = limits["fixed_dose_ffa_limit_pct"]
        old = sensitivity(dict(case, ffa_model="legacy"))
        self.assertAlmostEqual(old["limits"]["fixed_dose_ffa_limit_pct"], 0.96192436, places=7)
        self.assertAlmostEqual(x, 0.95726615, places=7)
        self.assertFalse(simulate(dict(case, ffa_pct=x - 0.0001))["reaction"]["ffa_limited"])
        self.assertTrue(simulate(dict(case, ffa_pct=x + 0.0001))["reaction"]["ffa_limited"])
        threshold = limits["soap_efficiency_switch"]
        self.assertAlmostEqual(threshold, 0.97374679, places=7)
        for sign in (-1, 1):
            r = simulate(dict(case, soap_efficiency=threshold + sign * 0.0001))
            wash = r["wash"]
            remaining = wash["acid_capacity_kmol_eq_h"] - wash["acid_used_kmol_eq_h"]
            self.assertEqual(remaining > 1e-9, sign > 0)

    def test_bounds(self):
        """功能　验证不合理扫描半幅被拒绝。
        输入　项目回归样本或本项构造的工况。
        输出　通过时无返回值，失败时由测试框架报告断言差异。
        """
        with self.assertRaises(ValueError):
            sensitivity(example("feed"), {"soap_efficiency": 0.1})
