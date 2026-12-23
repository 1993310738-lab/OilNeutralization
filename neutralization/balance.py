"""步骤 16–17。守恒审计独立于单元算法，经验上限不参与机理求解。"""

from math import fsum, isfinite

from .chemistry import ATOMIC, M, add, amount, capacity, flow

INLETS = (1, 3, 7, 8, 10, 16, 17, 27, 28)
OUTLETS = (15, 23, 25, 26)

# (入口，出口，是否发生反应)。化学单元检查元素，物理单元还核对各组分。
UNITS = {
    "feed_heater": ((1,), (2,), False),
    "acid_mix": ((2, 3), (4,), False),
    "acid_reaction": ((4,), (5,), True),
    "conditioning": ((5,), (6,), False),
    "lye_mix": ((7, 8), (9,), False),
    "oil_lye_mix": ((6, 9, 10), (11,), False),
    "neutralization": ((11,), (12,), True),
    "separator_heater": ((12,), (13,), False),
    "separator": ((13, 27), (14, 15), False),
    "citric_wash": ((14, 16, 17), (18,), True),
    "wash_separator": ((18, 28), (19, 20), False),
    "wastewater": ((20, 29), (23,), False),
    "preheater": ((19,), (24,), False),
    "dryer": ((24,), (25, 26), False),
}


def _check(label, left, right):
    if not isfinite(right) or abs(left - right) > 1e-9 * max(1.0, abs(left)):
        raise ArithmeticError("{} 不闭合，入口 {}，出口 {}".format(label, left, right))
    return left - right


def _totals(s, indices):
    return add(*(s[j] for j in indices))


def audit(s, reaction):
    """式 3-86 至 3-91。先检查单元以定位错误，再独立检查总边界。"""
    for i, stream in s.items():
        for component, value in stream.items():
            if not isfinite(value) or value < -1e-9:
                raise ArithmeticError("S{} 组分 {} 出现无效流量 {}".format(i, component, value))
    elements = tuple(ATOMIC) + ("acyl",)  # 需要闭合的元素及脂肪酰基
    unit_errors = {}  # 各单元进出质量差，kg/h
    for name, (inputs, outputs, reactive) in UNITS.items():
        a, b = _totals(s, inputs), _totals(s, outputs)
        unit_errors[name] = _check(name, flow(a), flow(b))
        if reactive:
            for e in elements:
                _check(name + "." + e, amount(a, e), amount(b, e))
            _check(name + ".IM", a["IM"], b["IM"])
        else:
            for j in M:
                _check(name + "." + j, a[j], b[j])

    inc, out = _totals(s, INLETS), _totals(s, OUTLETS)
    mass_error = _check("总质量", flow(inc), flow(out))  # 全段质量差，kg/h
    # 元素及酰基的摩尔流量差，kmol/h
    element_errors = {e: _check(e, amount(inc, e), amount(out, e)) for e in elements}
    tag_error = _check("TAG 损失", s[1]["TAG"] - s[25]["TAG"],
                       reaction["tag_loss_kg_h"] + s[15]["TAG"] + s[23]["TAG"])
    _check("皂生成", fsum(reaction["soap_sources_kg_h"].values()), s[12]["NaA"])
    return {
        "input_kg_h": flow(inc), "output_kg_h": flow(out),
        "residual_kg_h": mass_error, "relative_error_pct": abs(mass_error) / flow(inc) * 100,
        "unit_residuals_kg_h": unit_errors, "element_residuals_kmol_h": element_errors,
        "tag_loss_residual_kg_h": tag_error,
    }


def empirical_loss(tl):
    """2020 年版二厂表的经验最大炼耗，单位 %。"""
    return 0.30 + 1.25 * tl if tl < 4 else 1.35 * tl


def summarize(s, streams, p, lye, drying):
    """模型按 S25 湿基计得率，另列中性油回收。沉淀差暂取零。"""
    feed, product = streams["S1"], streams["S25"]
    mass = feed["mass_kg_h"]  # 脱胶油湿基进料量，kg/h
    y = 100 * product["mass_kg_h"] / mass  # 中和油湿基得率，%
    # 按工厂经验口径折算的理论炼耗，%
    tl = (feed["ffa_pct"] - product["ffa_pct"]
          + 0.0025 * (feed["phosphorus_ppm"] - product["phosphorus_ppm"])
          + feed["moisture_pct"] - product["moisture_pct"]
          + feed["impurities_pct"] - product["impurities_pct"] + 0.30)
    # 式 3-94 的 CL02 历史中位数，用于指标交叉核对，不用于估参。
    ffa_reference = empirical_loss(feed["ffa_pct"] + 0.7907875)
    # 按每吨进料油统计的消耗与排放，kg/t
    per_tonne = {
        "phosphoric_acid": s[3]["A"], "naoh": lye["pure_naoh_kg_h"],
        "citric_acid": s[17]["C0"], "wash_water": flow(s[16]),
        "process_water": fsum(flow(s[i]) for i in (8, 16, 27, 28)),
        "wastewater": flow(s[23]), "steam_2516": drying["steam_kg_h"],
    }
    return {
        "product_kg_h": flow(s[25]), "yield_pct": y, "loss_pct": 100 - y,
        "tag_recovery_pct": 100 * s[25]["TAG"] / s[1]["TAG"],
        "foots_pct": 100 * flow(s[15]) / mass, "wastewater_pct": 100 * flow(s[23]) / mass,
        "foots_kg_h": flow(s[15]), "wastewater_kg_h": flow(s[23]),
        "vapor_kg_h": flow(s[26]), "tl_pct": tl, "empirical_loss_pct": empirical_loss(tl),
        "ffa_reference_loss_pct": ffa_reference,
        "consumption_kg_t": {k: v / p["feed_t_h"] for k, v in per_tonne.items()},
        "feed_heating_kw": capacity(s[1], p) * (p["acid_temp_c"] - p["feed_temp_c"]) / 3600,
        "separator_heating_kw": (capacity(s[12], p)
                                 * (p["separator_temp_c"] - p["reaction_temp_c"]) / 3600),
    }
