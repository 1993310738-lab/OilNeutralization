"""阶段 6 单因素情景扫描。外层调度改变操作输入，机理模型本身不拟合输出。"""

from math import isclose, isfinite

from .chemistry import M
from .model import simulate
from .reaction import conversion

# 两端相对中心的偏移量，非工厂允许操作范围。效率使用 0–1 分率。
OFFSETS = {
    "ffa_pct": 0.10,
    "excess_naoh_pct": 0.005,
    "working_pct": 1.0,
    "reaction_temp_c": 5.0,
    "soap_efficiency": 0.005,
}
LEVELS = (-1.0, -0.5, 0.0, 0.5, 1.0)


def outputs(result):
    """便于比较的输出，完整诊断仍保留在 simulate 返回值中。"""
    product = result["streams"]["S25"]
    return {
        "yield_pct": result["summary"]["yield_pct"],
        "loss_pct": result["summary"]["loss_pct"],
        "ffa_pct": product["ffa_pct"],
        "soap_ppm": product["soap_ppm"],
        "phosphorus_ppm": product["phosphorus_ppm"],
        "moisture_pct": product["moisture_pct"],
        "s14_soap_ppm": result["streams"]["S14"]["soap_ppm"],
        "pure_naoh_kg_h": result["lye"]["pure_naoh_kg_h"],
        "tag_saponified_kg_h": result["reaction"]["tag_loss_kg_h"],
        "entrained_tag_kg_h": result["primary"]["oil_kg_h"],
        "foots_kg_h": result["summary"]["foots_kg_h"],
        "steam_2516_kg_h": result["drying"]["steam_kg_h"],
    }


def _point(case, key, value):
    result = simulate(dict(case, **{key: value}))
    wash = result["wash"]
    soap = result["streams"]["S14"]["components_kg_h"]["NaA"] / M["NaA"]
    available = (wash["acid_capacity_kmol_eq_h"] - wash["base_neutralized_kmol_h"]
                 - wash["phosphate_converted_kmol_h"])
    cap = soap * result["inputs"]["acidulation_fraction"]
    return {"value": value, "outputs": outputs(result),
            "available_for_soap_kmol_h": available, "accessible_soap_kmol_h": cap,
            "soap_to_acid_kmol_h": wash["soap_to_acid_kmol_h"],
            "acidulation_limiter": "acid" if available < cap else "soap",
            "ffa_limited": result["reaction"]["ffa_limited"],
            "mass_error_pct": result["balance"]["relative_error_pct"],
            "warnings": result["warnings"]}


def _scan(case, key, center, offset):
    """中心斜率由中间两侧点计算。两端点用于判断有限变化与非线性。"""
    if not isfinite(offset) or offset <= 0:
        raise ValueError("扫描半幅必须为正数")
    points = []
    for level in LEVELS:
        value = center + level * offset
        try:
            points.append(_point(case, key, value))
        except ValueError as error:
            raise ValueError("扫描 {}={} 不可行，请调整半幅。{}".format(key, value, error))
    slope = {name: (points[3]["outputs"][name] - points[1]["outputs"][name]) / offset
             for name in points[2]["outputs"]}
    return {"center": center, "offset": offset, "points": points, "local_slope": slope}


def _limits(result):
    """固定投药和其他参数时的两处计量分支交点，非现场操作限值。"""
    p = result["inputs"]
    rx = result["reaction"]
    # 先求目标，即使本点可用碱不足，也能反算限制出现的位置。
    target = conversion(p["ffa_conversion"], p["reaction_time_min"] / 5)
    available = rx["remaining_naoh_kmol_h"]["phosphatidic"]
    mass = result["streams"]["S1"]["mass_kg_h"]
    limit = 100 * M["HA"] * available / (mass * target) if target else None

    # 固定 S13 和除皂以外的重相分率。可用酸与可及皂相等时切换分支。
    wash = result["wash"]
    acid_left = max(0, wash["acid_capacity_kmol_eq_h"] - wash["base_neutralized_kmol_h"]
                    - wash["phosphate_converted_kmol_h"])
    capacity = p["acidulation_fraction"] * rx["soap_kg_h"] / M["NaA"]
    switch = None
    if 0 < acid_left < capacity:
        factor = result["primary"]["load_factor"]
        switch = 1 - (acid_left / capacity) ** (1 / factor)
    return {"fixed_dose_ffa_limit_pct": limit, "soap_efficiency_switch": switch}


def sensitivity(case, offsets=None):
    """以原工况为中心，按相同超量和浓度重算 S7、S8，另给固定投料的 FFA 扫描。

    offsets 为各因素半幅的局部覆盖，单位同输入。S10 独立投料及无碱工况
    不能唯一还原为单股配方，因此这类工况请直接调用 simulate 逐点比较。
    """
    widths = dict(OFFSETS)
    if offsets is not None:
        if not isinstance(offsets, dict) or set(offsets) - set(widths):
            raise ValueError("扫描半幅应为五个指定因素的字典")
        widths.update(offsets)
    reference = simulate(case)
    p, lye = reference["inputs"], reference["lye"]
    if p["premix_kg_h"] or not lye["pure_naoh_kg_h"]:
        raise ValueError("此配方扫描需要单一在线配碱且投碱量大于零")
    base = dict(case)
    for key in ("acid_value", "other_acid_value", "lye_stock_kg_h", "dilution_water_kg_h"):
        base.pop(key, None)
    base.update(ffa_pct=p["ffa_pct"], working_pct=lye["working_pct"],
                excess_naoh_pct=lye["actual_excess_pct"])
    expected = outputs(reference)
    rebuilt = outputs(simulate(base))
    if any(not isclose(expected[key], rebuilt[key], rel_tol=1e-9, abs_tol=1e-8)
           for key in expected):
        raise ArithmeticError("配方中心没有还原原工况")
    scans = {}
    for key, offset in widths.items():
        center = base.get(key, p[key])
        scans[key] = _scan(base, key, center, offset)

    fixed = dict(base)
    fixed.pop("working_pct")
    fixed.pop("excess_naoh_pct")
    fixed.update(lye_stock_kg_h=reference["streams"]["S7"]["mass_kg_h"],
                 dilution_water_kg_h=reference["streams"]["S8"]["mass_kg_h"])
    stress = _scan(fixed, "ffa_pct", p["ffa_pct"], widths["ffa_pct"])
    return {"baseline": expected, "recipe": base, "scans": scans, "limits": _limits(reference),
            "fixed_dose_ffa": stress}
