"""阶段 6 单因素情景扫描。外层调度改变操作输入，机理模型本身不拟合输出。"""

from math import isclose, isfinite

from ..公共.组分与物性 import M
from ..工艺流程 import simulate
from ..工序04_碱反应.FFA中和 import legacy_conversion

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
    """功能　提取各次敏感性试算使用的共同指标。
    输入　result 为完整模拟结果。
    输出　返回得率、质量指标、投碱、损失与能耗的扁平字典。
    """
    product = result["streams"]["S25"]
    return {
        "yield_pct": result["summary"]["yield_pct"],
        "loss_pct": result["summary"]["loss_pct"],
        "ffa_pct": product["ffa_pct"],
        "soap_ppm": product["soap_ppm"],
        "phosphorus_ppm": product["phosphorus_ppm"],
        "moisture_pct": product["moisture_pct"],
        "s14_soap_ppm": result["streams"]["S14"]["soap_ppm"],
        "s14_ffa_pct": result["streams"]["S14"]["ffa_pct"],
        "ffa_conversion": result["reaction"]["ffa_conversion"],
        "pure_naoh_kg_h": result["lye"]["pure_naoh_kg_h"],
        "ester_conversion": result["reaction"]["ester_conversion"],
        "oil_bond_conversion": result["reaction"]["oil_bond_conversion"],
        "tag_disappearance": result["reaction"]["tag_disappearance"],
        "tag_saponified_kg_h": result["reaction"]["tag_loss_kg_h"],
        "entrained_tag_kg_h": result["primary"]["oil_kg_h"],
        "foots_kg_h": result["summary"]["foots_kg_h"],
        "steam_2516_kg_h": result["drying"]["steam_kg_h"],
    }


def _point(case, key, value):
    """功能　只改变一个输入并核查水洗酸化限制与供碱限制。
    输入　case 为基准工况，key 与 value 为试算字段及其数值。
    输出　返回本点输出、限制因素、守恒误差与提示。
    """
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
    """功能　围绕中心值计算五个试算点，用相邻点估算局部斜率。
    输入　case 为基准工况，key 为参数名，center 为中心值，offset 为扫描半幅。
    输出　返回各点和输出对该参数的局部斜率。
    """
    if not isfinite(offset) or offset <= 0:
        raise ValueError("扫描半幅必须为正数")
    points = []
    for level in LEVELS:
        value = center + level * offset
        try:
            points.append(_point(case, key, value))
        except ValueError as error:
            raise ValueError("扫描 {}={} 不可行，请调整半幅。{}".format(key, value, error))
    slope = {}
    for name in points[2]["outputs"]:
        a, b = points[1]["outputs"][name], points[3]["outputs"][name]
        slope[name] = None if a is None or b is None else (b - a) / offset
    return {"center": center, "offset": offset, "points": points, "local_slope": slope}


def _limits(result):
    """功能　定位固定投碱的酸度计量交点及水洗酸化限制切换点。
    输入　result 为中心工况的模拟结果。
    输出　返回酸度百分数与参考脱皂分率的诊断交点，不可定义时为 None。
    """
    p = result["inputs"]
    rx = result["reaction"]
    # CSTR 的实际解连续变化。这里仅标出计量上限与饱和供碱极限的交点。
    target = (rx["cstr"]["saturated_conversion"] if rx["cstr"] is not None else
              legacy_conversion(p["ffa_conversion"], p["reaction_time_min"] / 5))
    available = rx["remaining_naoh_kmol_h"]["phosphatidic"]  # 游离脂肪酸反应前可用碱，kmol/h
    mass = result["streams"]["S1"]["mass_kg_h"]
    # 给定投碱量下的进料酸度交点，%
    limit = 100 * M["HA"] * available / (mass * target) if target else None

    # 固定 S13 和除皂以外的重相分率。可用酸与可及皂相等时切换分支。
    wash = result["wash"]
    acid_left = max(0, wash["acid_capacity_kmol_eq_h"] - wash["base_neutralized_kmol_h"]
                    - wash["phosphate_converted_kmol_h"])
    # 可被酸化的皂量，kmol/h
    capacity = p["acidulation_fraction"] * rx["soap_kg_h"] / M["NaA"]
    switch = None
    if 0 < acid_left < capacity:
        factor = result["primary"]["load_factor"]
        switch = 1 - (acid_left / capacity) ** (1 / factor)
    return {"fixed_dose_ffa_limit_pct": limit, "soap_efficiency_switch": switch}


def acid_dose_response(case, factors=(0.8, 1.0, 1.2)):
    """功能　从基准点确定进料组成，固定该批油后改变磷酸投加量。
    输入　case 为基准工况，factors 为相对投酸倍率序列。
    输出　按倍率顺序返回投酸、固定磷分型、酸解转化率、余酸与成品总磷。
    """
    base = simulate(case)
    fixed = dict(case, nhp_p_ppm=base["feed"]["nhp_p_ppm"])
    fixed.pop("nhp_fraction", None)
    fixed.pop("acid_excess_pct", None)
    dose = base["streams"]["S3"]["mass_kg_h"]
    if not dose:
        raise ValueError("按倍率比较投酸量需要正的基准投酸量")
    rows = []
    for factor in factors:
        if not isfinite(factor) or factor < 0:
            raise ValueError("投酸倍率必须为非负有限数")
        point = simulate(dict(fixed, acid_solution_kg_h=dose * factor))
        rows.append({"acid_solution_kg_h": dose * factor, "nhp_p_ppm": fixed["nhp_p_ppm"],
                     "conversion": point["acid"]["conversion"],
                     "free_acid_kmol_h": point["acid"]["free_acid_kmol_h"],
                     "s25_phosphorus_ppm": point["streams"]["S25"]["phosphorus_ppm"]})
    return rows


def sensitivity(case, offsets=None):
    """功能　还原配方中心后逐项扫描，另算固定投碱时的进料酸度响应。
    输入　case 为中心工况，offsets 可选择性覆盖各因素扫描半幅。
    输出　返回基准、等效配方、各组试算点、斜率及切换条件。

    offsets 为各因素半幅的局部覆盖，单位同输入。S10 独立投料及无碱工况
    不能唯一还原为单股配方，因此这类工况请直接调用 simulate 逐点比较。
    """
    reference = simulate(case)  # 当前输入的中心点计算结果
    widths = dict(OFFSETS)  # 各单因素的扫描半幅
    cstr = reference["reaction"]["cstr"]
    if cstr:
        widths["mixing_factor"] = 0.2 * cstr["mixing_factor"]
    if offsets is not None:
        if not isinstance(offsets, dict) or set(offsets) - set(widths):
            raise ValueError("扫描半幅应为支持的因素字典")
        widths.update(offsets)
    p, lye = reference["inputs"], reference["lye"]
    if p["premix_kg_h"] or not lye["pure_naoh_kg_h"]:
        raise ValueError("此配方扫描需要单一在线配碱且投碱量大于零")
    base = dict(case)  # 还原后的配方工况
    for key in ("acid_value", "other_acid_value", "lye_stock_kg_h", "dilution_water_kg_h"):
        base.pop(key, None)
    base.update(ffa_pct=p["ffa_pct"], working_pct=lye["working_pct"],
                excess_naoh_pct=lye["actual_excess_pct"])
    expected = outputs(reference)
    rebuilt = outputs(simulate(base))
    if any(not isclose(expected[key], rebuilt[key], rel_tol=1e-9, abs_tol=1e-8)
           for key in expected if expected[key] is not None):
        raise ArithmeticError("配方中心没有还原原工况")
    scans = {}
    for key, offset in widths.items():
        if key == "mixing_factor":
            manual = dict(base)
            manual.pop("nano_current_a", None)
            scans[key] = _scan(manual, key, cstr[key], offset)
            continue
        center = base.get(key, p[key])
        scans[key] = _scan(base, key, center, offset)

    fixed = dict(base)  # 固定原碱与配水量的对照工况
    fixed.pop("working_pct")
    fixed.pop("excess_naoh_pct")
    fixed.update(lye_stock_kg_h=reference["streams"]["S7"]["mass_kg_h"],
                 dilution_water_kg_h=reference["streams"]["S8"]["mass_kg_h"])
    stress = _scan(fixed, "ffa_pct", p["ffa_pct"], widths["ffa_pct"])
    return {"baseline": expected, "recipe": base, "scans": scans, "limits": _limits(reference),
            "fixed_dose_ffa": stress}
