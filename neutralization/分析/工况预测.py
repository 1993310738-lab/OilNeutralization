"""离线稳态工况比较接口。暂不传播状态，不与 DCS 通信。"""

from ..工艺流程 import simulate

DISTURBANCES = {"feed_t_h", "feed_temp_c", "ffa_pct", "phosphorus_ppm", "nano_current_a",
                "moisture_pct", "impurities_pct", "nhp_p_ppm"}
CONTROLS = {"acid_excess_pct", "excess_naoh_pct", "working_pct", "reaction_temp_c",
            "separator_temp_c", "wash_water_pct", "citric_kg_t", "preheat_temp_c"}


def evaluate_plan(base: dict, scenarios: list) -> list:
    """功能　独立求解一组稳态操作方案，不跨时刻传递库存。
    输入　base 为配方工况，scenarios 中每行可含操纵量 u 与扰动量 d。
    输出　按输入顺序返回各方案输出、提示、限量标记及质量误差。

    每行如 {"u": {"working_pct": 9.5}, "d": {"ffa_pct": 1.2}}。
    输出保留模型风险和操作输入，不将分离效率当作可直接操纵的控制量。
    """
    results = []
    if any(base.get(k) is not None for k in (
            "acid_solution_kg_h", "lye_stock_kg_h", "dilution_water_kg_h",
            "wash_water_kg_h", "citric_solution_kg_h", "product_moisture_target_pct",
            "wet_oil_target_pct", "foots_moisture_target_pct")):
        raise ValueError("离线计划请给配方基准，去除实投量和化验反算目标")
    for i, row in enumerate(scenarios):
        u, d = row.get("u", {}), row.get("d", {})
        if set(row) - {"u", "d"} or set(u) - CONTROLS or set(d) - DISTURBANCES:
            raise ValueError("第 {} 个候选点含未定义的操纵量或扰动量".format(i + 1))
        case = dict(base)
        if "ffa_pct" in d:
            case.pop("acid_value", None)
            case.pop("other_acid_value", None)
        case.update(d)
        case.update(u)
        r = simulate(case)
        product = r["streams"]["S25"]
        y = {k: product[k] for k in ("ffa_pct", "soap_ppm", "phosphorus_ppm", "moisture_pct")}
        y.update(ester_conversion=r["reaction"]["ester_conversion"],
                 oil_bond_conversion=r["reaction"]["oil_bond_conversion"],
                 tag_loss_kg_h=r["reaction"]["tag_loss_kg_h"],
                 ffa_conversion=r["reaction"]["ffa_conversion"],
                 mixing_factor=(r["reaction"]["cstr"] or {}).get("mixing_factor"),
                 yield_pct=r["summary"]["yield_pct"], pure_naoh_kg_h=r["lye"]["pure_naoh_kg_h"],
                 steam_2516_kg_h=r["drying"]["steam_kg_h"])
        results.append({"u": dict(u), "d": dict(d), "y": y, "warnings": r["warnings"],
                        "ffa_limited": r["reaction"]["ffa_limited"],
                        "mass_error_pct": r["balance"]["relative_error_pct"]})
    return results
