"""S2 预热油与 S3 磷酸混合，生成 S4 至 S6。"""

from ..公共.组分与物性 import M, add, flow, react
from .平推流 import solve_acid_pfr


def acid_treatment(s, p, feed, warnings):
    """功能　计算磷酸实际投料，按钙镁组成分摊平推流反应进度。
    输入　s 提供 S1 和 S2，p 为酸液配方，feed 提供磷脂摩尔量，warnings 收集欠酸提示。
    输出　写入 S3 至 S6，返回酸耗、余酸、未反应磷脂、转化率及平推流明细。

    式 3-14 至 3-20，磷酸解离金属磷脂，酸带入的磷保留在体系中。
    """
    nhp = feed["nhp_kmol_h"]  # 进入酸反应罐的非水化磷脂，kmol/h
    theoretical = nhp * M["A"]  # 理论折百磷酸量，kg/h
    concentration = p["acid_pct"] / 100  # 磷酸质量分数，0 到 1
    dose = p["acid_solution_kg_h"]  # 实投磷酸溶液量，kg/h，缺失时按配方计算
    if dose is None:
        # 没有独立进料估计时，直接复现现场 1.7 倍总磷的经验处方。
        recipe = theoretical
        if p["nhp_p_ppm"] is None and p["nhp_fraction"] is None:
            recipe = flow(s[1]) * p["phosphorus_ppm"] * 1e-6 * p["acid_per_p"]
        dose = recipe * (1 + p["acid_excess_pct"] / 100) / concentration
    s[3].update(A=dose * concentration, W=dose * (1 - concentration))
    s[4] = add(s[2], s[3])
    s[5] = s[4].copy()
    acid = s[3]["A"] / M["A"]
    pfr = solve_acid_pfr(p, nhp, acid)
    actual = pfr["extent_kmol_h"]
    if acid + 1e-12 < nhp:
        warnings.append("磷酸低于等摩尔需求，酸解还受投酸量限制")
    for metal in ("Ca", "Mg"):
        substrate = metal + "PA"  # 待酸解的钙盐或镁盐
        # 该金属盐在非水化磷脂中的摩尔占比
        share = s[4][substrate] / M[substrate] / nhp if nhp else 0
        react(s[5], {substrate: -1, "A": -1, "H2PA": 1, metal: 1}, share * actual)
    s[6] = s[5].copy()
    # 同一实投量同时用于推定进料和计量时，无法识别真实超量。
    # 避免把 98 与 97.994 的圆整差误报为操作超量。
    independent = p["nhp_p_ppm"] is not None or p["nhp_fraction"] is not None
    excess = None
    if nhp and (independent or p["acid_solution_kg_h"] == 0):
        excess = 100 * (s[3]["A"] / theoretical - 1)
    elif nhp and p["acid_solution_kg_h"] is None:
        excess = p["acid_excess_pct"]
    return {
        "pfr": pfr, "remaining_nhp_kmol_h": nhp - actual,
        "theoretical_kg_h": theoretical, "pure_acid_kg_h": s[3]["A"],
        "actual_excess_pct": excess,
        "extent_kmol_h": actual, "conversion": actual / nhp if nhp else None,
        "free_acid_kmol_h": s[6]["A"] / M["A"],
    }
