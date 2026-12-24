"""根据 S6 酸调理油计算理论耗碱和 S7 至 S11 的实际配碱与混合。"""

from math import fsum

from ..公共.组分与物性 import M, add, capacity, flow


def prepare_lye(s, p, warnings):
    """功能　分项计算理论耗碱，按实投或配方得到工作碱液和初混温度。
    输入　s 提供 S1 进料与 S6 酸调理油，p 为配碱参数，warnings 收集欠量与浓度提示。
    输出　写入 S7 至 S11，返回耗碱量、实际浓度、液量、温度及可皂化磷脂量。

    式 3-21 至 3-28，区分目标耗碱、实投纯 NaOH 量与溶液量。
    """
    oil = s[6]  # 加碱前酸调理油
    # 可皂化的磷脂骨架，kmol/h
    available_pl = fsum(oil[j] / M[j] for j in ("PC", "H2PA", "NaPA"))
    # 各反应理论耗碱量，均按折百氢氧化钠计，kg/h
    # 配方使用工序 04 的酯键目标值估算需碱量。这里只计量，实际扣碱在碱炼反应中完成。
    demands = {
        "ffa": M["B"] * oil["HA"] / M["HA"],
        "phosphoric": M["B"] * 2 * oil["A"] / M["A"],
        "phosphatidic": M["B"] * oil["H2PA"] / M["H2PA"],
        "esters": M["B"] * 2 * p["ester_conversion"] * available_pl,
    }
    base = fsum(demands.values())  # 折百理论总耗碱量，kg/h
    stock_fraction = p["stock_pct"] / 100  # 原碱质量分数
    stock = p["lye_stock_kg_h"]  # 原碱溶液流量，kg/h
    if stock is None:
        required = base + flow(s[1]) * p["excess_naoh_pct"] / 100  # 配方所需折百投碱量，kg/h
        if required < 0:
            raise ValueError("配方引起负投碱量，请核对超量碱")
        stock = required / stock_fraction
        dilution = required / (p["working_pct"] / 100) - stock  # 配碱水流量，kg/h
    else:
        dilution = p["dilution_water_kg_h"]
    s[7].update(B=stock * stock_fraction, W=stock * (1 - stock_fraction))
    s[8]["W"] = dilution
    s[9] = add(s[7], s[8])
    premix_base = p["premix_kg_h"] * p["premix_pct"] / 100  # 独立预配液带入的折百碱量，kg/h
    s[10].update(B=premix_base, W=p["premix_kg_h"] - premix_base)
    liquid = add(s[9], s[10])  # 全部工作碱液的组分
    s[11] = add(oil, liquid)
    total = flow(liquid)  # 工作碱液总量，kg/h
    actual_pct = 100 * liquid["B"] / total if total else None  # 由实际给液量得到的工作浓度，%
    excess = liquid["B"] - base  # 实投量与理论量的差，kg/h
    if excess < -1e-9:
        warnings.append("实际 NaOH 低于设定计量基准，已逐项限量")
    if actual_pct is not None and abs(actual_pct - 9.49) > 1:
        warnings.append("工作液浓度偏离参考点，体积流率需要同温同浓度的密度")
    # 按油、碱液热容流率加权的混合温度，℃
    mixed_c = (capacity(oil, p) * p["alkali_inlet_c"]
               + capacity(liquid, p) * p["lye_temp_c"]) / capacity(s[11], p)
    return {
        "demand_kg_h": demands, "theoretical_kg_h": base, "pure_naoh_kg_h": liquid["B"],
        "available_pl_kmol_h": available_pl, "actual_excess_pct": 100 * excess / flow(s[1]),
        "actual_excess_kg_h": excess, "working_pct": actual_pct,
        "solution_kg_h": total, "solution_l_h": 1000 * total / p["lye_density_kg_m3"],
        "mixed_temp_c": mixed_c,
    }
