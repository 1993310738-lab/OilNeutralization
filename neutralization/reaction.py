"""步骤 1–8，S1 至 S13。质量流率 kg/h，反应进度 kmol/h，接触时间 min。"""

from math import exp, expm1, fsum, log1p

from .chemistry import ATOMIC, M, add, capacity, flow, react

"""用参考转化率估算不同接触时间对应的目标转化率
| 反应时间 | 模型 FFA 转化率 |
|---:|---:|
| 2.5 min | 82.6795% |
| 5 min | 97.0000% |
| 10 min | 99.9100% |
"""
def conversion(reference, exposure):
    """以参考转化率消去一级速率常数，兼容零时间和完全转化极限。"""
    if exposure == 0:
        return 0.0
    if reference == 1:
        return 1.0
    return -expm1(exposure * log1p(-reference))


def prepare_feed(s, p):
    """式 3-04 至 3-13，假设全部元素磷来自一磷单元。"""
    total = 1000 * p["feed_t_h"]
    phosphorus = total * p["phosphorus_ppm"] * 1e-6 / ATOMIC["P"]
    nhp = phosphorus * p["nhp_fraction"]
    feed = s[1]
    feed.update(HA=total * p["ffa_pct"] / 100,
                W=total * p["moisture_pct"] / 100,
                IM=total * p["impurities_pct"] / 100,
                PC=(phosphorus - nhp) * M["PC"],
                CaPA=nhp * p["calcium_fraction"] * M["CaPA"],
                MgPA=nhp * (1 - p["calcium_fraction"]) * M["MgPA"])
    feed["TAG"] = total - flow(feed)
    if feed["TAG"] <= 0:
        raise ValueError("S1 非中性油组分占满进料，请核对 ppm、百分数和杂质口径")
    s[2] = feed.copy()
    return {"phosphorus_kmol_h": phosphorus, "nhp_kmol_h": nhp,
            "ffa_kmol_h": feed["HA"] / M["HA"], "hp_kg_h": feed["PC"],
            "nhp_kg_h": feed["CaPA"] + feed["MgPA"]}


def acid_treatment(s, p, feed, warnings):
    """式 3-14 至 3-20，磷酸解离金属磷脂，酸带入的磷保留在体系中。"""
    nhp = feed["nhp_kmol_h"]
    theoretical = nhp * M["A"]
    concentration = p["acid_pct"] / 100
    dose = p["acid_solution_kg_h"]
    if dose is None:
        dose = theoretical * (1 + p["acid_excess_pct"] / 100) / concentration
    s[3].update(A=dose * concentration, W=dose * (1 - concentration))
    s[4] = add(s[2], s[3])
    s[5] = s[4].copy()
    target = nhp * conversion(p["acid_conversion"], p["acid_time_min"] / 45)
    actual = min(target, s[3]["A"] / M["A"])
    if actual + 1e-12 < target:
        warnings.append("S5 磷酸不足，酸解受可用酸限制")
    for metal in ("Ca", "Mg"):
        substrate = metal + "PA"
        share = s[4][substrate] / M[substrate] / nhp if nhp else 0
        react(s[5], {substrate: -1, "A": -1, "H2PA": 1, metal: 1}, share * actual)
    s[6] = s[5].copy()
    return {
        "theoretical_kg_h": theoretical, "pure_acid_kg_h": s[3]["A"],
        "actual_excess_pct": 100 * (s[3]["A"] / theoretical - 1) if nhp else None,
        "extent_kmol_h": actual, "conversion": actual / nhp if nhp else None,
        "free_acid_kmol_h": s[6]["A"] / M["A"],
    }


def prepare_lye(s, p, warnings):
    """式 3-21 至 3-28，区分目标耗碱、实投纯 NaOH 量与溶液量。"""
    oil = s[6]
    available_pl = fsum(oil[j] / M[j] for j in ("PC", "H2PA", "NaPA"))
    demands = {
        "ffa": M["B"] * oil["HA"] / M["HA"],
        "phosphoric": M["B"] * 2 * oil["A"] / M["A"],
        "phosphatidic": M["B"] * oil["H2PA"] / M["H2PA"],
        "esters": M["B"] * 2 * p["ester_conversion"] * available_pl,
    }
    base = fsum(demands.values())
    stock_fraction = p["stock_pct"] / 100
    stock = p["lye_stock_kg_h"]
    if stock is None:
        required = base + flow(s[1]) * p["excess_naoh_pct"] / 100
        if required < 0:
            raise ValueError("配方引起负投碱量，请核对超量碱")
        stock = required / stock_fraction
        dilution = required / (p["working_pct"] / 100) - stock
    else:
        dilution = p["dilution_water_kg_h"]
    s[7].update(B=stock * stock_fraction, W=stock * (1 - stock_fraction))
    s[8]["W"] = dilution
    s[9] = add(s[7], s[8])
    premix_base = p["premix_kg_h"] * p["premix_pct"] / 100
    s[10].update(B=premix_base, W=p["premix_kg_h"] - premix_base)
    liquid = add(s[9], s[10])
    s[11] = add(oil, liquid)
    total = flow(liquid)
    actual_pct = 100 * liquid["B"] / total if total else None
    excess = liquid["B"] - base
    if excess < -1e-9:
        warnings.append("实际 NaOH 低于设定计量基准，已逐项限量")
    if actual_pct is not None and abs(actual_pct - 9.49) > 1:
        warnings.append("工作液浓度偏离参考点，体积流率需要同温同浓度的密度")
    mixed_c = (capacity(oil, p) * p["alkali_inlet_c"]
               + capacity(liquid, p) * p["lye_temp_c"]) / capacity(s[11], p)
    return {
        "demand_kg_h": demands, "theoretical_kg_h": base, "pure_naoh_kg_h": liquid["B"],
        "available_pl_kmol_h": available_pl, "actual_excess_pct": 100 * excess / flow(s[1]),
        "actual_excess_kg_h": excess, "working_pct": actual_pct,
        "solution_kg_h": total, "solution_l_h": 1000 * total / p["lye_density_kg_m3"],
        "mixed_temp_c": mixed_c,
    }


def _saponify_esters(stream, extent, available):
    """式 3-40 至 3-42，每次断开一条键就转移一个酰基到皂。"""
    probability = extent / (2 * available) if available else 0.0
    for parent in ("PC", "H2PA", "NaPA"):
        n = stream[parent] / M[parent]
        single, double = parent + "1", parent + "2"
        # 至少一条酯键断开的分子数，其次为两条都断开的分子数。
        first = n * probability * (2 - probability)
        second = n * probability ** 2
        react(stream, {parent: -1, single: 1, "B": -1, "NaA": 1}, first)
        react(stream, {single: -1, double: 1, "B": -1, "NaA": 1}, second)
    return probability


def _tag_factor(lye, p):
    """式 3-43。参考浓度、超量和温度是经验式的标尺，不能随本次设定一起变化。"""
    if not lye["pure_naoh_kg_h"]:
        return 0.0
    strength = lye["working_pct"] / 9.49
    excess = (1 + max(lye["actual_excess_pct"], 0) / 0.005) / 2
    temp = p["reaction_temp_c"] + 273.15
    return (strength ** p["tag_concentration_power"]
            * excess ** p["tag_excess_power"]
            * exp(p["tag_temp_factor_k"] * (1 / 349.15 - 1 / temp)))


def neutralize(s, p, lye, warnings):
    """式 3-29 至 3-47。各反应共用一份剩余 NaOH，顺序代表分配假设。"""
    mixture = s[11].copy()
    extents = {}
    remaining = {"initial": mixture["B"] / M["B"]}

    # | 原碱液流量 | 目标转化率 | 模型实际转化率 |
    # |---:|---:|---:|
    # | 145.99 kg/h | 97% | 97.0000% |
    # | 120 kg/h | 97% | 87.8671% |
    # 第二种情况下，NaOH已不足以达到目标转化程度。
    def consume(name, stoich, target):
        extent = min(target, mixture["B"] / M["B"] / -stoich["B"])
        react(mixture, stoich, extent)
        extents[name] = extent
        remaining[name] = mixture["B"] / M["B"]
        return extent

    # 理论配方需求独立于实际接触。零接触视作 S11 到 S12 的无反应极限。
    contact = p["reaction_time_min"] > 0
    if not contact:
        warnings.append("碱接触时间为零，S12 按未反应混合物传递，后续品质超出适用域")
    elif p["reaction_time_min"] != 5:
        warnings.append("接触时间偏离 5 min，磷脂酯键仍采用给定的综合转化率")
    first = consume("phosphate_1", dict(A=-1, B=-1, P1=1, W=1),
                    mixture["A"] / M["A"] if contact else 0.0)
    consume("phosphatidic", dict(H2PA=-1, B=-1, NaPA=1, W=1),
            mixture["H2PA"] / M["H2PA"] if contact else 0.0)

    # 两层转化率。第一层先看conversion
    # 第二层看consume，是否有剩余
    # 由于历史工况都采用默认的 5 min 反应时间，只要碱量足够，模型就会输出 97%。
    initial_ffa = mixture["HA"] / M["HA"]
    exposure = p["reaction_time_min"] / 5
    target = initial_ffa * conversion(p["ffa_conversion"], exposure)
    ffa = consume("ffa", dict(HA=-1, B=-1, NaA=1, W=1), target)


    consume("phosphate_2", dict(P1=-1, B=-1, P2=1, W=1), first)
    limited = ffa + 1e-12 < target
    if limited:
        warnings.append("S12 中和受余碱限制，未达到 FFA 目标转化率")
    if mixture["A"] > 1e-9:
        warnings.append("S12 仍有游离磷酸，水洗品质预测超出适用域")

    accessible = lye["available_pl_kmol_h"]
    ester_target = 2 * p["ester_conversion"] * accessible if contact else 0.0
    ester = min(ester_target, mixture["B"] / M["B"])
    ester_probability = _saponify_esters(mixture, ester, accessible)
    extents["esters"] = ester
    remaining["esters"] = mixture["B"] / M["B"]
    factor = _tag_factor(lye, p)
    target_tag = conversion(p["tag_conversion"], factor * exposure)
    tag_moles = mixture["TAG"] / M["TAG"]
    tag = consume("tag", dict(TAG=-1, B=-3, NaA=3, Gly=1), target_tag * tag_moles)
    s[12] = mixture
    s[13] = mixture.copy()
    return {
        "extents_kmol_h": extents, "remaining_naoh_kmol_h": remaining,
        "ffa_limited": limited, "ffa_conversion": ffa / initial_ffa if initial_ffa else None,
        "ester_conversion": ester_probability, "tag_factor": factor,
        "tag_conversion": tag / tag_moles, "tag_loss_kg_h": tag * M["TAG"],
        "soap_sources_kg_h": {"ffa": ffa * M["NaA"], "esters": ester * M["NaA"],
                              "tag": 3 * tag * M["NaA"]},
        "soap_kg_h": mixture["NaA"], "remaining_naoh_kg_h": mixture["B"],
    }
