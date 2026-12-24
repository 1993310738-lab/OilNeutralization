"""S1 脱胶油与 S2 预热脱胶油。先确定两类磷脂，再建立组分账。"""

from ..公共.组分与物性 import ATOMIC, M, flow

# 现场投料公式用圆整摩尔质量。真实反应物流使用 chemistry.M 的元素一致值。
ACID_DOSING_MW = 98.0  # kg/kmol
PL_PER_P = 26.31  # 现场平均磷脂折算，kg 磷脂当量/kg 有机磷


def estimate_feed(p, warnings):
    """功能　按独立估计、指定比例、实投反算或经验式确定进料磷分型。
    输入　p 提供进油量、总磷、磷酸记录及可选估计，warnings 接收提示。
    输出　返回磷脂当量、两类磷浓度、估计来源及 kmol/h 流率，不扣酸。

    浓度均按元素磷计。出口化验不参与入口估计。
    """
    total = p["phosphorus_ppm"]
    oil = 1000 * p["feed_t_h"]  # kg/h
    dose = p["acid_solution_kg_h"]
    inferred = None if dose is None else (
        dose * p["acid_pct"] / 100 * ATOMIC["P"] / ACID_DOSING_MW * 1e6 / oil)
    if p["nhp_p_ppm"] is not None:
        nhp, source = p["nhp_p_ppm"], "独立输入"
    elif p["nhp_fraction"] is not None:
        nhp, source = total * p["nhp_fraction"], "指定分率"
    elif inferred is not None and inferred > 0:
        nhp, source = min(total, inferred), "实投磷酸等摩尔反算"
        if inferred > total:
            warnings.append("实投反算的非水化磷脂磷超过总磷，已按总磷封顶。请检查酸浓度、超量与时段。")
        elif total:
            warnings.append("进料非水化磷脂由实投等摩尔反算。比较不同投酸量前，请将本次估计值填入进料并固定。")
    else:
        # 不能用零投酸推断进料完全没有非水化磷脂。
        nhp = total * p["acid_per_p"] * ATOMIC["P"] / ACID_DOSING_MW
        source = "工厂经验式估计" if total else "进料无磷"
        if total:
            warnings.append("没有正的实投磷酸量，按工厂经验系数估计非水化磷脂，未使用出口化验。")
    if not 0 <= nhp <= total:
        raise ValueError("非水化磷脂磷不能超过进料总磷，请核对独立输入或经验系数")
    hp = total - nhp
    # 一个磷脂单元含一个磷。平均摩尔质量仅用于当量与摩尔数之间的换算。
    average_mw = ATOMIC["P"] * PL_PER_P
    pl_mass = total * 1e-6 * PL_PER_P * oil
    nhp_mass = nhp * 1e-6 * PL_PER_P * oil
    return {
        "pl_equiv_pct": total * 1e-4 * PL_PER_P, "pl_equiv_kg_h": pl_mass,
        "hp_equiv_kg_h": pl_mass - nhp_mass, "nhp_equiv_kg_h": nhp_mass,
        "nhp_source": source, "inferred_p_ppm": inferred,
        "nhp_p_ppm": nhp, "hp_p_ppm": hp, "nhp_fraction": nhp / total if total else None,
        "phosphorus_kmol_h": pl_mass / average_mw, "nhp_kmol_h": nhp_mass / average_mw,
    }


def prepare_feed(s, p, warnings):
    """功能　拆分进料组成，用总质量扣除其他组分后得到中性油。
    输入　s 为物流表，p 为进料及投酸参数，warnings 接收估计提示。
    输出　写入 S1 脱胶油和 S2 预热油，返回磷分型、游离脂肪酸及两种磷脂口径。

    式 3-04 至 3-13，假设全部元素磷来自一磷单元。
    """
    total = 1000 * p["feed_t_h"]  # 湿基脱胶油进料量，kg/h
    info = estimate_feed(p, warnings)  # 有机磷分型与平均磷脂当量
    phosphorus, nhp = info["phosphorus_kmol_h"], info["nhp_kmol_h"]
    feed = s[1]  # 进料组分字典，质量流量均为 kg/h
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
    # 组分账按代表分子的真实摩尔质量守恒，平均折算量不可重复加入油中。
    info.update(ffa_kmol_h=feed["HA"] / M["HA"], hp_kg_h=feed["PC"],
                nhp_kg_h=feed["CaPA"] + feed["MgPA"])
    info["pl_species_kg_h"] = info["hp_kg_h"] + info["nhp_kg_h"]
    info["pl_gap_kg_h"] = info["pl_equiv_kg_h"] - info["pl_species_kg_h"]
    return info
