"""步骤 1–8，S1 至 S13。质量流率 kg/h，反应进度 kmol/h，接触时间 min。"""

from math import exp, expm1, fsum, log1p

from .chemistry import M, add, capacity, flow, react
from .cstr import solve_ffa_cstr
from .pfr import estimate_feed, solve_acid_pfr


def conversion(reference, exposure):
    """以参考转化率消去一级速率常数，兼容零时间和完全转化极限。"""
    if exposure == 0:
        return 0.0
    if reference == 1:
        return 1.0
    return -expm1(exposure * log1p(-reference))


def prepare_feed(s, p, warnings):
    """式 3-04 至 3-13，假设全部元素磷来自一磷单元。"""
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


def acid_treatment(s, p, feed, warnings):
    """式 3-14 至 3-20，磷酸解离金属磷脂，酸带入的磷保留在体系中。"""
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


def prepare_lye(s, p, warnings):
    """式 3-21 至 3-28，区分目标耗碱、实投纯 NaOH 量与溶液量。"""
    oil = s[6]  # 加碱前酸调理油
    # 可皂化的磷脂骨架，kmol/h
    available_pl = fsum(oil[j] / M[j] for j in ("PC", "H2PA", "NaPA"))
    # 各反应理论耗碱量，均按折百氢氧化钠计，kg/h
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


def _saponify_esters(stream, extent, available):
    """式 3-40 至 3-42，每次断开一条键就转移一个酰基到皂。"""
    probability = extent / (2 * available) if available else 0.0  # 单条酯键水解概率
    for parent in ("PC", "H2PA", "NaPA"):
        n = stream[parent] / M[parent]  # 该类磷脂的摩尔流量，kmol/h
        single, double = parent + "1", parent + "2"
        # 至少一条酯键断开的分子数，其次为两条都断开的分子数。
        first = n * probability * (2 - probability)  # 至少失去一个酰基的分子流量，kmol/h
        second = n * probability ** 2  # 两个酰基都失去的分子流量，kmol/h
        react(stream, {parent: -1, single: 1, "B": -1, "NaA": 1}, first)
        react(stream, {single: -1, double: 1, "B": -1, "NaA": 1}, second)
    return probability


def _tag_factor(lye, p):
    """式 3-43。参考浓度、超量和温度是经验式的标尺，不能随本次设定一起变化。"""
    if not lye["pure_naoh_kg_h"]:
        return 0.0
    strength = lye["working_pct"] / 9.49  # 相对于参考碱液浓度的倍率
    excess = (1 + max(lye["actual_excess_pct"], 0) / 0.005) / 2  # 正超量碱修正项，无量纲
    temp = p["reaction_temp_c"] + 273.15  # 副皂化温度，K
    return (strength ** p["tag_concentration_power"]
            * excess ** p["tag_excess_power"]
            * exp(p["tag_temp_factor_k"] * (1 / 349.15 - 1 / temp)))


def neutralize(s, p, lye, warnings):
    """式 3-29 至 3-47。各反应共用一份剩余 NaOH，顺序代表分配假设。"""
    mixture = s[11].copy()  # 油碱初混物副本，各组分单位为 kg/h
    extents = {}  # 各步实际反应进度，kmol/h
    remaining = {"initial": mixture["B"] / M["B"]}  # 每步完成后的剩余氢氧化钠，kmol/h

    # 只有 consume 修改 FFA 反应的物流，试算转化率时不扣碱。
    def consume(name, stoich, target):
        # 目标反应量受当前余碱和耗碱计量系数限制，kmol/h
        extent = min(target, mixture["B"] / M["B"] / -stoich["B"])
        react(mixture, stoich, extent)
        extents[name] = extent
        remaining[name] = mixture["B"] / M["B"]
        return extent

    # 理论配方需求独立于实际接触。零接触视作 S11 到 S12 的无反应极限。
    contact = p["reaction_time_min"] > 0  # 是否有正的反应接触时间
    if not contact:
        warnings.append("碱接触时间为零，S12 按未反应混合物传递，后续品质超出适用域")
    elif p["reaction_time_min"] != 5:
        warnings.append("接触时间偏离 5 min，磷脂酯键仍采用给定的综合转化率")
    first = consume("phosphate_1", dict(A=-1, B=-1, P1=1, W=1),
                    mixture["A"] / M["A"] if contact else 0.0)
    consume("phosphatidic", dict(H2PA=-1, B=-1, NaPA=1, W=1),
            mixture["H2PA"] / M["H2PA"] if contact else 0.0)

    # FFA 与前两步共用碱池。单罐解同时受余碱浓度、相比和混合条件约束。
    initial_ffa = mixture["HA"] / M["HA"]  # 进入碱炼的游离脂肪酸，kmol/h
    exposure = p["reaction_time_min"] / 5  # 旧中和模型和中性油皂化使用的相对接触时间
    available = remaining["phosphatidic"]  # 扣除磷酸第一步和磷脂酸耗碱后的可用碱，kmol/h

    # 碱浓度与混合强度影响转化率
    cstr = None  # 单罐全混求解明细，旧时间模型下为空
    if p["ffa_model"] == "cstr":
        cstr = solve_ffa_cstr(p, flow(s[6]), lye, initial_ffa, available)
        target = cstr["extent_kmol_h"]  # 全混模型求得的反应量，kmol/h，尚未扣减物流
        # 限量诊断比较同一工况的饱和供碱极限，不拿数值求根终点比较。
        limited = contact and initial_ffa > 0 and (
            available == 0 or available + 1e-12 < initial_ffa * cstr["saturated_conversion"])
        if cstr["mixing_source"] == "reference":
            warnings.append("缺少混合信号，按参考混合强度 G=1 计算")
        elif cstr["mixing_source"] == "current_proxy":
            warnings.append("混合强度由单位进油量的相对电流估计，指数待标定")
    else:
        target = initial_ffa * conversion(p["ffa_conversion"], exposure)
        limited = available + 1e-12 < target
    # 实际中和掉的游离脂肪酸，kmol/h
    ffa = consume("ffa", dict(HA=-1, B=-1, NaA=1, W=1), target)

    consume("phosphate_2", dict(P1=-1, B=-1, P2=1, W=1), first)
    if limited:
        warnings.append("S12 可用碱不足以支持充分供碱时的 FFA 转化率")
    if mixture["A"] > 1e-9:
        warnings.append("S12 仍有游离磷酸，水洗品质预测超出适用域")

    accessible = lye["available_pl_kmol_h"]  # 可皂化磷脂，kmol/h
    # 磷脂酯键目标水解量，kmol/h
    ester_target = 2 * p["ester_conversion"] * accessible if contact else 0.0
    ester = min(ester_target, mixture["B"] / M["B"])  # 实际断裂的磷脂酯键，kmol/h
    ester_probability = _saponify_esters(mixture, ester, accessible)
    extents["esters"] = ester
    remaining["esters"] = mixture["B"] / M["B"]
    factor = _tag_factor(lye, p)  # 中性油副皂化修正倍率
    target_tag = conversion(p["tag_conversion"], factor * exposure)  # 中性油目标皂化分率
    tag_moles = mixture["TAG"] / M["TAG"]  # 中性油摩尔流量，kmol/h
    # 实际皂化的中性油，kmol/h
    tag = consume("tag", dict(TAG=-1, B=-3, NaA=3, Gly=1), target_tag * tag_moles)
    s[12] = mixture
    s[13] = mixture.copy()
    return {
        "extents_kmol_h": extents, "remaining_naoh_kmol_h": remaining,
        "ffa_model": p["ffa_model"], "cstr": cstr,
        "ffa_limited": limited, "ffa_conversion": ffa / initial_ffa if initial_ffa else None,
        "ester_conversion": ester_probability, "tag_factor": factor,
        "tag_conversion": tag / tag_moles, "tag_loss_kg_h": tag * M["TAG"],
        "soap_sources_kg_h": {"ffa": ffa * M["NaA"], "esters": ester * M["NaA"],
                              "tag": 3 * tag * M["NaA"]},
        "soap_kg_h": mixture["NaA"], "remaining_naoh_kg_h": mixture["B"],
    }
