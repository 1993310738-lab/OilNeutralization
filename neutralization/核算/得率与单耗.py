"""湿基得率、油损、经验炼耗与每吨进油单耗。"""

from math import fsum

from ..公共.组分与物性 import capacity, flow, neutral_oil


def empirical_loss(tl):
    """功能　按工厂经验分段关系估计最大炼耗。
    输入　tl 为理论炼耗，单位 %。
    输出　返回经验最大炼耗，单位 %。

    经验关系沿用 2020 年版二厂表。
    """
    return 0.30 + 1.25 * tl if tl < 4 else 1.35 * tl


def summarize(s, streams, p, lye, drying):
    """功能　按湿基进料与成品流量统计得率、炼耗、副产物和单耗。
    输入　s 为原始物流，streams 为化验明细，p 为工况，lye 与 drying 为配碱和干燥结果。
    输出　返回产率、排量、经验对照、加热负荷及每吨进油消耗字典。

    沉淀差暂取零。
    """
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
        "wash_oil_kg_h": neutral_oil(s[23]),
        "tag_recovery_pct": 100 * neutral_oil(s[25]) / neutral_oil(s[1]),
        "foots_pct": 100 * flow(s[15]) / mass, "wastewater_pct": 100 * flow(s[23]) / mass,
        "foots_kg_h": flow(s[15]), "wastewater_kg_h": flow(s[23]),
        "vapor_kg_h": flow(s[26]), "tl_pct": tl, "empirical_loss_pct": empirical_loss(tl),
        "ffa_reference_loss_pct": ffa_reference,
        "consumption_kg_t": {k: v / p["feed_t_h"] for k, v in per_tonne.items()},
        "feed_heating_kw": capacity(s[1], p) * (p["acid_temp_c"] - p["feed_temp_c"]) / 3600,
        "separator_heating_kw": (capacity(s[12], p)
                                 * (p["separator_temp_c"] - p["reaction_temp_c"]) / 3600),
    }
