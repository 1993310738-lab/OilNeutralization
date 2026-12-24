"""洗涤、皂酸解、二次离心与净废水排出。无回用。"""

from math import fsum, isclose

from ..公共.组分与物性 import GLYCERIDES, M, PL_PREFIXES, add, flow, neutral_oil, react


def _wash_feeds(s, p):
    """功能　确定新鲜洗水和柠檬酸溶液用量，形成洗涤混合物。
    输入　s 提供 S1 和 S14，p 为实投量、吨耗或配方浓度。
    输出　原地写入 S16 洗水、S17 柠檬酸液及 S18 混合物，无返回值。

    式 3-61 至 3-63。实测流量优先，零值也有效。柠檬酸浓度按无水当量。
    """
    feed = flow(s[1])
    water = p["wash_water_kg_h"]  # 新鲜洗涤水，kg/h
    if water is None:
        water = feed * p["wash_water_pct"] / 100
    solution = p["citric_solution_kg_h"]  # 柠檬酸工作液，kg/h
    if solution is None:
        solution = feed * p["citric_kg_t"] / 1000
    acid = solution * (p["citric_pct"] / 100)  # 无水柠檬酸当量，kg/h
    s[16] = add({"W": water})
    s[17] = add({"W": solution - acid, "C0": acid})
    s[18] = add(s[14], s[16], s[17])


def _acidulate(mix, p):
    """功能　按余碱、磷酸盐、钠皂顺序分配柠檬酸当量。
    输入　mix 为 S18 混合物，p 为酸当量数和可酸化比例。
    输出　原地更新 S18，返回各步耗酸和再生脂肪酸的摩尔流率。

    式 3-64 至 3-70。原地更新 S18，按余碱、磷酸盐、皂的次序分配酸当量。
    """
    citric = mix["C0"] / M["C0"]  # 柠檬酸流量，kmol/h
    capacity = citric * p["citric_equivalents"]  # 每小时可用的酸当量，kmol/h
    base = min(capacity, mix["B"] / M["B"])  # 用于中和余碱的酸当量，kmol/h
    phosphate = min(capacity - base, mix["P2"] / M["P2"])  # 用于转化磷酸盐的酸当量，kmol/h
    # 实际酸解的皂量，kmol/h
    soap = min(capacity - base - phosphate,
               p["acidulation_fraction"] * mix["NaA"] / M["NaA"])
    react(mix, {"B": -1, "W": 1}, base)
    react(mix, {"P2": -1, "P1": 1}, phosphate)
    react(mix, {"NaA": -1, "HA": 1}, soap)
    # 每次交换一个 Na 与一个 H，依次累计柠檬酸一钠、二钠、三钠的生成量。
    used = base + phosphate + soap  # 消耗的总酸当量，kmol/h
    for j in range(3):
        extent = min(citric, max(0.0, used - j * citric))
        react(mix, {"C" + str(j): -1, "C" + str(j + 1): 1}, extent)
    return {
        "citric_kmol_h": citric,
        "acid_capacity_kmol_eq_h": capacity,
        "base_neutralized_kmol_h": base,
        "phosphate_converted_kmol_h": phosphate,
        "soap_to_acid_kmol_h": soap,
        "acid_used_kmol_eq_h": used,
    }


def _water_fractions(oil, water, p):
    """功能　按油水载体量和分配系数计算进入水相的比例。
    输入　oil 和 water 为中性油及水流量 kg/h，p 为分配参数。
    输出　返回考虑机械夹带前各组分的水相分率字典。

    式 3-71 至 3-72。分配以中性甘油酯和水为载体，返回夹带前的各组分水侧分率。
    """
    fractions = {
        **dict.fromkeys(GLYCERIDES, 0.0), "HA": 0.0, "CaPA": 0.0, "MgPA": 0.0,
        "Ca": p["wash_salt_fraction"], "Mg": p["wash_salt_fraction"],
        "IM": p["wash_im_fraction"],
    }
    for j in M:
        if j == "NaA" or j.startswith(PL_PREFIXES):
            # 当前组分的表观水油分配系数
            k = p["soap_partition"] if j == "NaA" else p["pl_partition"]
            fractions[j] = k * water / (oil + k * water)
        elif j not in fractions:
            fractions[j] = 1.0  # 水、甘油、可溶酸碱及盐
    return fractions


def _water_carry(feed, fractions, p):
    """功能　按湿油目标水分反算夹带，未给目标时使用预设分率。
    输入　feed 为水洗离心进料，fractions 为组分水相分率，p 为水分目标和油损参数。
    输出　返回轻相夹带水相的分率，超出可达范围时报错。

    反算式 3-73 中，湿油水分 x = f_w W_c / (B + f_w A)。
    """
    if p["wet_oil_target_pct"] is None:
        return p["wash_water_carry"]
    x = p["wet_oil_target_pct"] / 100  # 目标湿油水分质量分数
    # A 是整个水相，B 是去掉油损后的油相，均为 kg/h，均包含各自溶质。
    aqueous = fsum(feed[j] * fractions[j] for j in M)  # 夹带前水相质量流量，kg/h
    retained = (1 - p["wash_oil_loss"]) * fsum(
        feed[j] * (1 - fractions[j]) for j in M)
    # 水相全部进入轻相时达到水分上限。先比较原始水分，避免在边界放大舍入差。
    maximum = feed["W"] / (retained + aqueous)
    if isclose(x, maximum, rel_tol=1e-15):
        return 1.0
    if x > maximum:
        raise ValueError("S19 水分目标超过可达上限 {:.8g}%".format(100 * maximum))
    denominator = feed["W"] - x * aqueous
    carry = x * retained / denominator  # 反算的水相进入轻相分率
    if not 0 <= carry <= 1:
        raise ValueError("S19 水分目标要求的水相夹带率 {:.6g} 超出 0 至 1".format(carry))
    return carry


def _wash_split(s, p, warnings):
    """功能　分配水洗离心两相并汇总外排废水。
    输入　s 提供 S14、S18、S28、S29，p 为分配参数，warnings 接收无水提示。
    输出　写入 S19 至 S23，返回载体量、分配率、夹带率与水洗表观脱皂率。

    式 3-71 至 3-75。S28 在水洗离心前加入，S20 与 S29 汇入净排 S23。
    """
    feed = add(s[18], s[28])  # 水洗离心进料
    oil, water = neutral_oil(feed), feed["W"]
    if oil <= 0:
        raise ValueError("水洗离心入口无中性油载体，请核对皂脚夹油量")
    if water == 0:
        if p["wet_oil_target_pct"] not in (None, 0):
            raise ValueError("水洗离心入口无水，无法满足非零 S19 水分目标")
        warnings.append("水洗离心入口无水，跳过水洗分配及两相夹带。")
        s[19], s[20] = feed, add()
        carry, soap_fraction = 0.0, 0.0
    else:
        fractions = _water_fractions(oil, water, p)
        carry = _water_carry(feed, fractions, p)  # 水相夹带进油的分率
        soap_fraction = fractions["NaA"]
        keep = 1 - p["wash_oil_loss"]  # 油侧保留在轻相的分率
        s[19] = {j: feed[j] * ((1 - r) * keep + r * carry)
                 for j, r in fractions.items()}
        s[20] = {j: feed[j] - s[19][j] for j in M}
    s[21], s[22] = add(), add()
    s[23] = add(s[20], s[29])
    soap_in = s[14]["NaA"]  # 洗前脱皂油带入的皂，kg/h
    return {
        "water_carrier_kg_h": water,
        "oil_carrier_kg_h": oil,
        "soap_water_fraction": soap_fraction,
        "water_carry": carry,
        "apparent_soap_efficiency": 1 - s[19]["NaA"] / soap_in if soap_in else None,
    }


def run_wash(s, p, warnings):
    """功能　串联洗涤液计量、柠檬酸反应和二次离心。
    输入　s 提供 S1、S14、S28 和 S29，p 为水洗参数，warnings 接收提示。
    输出　更新 S16 至 S23，返回洗水比、酸耗、皂分配和夹带明细。
    """
    _wash_feeds(s, p)
    wash = _acidulate(s[18], p)
    wash.update(_wash_split(s, p, warnings))
    wash["water_to_light_ratio"] = flow(s[16]) / flow(s[14])
    return wash
