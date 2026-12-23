"""式 3-48 至 3-75。脱皂、柠檬酸水洗和水洗离心，无回用。

物流按组分质量流率 kg/h 传递。反应进度用 kmol/h，分率用 0 至 1，
仅名称以 _pct 结尾的量使用百分数。各效率和分配系数均需用现场数据标定。
"""

from math import exp, expm1, fsum, isclose, isfinite, log1p

from .chemistry import M, add, flow, react


_PL_PREFIXES = ("PC", "H2PA", "NaPA")  # 含对应的单、双脱酰产物


def _separator_conditions(mass_kg_h, p, warnings):
    """式 3-48 至 3-51。修正因子以 85 °C、33600 kg/h、380 kPa 为基准。"""
    t = p["separator_temp_c"]  # 脱皂离心入口温度，℃
    if mass_kg_h <= 0:
        raise ValueError("脱皂机入口 S13 和 S27 的总流量必须大于零")
    if not 80 <= t <= 90:
        warnings.append("脱皂温度超出 80–90 °C 的黏度插值范围，黏度采用最近端点值。")
    theta = (min(90, max(80, t)) - 80) / 10  # 黏度插值的相对温度位置
    mu = exp((1 - theta) * 2.3253 + theta * 2.2690)  # 油相动力黏度，mPa·s
    mu_ref = exp((2.3253 + 2.2690) / 2)  # 参考温度下油相黏度，mPa·s
    rho_oil = 875 - 0.65 * (t - 85)  # 油相密度，kg/m³
    rho_heavy = 1020 - 0.55 * (t - 85)  # 皂脚相密度，kg/m³
    if rho_heavy <= rho_oil or rho_oil <= 0:
        raise ValueError("脱皂机两相密度不满足重相密度大于油相密度且均为正")
    # 背压对离心负荷的修正指数
    exponent = p["pressure_coefficient"] * (p["backpressure_kpa"] - 380) / 380
    try:
        factor = ((rho_heavy - rho_oil) / 145 * (mu_ref / mu)
                  * (33600 / mass_kg_h) * exp(exponent))
    except OverflowError:
        raise ValueError("背压修正溢出，请检查背压单位和背压系数")
    if not isfinite(factor) or factor <= 0:
        raise ValueError("脱皂机负荷修正因子无效，请检查流量、背压和温度")
    return {
        "feed_kg_h": mass_kg_h,
        "oil_viscosity_mpa_s": mu,
        "oil_density_kg_m3": rho_oil,
        "heavy_density_kg_m3": rho_heavy,
        "load_factor": factor,
    }


def _primary_fractions(p, factor):
    """非 TAG 组分进入 S15 的分率。用 log1p 和 expm1 避免小分率相减。"""
    group = {
        "NaA": "soap_efficiency",
        "CaPA": "nhp_efficiency", "MgPA": "nhp_efficiency",
        "Ca": "salt_efficiency", "Mg": "salt_efficiency",
        "IM": "impurity_efficiency", "HA": "ffa_entrainment",
    }
    fractions = {}  # 各组分分入皂脚的实际质量分率
    for j in M:
        if j == "TAG":
            continue
        key = "pl_efficiency" if j.startswith(_PL_PREFIXES) else group.get(
            j, "aqueous_efficiency")
        ref = p[key]  # 参考工况下进入重相的分率
        fractions[j] = 1.0 if ref == 1 else -expm1(factor * log1p(-ref))
    return fractions


def _entrained_oil(dry, water, available, p, warnings):
    """式 3-52 至 3-54。按一种指定的含油口径反算机械夹油量，单位 kg/h。"""
    basis = p["foots_basis"]  # 干基、湿基或独立夹带率口径
    q = p["foots_oil_pct"] / 100  # 输入含油率或夹带率，转为分率
    if not 0 <= q < 1:
        raise ValueError("皂脚含油或夹带率必须在 0% 至 100% 之间且小于 100%")
    if basis == "entrainment":
        return available * q
    if basis not in ("dry", "wet"):
        raise ValueError("皂脚含油口径须为 dry、wet 或 entrainment")
    other = dry if basis == "dry" else dry + water  # 选定口径下的非中性油质量，kg/h
    if other == 0 and q > 0:
        warnings.append("皂脚指定基准下非油质量为零，含油率无定义，夹油量按零计。")
    oil = q * other / (1 - q)  # 皂脚夹带中性油量，kg/h
    if oil > available:
        raise ValueError("皂脚夹油量 {:.6g} kg/h 超过可用 TAG {:.6g} kg/h，"
                         "请核对含油口径和数值".format(oil, available))
    return oil


def _primary(s, p, warnings):
    """S13 与接触水 S27 进入脱皂机，分成轻相 S14 和湿皂脚 S15。"""
    feed = add(s[13], s[27])  # 待脱皂混合物及附加接触水
    result = _separator_conditions(flow(feed), p, warnings)
    fractions = _primary_fractions(p, result["load_factor"])
    foots = {j: feed[j] * r for j, r in fractions.items()}  # 湿皂脚各组分，kg/h
    water = foots["W"]  # 分入皂脚的水，kg/h
    dry = fsum(m for j, m in foots.items() if j != "W")  # 夹带油加入前的非油干物质，kg/h
    oil = _entrained_oil(dry, water, feed["TAG"], p, warnings)
    # 式 4-05。只释放水的分率，可溶物仍随原有分率走，避免 D 参与循环。
    target = p["foots_moisture_target_pct"]
    if target is not None:
        if feed["W"] <= 0 or dry + oil <= 0:
            raise ValueError("缺少进机水或皂脚干物质，不能反算 S15 水分")
        water = target * (dry + oil) / (100 - target)
        if water > feed["W"] + 1e-9:
            raise ValueError("S15 水分目标需要的水多于进机水")
        water = min(water, feed["W"])
        foots["W"] = water
        fractions["W"] = water / feed["W"]
    foots["TAG"] = oil
    s[15] = foots
    s[14] = {j: feed[j] - foots[j] for j in M}
    total = flow(foots)  # 湿皂脚总量，kg/h
    result.update(
        dry_non_oil_kg_h=dry, moisture_kg_h=water, oil_kg_h=oil,
        soap_efficiency=fractions["NaA"], heavy_fractions=fractions,
        oil_dry_pct=100 * oil / (dry + oil) if dry + oil else None,
        oil_wet_pct=100 * oil / total if total else None,
        tag_loss_through_primary_kg_h=s[1]["TAG"] - s[14]["TAG"],
    )
    return result


def _wash_feeds(s, p):
    """式 3-61 至 3-63。实测流量优先，零值也有效。柠檬酸浓度按无水当量。"""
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
    """式 3-64 至 3-70。原地更新 S18，按余碱、磷酸盐、皂的次序分配酸当量。"""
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
    """式 3-71 至 3-72。分配以 TAG 和水为载体，返回夹带前的各组分水侧分率。"""
    fractions = {
        "TAG": 0.0, "HA": 0.0, "CaPA": 0.0, "MgPA": 0.0,
        "Ca": p["wash_salt_fraction"], "Mg": p["wash_salt_fraction"],
        "IM": p["wash_im_fraction"],
    }
    for j in M:
        if j == "NaA" or j.startswith(_PL_PREFIXES):
            # 当前组分的表观水油分配系数
            k = p["soap_partition"] if j == "NaA" else p["pl_partition"]
            fractions[j] = k * water / (oil + k * water)
        elif j not in fractions:
            fractions[j] = 1.0  # 水、甘油、可溶酸碱及盐
    return fractions


def _water_carry(feed, fractions, p):
    """反算式 3-73。S19 水分 x = f_w W_c / (B + f_w A)，解出水相夹带率。"""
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
    """式 3-71 至 3-75。S28 在水洗离心前加入，S20 与 S29 汇入净排 S23。"""
    feed = add(s[18], s[28])  # 水洗离心进料
    oil, water = feed["TAG"], feed["W"]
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


def run_separation(s, p, warnings):
    """读取 S1、S13、S27 至 S29，写入 S14 至 S23，返回脱皂与水洗诊断量。"""
    primary = _primary(s, p, warnings)
    _wash_feeds(s, p)
    wash = _acidulate(s[18], p)
    wash.update(_wash_split(s, p, warnings))
    wash["water_to_light_ratio"] = flow(s[16]) / flow(s[14])
    return {"primary": primary, "wash": wash}
