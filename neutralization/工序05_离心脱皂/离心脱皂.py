"""一次离心。分开处理重相分率和皂脚机械夹油。"""

from math import exp, expm1, fsum, isfinite, log1p

from ..公共.组分与物性 import GLYCERIDES, M, PL_PREFIXES, add, flow, neutral_oil


def _separator_conditions(mass_kg_h, p, warnings):
    """功能　把温度、负荷与背压换算为离心修正因子。
    输入　mass_kg_h 为进机量，p 为设备参数，warnings 接收黏度外推提示。
    输出　返回黏度、两相密度、进机量及无量纲负荷因子。

    式 3-48 至 3-51。修正因子以 85 °C、33600 kg/h、380 kPa 为基准。
    """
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
    """功能　逐组分修正一次离心进入皂脚重相的分率。
    输入　p 为参考分率，factor 为负荷因子。
    输出　返回除中性油外各组分的实际重相分率字典。

    用 log1p 和 expm1 避免小分率相减的精度损失。
    """
    group = {
        "NaA": "soap_efficiency",
        "CaPA": "nhp_efficiency", "MgPA": "nhp_efficiency",
        "Ca": "salt_efficiency", "Mg": "salt_efficiency",
        "IM": "impurity_efficiency", "HA": "ffa_entrainment",
    }
    fractions = {}  # 各组分分入皂脚的实际质量分率
    for j in M:
        if j in GLYCERIDES:
            continue
        key = "pl_efficiency" if j.startswith(PL_PREFIXES) else group.get(
            j, "aqueous_efficiency")
        ref = p[key]  # 参考工况下进入重相的分率
        fractions[j] = 1.0 if ref == 1 else -expm1(factor * log1p(-ref))
    return fractions


def _entrained_oil(dry, water, available, p, warnings):
    """功能　按干基、湿基或独立夹带口径计算皂脚机械夹油。
    输入　dry、water、available 分别为非油干物质、水和可用中性油 kg/h，p 为口径和比例，warnings 接收提示。
    输出　返回夹带中性油 kg/h，超出可用量时拒绝计算。

    式 3-52 至 3-54。按一种指定的含油口径反算机械夹油量，单位 kg/h。
    """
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
        raise ValueError("皂脚夹油量 {:.6g} kg/h 超过可用中性油 {:.6g} kg/h，"
                         "请核对含油口径和数值".format(oil, available))
    return oil


def run_primary(s, p, warnings):
    """功能　计算一次离心分流和夹油，按需由皂脚水分反算分水量。
    输入　s 提供 S1、S13 和 S27，p 为分离参数，warnings 接收提示。
    输出　写入 S14 脱皂油与 S15 湿皂脚，返回脱皂率、含油率和分离明细。
    """
    feed = add(s[13], s[27])  # 待脱皂混合物及附加接触水
    result = _separator_conditions(flow(feed), p, warnings)
    fractions = _primary_fractions(p, result["load_factor"])
    foots = {j: feed[j] * r for j, r in fractions.items()}  # 湿皂脚各组分，kg/h
    water = foots["W"]  # 分入皂脚的水，kg/h
    dry = fsum(m for j, m in foots.items() if j != "W")  # 夹带油加入前的非油干物质，kg/h
    available = neutral_oil(feed)
    oil = _entrained_oil(dry, water, available, p, warnings)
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
    # 无分组实测值，三类甘油酯以相同分率夹带，不能再计入非油干物质。
    entrainment = oil / available if available else 0.0
    for name in GLYCERIDES:
        foots[name] = feed[name] * entrainment
    s[15] = foots
    s[14] = {j: feed[j] - foots[j] for j in M}
    total = flow(foots)  # 湿皂脚总量，kg/h
    result.update(
        dry_non_oil_kg_h=dry, moisture_kg_h=water, oil_kg_h=oil,
        soap_efficiency=fractions["NaA"], heavy_fractions=fractions,
        oil_dry_pct=100 * oil / (dry + oil) if dry + oil else None,
        oil_wet_pct=100 * oil / total if total else None,
        tag_loss_through_primary_kg_h=neutral_oil(s[1]) - neutral_oil(s[14]),
    )
    return result
