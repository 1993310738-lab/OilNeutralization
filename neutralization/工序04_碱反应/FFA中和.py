"""MX2506A 与一台 2509 罐的等效稳态 FFA 中和。流量按小时，接触时间按分钟。

求解只读反应物库存。物种的消耗、生成仍由 碱炼反应.neutralize 中的 consume 完成。
"""

from math import expm1, isfinite, log1p


# 基准数据由 公共/参数校验.py 统一校验和传入。这里只保留数值求解容差与迭代上限。
RESIDUAL_TOLERANCE = 1e-13  # 无量纲方程残差容限
MAX_ITERATIONS = 80         # 二分求解最多步数，与反应时间无关


def legacy_conversion(reference, exposure):
    """功能　按相对暴露量换算一级表观转化率，仅用于旧版游离脂肪酸中和模型。
    输入　reference 为参考转化分率，exposure 为相对接触时间或修正后的无量纲暴露量。
    输出　返回目标转化分率，尚未限制可用碱量。
    """
    if exposure == 0:
        return 0.0
    if reference == 1:
        return 1.0
    return -expm1(exposure * log1p(-reference))


def reference_transfer(p):
    """功能　从独立参考点反求单罐综合传质系数。
    输入　p 中的参考转化率、流量、时间、余碱与半饱和浓度。
    输出　返回参考传质系数 min⁻¹，参考供碱不足时拒绝反算。
    """
    x_ref = p["ffa_conversion"]  # 假设的参考转化率，分率
    q_ref = p["ref_lye_m3_h"]   # 参考碱液体积流量，m³/h
    remaining = p["ref_base_kmol_h"] - p["ref_ffa_kmol_h"] * x_ref  # 反应后余碱，kmol/h
    if remaining <= 0:
        raise ValueError("参考可用碱量无法支持给定的参考转化率，请核对同一时段的基准数据")
    c_ref = remaining / q_ref  # 参考余碱浓度，kmol/m³
    f_ref = c_ref / (p["ref_kb_kmol_m3"] + c_ref)  # 参考供碱因子，无量纲
    contact = p["ref_time_min"] * q_ref / p["ref_oil_m3_h"] * f_ref  # 有效接触项，min
    return x_ref / (1 - x_ref) / contact


def mixing_intensity(p):
    """功能　优先取手动倍率，否则按单位进油量电流修正或回退到参考值。
    输入　p 中的进油量、电流、参考负荷、指数和可选手动倍率。
    输出　返回混合倍率与来源标记组成的二元组。

    电流按湿基进油量归一，仅表示相对负荷，不把 A 当作 kW。
    指数作用一次，不再另乘转速、压力、粒径或功率修正。
    """
    # 电流与进油量来自工况。混合指数是待标定参数，反应罐搅拌按固定工况处理。
    # - 电流增大，处理量不变，混合强度增大。
    # - 电流不变，处理量增大，单位处理量对应的混合强度降低。
    # \[
    # G=
    # \left(
    # \frac{I/I_{\mathrm{ref}}}
    # {L/L_{\mathrm{ref}}}
    # \right)^\alpha
    # \]
    if p["mixing_factor"] is not None:
        return p["mixing_factor"], "specified"
    if p["nano_current_a"] is None:
        return 1.0, "reference"
    # 单位进油量对应的电流与基准之比，无量纲。
    relative_load = (p["nano_current_a"] / p["ref_current_a"]) * (p["ref_feed_t_h"] / p["feed_t_h"])
    return relative_load ** p["mixing_exponent"], "current_proxy"


def _bisect(ffa, base, q_b, da, kb):
    """功能　在计量上限内二分求解供碱与转化率耦合的稳态方程。
    输入　ffa、base 为入口脂肪酸及可用碱 kmol/h，q_b 为碱液 m³/h，da 为达姆科勒数，kb 为半饱和浓度 kmol/m³。
    输出　返回中和转化分率与迭代次数，未收敛时报错。

    约束方程为 x = Da·f(x)·(1−x)。
    """
    # ffa、base 为入口脂肪酸、可用碱（kmol/h），q_b 为碱液体积流量（m³/h）。
    # da 为供碱充分时的达姆科勒数，kb 为半饱和浓度（kmol/m³）。
    if min(ffa, base, q_b, da) <= 0:
        return 0.0, 0
    lo, hi = 0.0, min(1.0, base / ffa)  # 可行转化率下限和计量上限
    for step in range(1, MAX_ITERATIONS + 1):
        x = 0.5 * (lo + hi)  # 本轮试算转化率
        c = max(base - ffa * x, 0.0) / q_b  # 试算余碱浓度，kmol/m³
        residual = x - da * (c / (kb + c)) * (1 - x)
        if abs(residual) <= RESIDUAL_TOLERANCE or x == lo or x == hi:
            return x, step
        if residual < 0:
            lo = x
        else:
            hi = x
    raise ArithmeticError("FFA 稳态中和方程未收敛，请检查流量与传质参数")


def solve_ffa_cstr(p, oil_kg_h, lye, ffa_in, available):
    """功能　结合碱油体积比、混合倍率和有效余碱求单罐反应进度。
    输入　p 为动力学参数，oil_kg_h 为酸调理油流量，lye 为配碱结果，ffa_in 与 available 分别为脂肪酸和余碱 kmol/h。
    输出　返回反应进度、计量上限、传质和求解诊断，不在此扣碱。
    """
    # 1. 计算体积比,为了描述碱液分散到油相后所能形成的接触面积。
    q_o = oil_kg_h / p["oil_density_kg_m3"]  # 酸调理油体积流量，m³/h
    q_b = lye["solution_l_h"] / 1000.0      # 工作碱液体积流量，m³/h（含可选独立预配碱）

    # 2. 计算混合强度
    g, source = mixing_intensity(p)  # 混合倍率与来源，倍率无量纲

    # 3. 计算综合传质能力，da表示综合传质能力，k是综合传质系数。
    # 所以能力= 系数 * 接触时间 * （体积比） * 混合强度
    k = p["ffa_k_mix_ref_min"]  # 直接指定的综合传质系数，min⁻¹
    if k is None:
        k = reference_transfer(p)  # 未直接指定才反算，不用本次工况重新标定
    da = k * p["reaction_time_min"] * (q_b / q_o) * g
    if not isfinite(da):
        raise ValueError("传质参数超出数值范围")
    kb = p["ffa_kb_kmol_m3"]  # 本次余碱半饱和浓度，kmol/m³
    # x 是本次计算转化率，steps 是数值迭代次数。
    x, steps = _bisect(ffa_in, available, q_b, da, kb)
    extent = min(ffa_in * x, available)  # 实际中和反应进度，kmol/h
    c = (available - extent) / q_b if q_b else 0.0  # 本步余碱浓度，kmol/m³
    f = c / (kb + c)  # 有效供碱因子，分率
    # 仅用于诊断。饱和供碱极限与实际解不同，不能再次消耗 NaOH。
    saturated = da / (1 + da)
    return {
        "oil_m3_h": q_o, "lye_m3_h": q_b, "phase_ratio": q_b / q_o,
        "mixing_factor": g, "mixing_source": source, "k_mix_ref_min": k,
        "available_naoh_kmol_h": available, "ffa_in_kmol_h": ffa_in,
        "effective_naoh_kmol_m3": c, "base_factor": f, "da_max": da,
        "saturated_conversion": saturated,
        "stoich_ceiling": min(1.0, available / ffa_in) if ffa_in else None,
        "extent_kmol_h": extent, "iterations": steps,
        "residual": x - da * f * (1 - x) if ffa_in else None,
    }
