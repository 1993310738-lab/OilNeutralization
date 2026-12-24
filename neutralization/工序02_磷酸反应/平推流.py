"""等温平推流反应器。只计算进度，由磷酸调理模块扣减反应物。"""

from math import expm1

REFERENCE_MIN = 45.0  # 旧模型给出参考转化率时的接触时间，非本次停留时间


def extent_mmol_kg(nhp, acid, rate, minutes):
    """功能　解析积分平推流速率方程，单独处理等摩尔极限。
    输入　nhp 与 acid 为入口浓度 mmol/kg 油，rate 为表观系数 kg/(mmol·min)，minutes 为停留时间 min。
    输出　共同反应量，mmol/kg 油，不超过任一反应物。

    沿程方程为 dξ/dt = k(N₀−ξ)(A₀−ξ)。
    """
    low, high = sorted((nhp, acid))
    if not low or not minutes or not rate:
        return 0.0
    delta = high - low  # 两反应物的差沿程不变
    if not delta:
        exposure = rate * low * minutes
        return low * (exposure / (1 + exposure)) if exposure < 1 else low * (1 - 1 / (1 + exposure))
    # 化为非正指数，expm1 避免浓度近等时 1-exp(-x) 的消减误差。
    decay = -expm1(-rate * delta * minutes)
    return min(low, low * (high * decay / (delta + low * decay)))


def solve_acid_pfr(p, nhp_kmol_h, acid_kmol_h):
    """功能　确定表观速率常数，按等温平推流求两种反应物沿程消耗。
    输入　p 提供负荷、温度、时间和动力学参数，nhp_kmol_h 与 acid_kmol_h 为入口摩尔流率。
    输出　返回进出口浓度、摩尔比、速率常数和反应进度 kmol/h，不修改物流。

    表观系数已合并恒温下的混合和传质效应。
    """
    rate = p["acid_k"]
    if rate is None:
        # 等摩尔基准下 X/(1-X)=k C₀ τ。基准转化率为工程假设，待标定。
        x = p["acid_conversion"]
        rate = x / ((1 - x) * p["acid_ref_mmol_kg"] * REFERENCE_MIN)
    scale = 1000 / p["feed_t_h"]  # kmol/h 转 mmol/kg 油
    n, a = nhp_kmol_h * scale, acid_kmol_h * scale
    extent = extent_mmol_kg(n, a, rate, p["acid_time_min"])
    return {
        "acid_k": rate, "nhp_in_mmol_kg": n, "acid_in_mmol_kg": a,
        "acid_ratio": a / n if n else None, "acid_time_min": p["acid_time_min"],
        "acid_temp_c": p["acid_temp_c"], "nhp_out_mmol_kg": n - extent,
        "acid_out_mmol_kg": a - extent,
        "extent_kmol_h": min(nhp_kmol_h, acid_kmol_h, extent / scale),
    }
