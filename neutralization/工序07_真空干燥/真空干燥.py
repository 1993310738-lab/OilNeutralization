"""XH2516 预热与 DR2517 真空干燥。式 3-76 至 3-85，步骤 13 至 15。

质量流率 kg/h，温度 °C，热负荷 kW，压力为 kPa 绝压。水和水蒸气的焓
均以 0 °C 液水为基准。定比热、定蒸气焓近似下显式求解，不拟合真空度。
"""

from math import isfinite

from ..公共.组分与物性 import add, flow, capacity


def _evaporate(s, p, warnings):
    """功能　按预设蒸发分率或成品水分目标计算除水量。
    输入　s 提供 S19 湿油，p 为干燥参数，warnings 接收目标不可达提示。
    输出　写入 S24 至 S26，返回蒸发量 kg/h 和蒸发分率，无水时分率为 None。

    式 3-76 至 3-80。S24 仅升温，S26 只带走水，其他组分全进 S25。
    """
    s[24] = add(s[19])
    water = s[24]["W"]  # 干燥前水量，kg/h
    dry = flow(s[24]) - water  # 非水组分质量流量，kg/h
    if dry <= 0:
        raise ValueError("S24 无干物质，不能定义中和油出口")
    target = p["product_moisture_target_pct"]  # 指定的成品水分，%
    if target is None:
        vapor = water * p["evaporation_fraction"]  # 按设定蒸发分率计算的蒸出水量，kg/h
    else:
        # 产品水分是湿基百分数。若已满足上限，不以补水凑出目标值。
        fraction = target / 100
        required_water = dry * fraction / (1 - fraction)  # 达到目标水分所需保留的水，kg/h
        vapor = max(0.0, water - required_water)
        if required_water > water + 1e-10:
            warnings.append("S24 已比目标更干，S26 取零。干燥器不能补水达到指定水分。")
    if water == 0:
        warnings.append("S24 无进水，蒸发量为零，蒸发分率无定义。")
    s[25] = add(s[24])
    s[25]["W"] -= vapor
    s[26] = add({"W": vapor})
    return vapor, vapor / water if water else None


def run_drying(s, p, warnings):
    """功能　完成预热、蒸发、热回收及干燥能量核算。
    输入　s 提供 S19 湿油，p 为温压、物性与供热参数，warnings 收集适用性提示。
    输出　更新 S24 至 S26，返回成品温度、蒸发量、热负荷、等效蒸汽和能量差。

    实测罐温仅作热量核对。steam_kg_h 只含预热器等效蒸汽。罐内外供热
    的热源未指定，另列全部由同条件蒸汽提供时的折算量，均不计入物料。
    """
    vapor, fraction = _evaporate(s, p, warnings)
    c_in, c_out = capacity(s[24], p), capacity(s[25], p)  # kJ/(h·K)
    t_in = p["preheat_temp_c"]  # 干燥器入口温度，℃
    cw = p["water_cp"]  # 液态水比热，kJ/(kg·K)
    hv = p["vapor_enthalpy_kj_kg"]  # 水蒸气比焓，kJ/kg
    supplied, loss = p["dryer_heat_kw"], p["dryer_loss_kw"]

    # 式 3-81、3-84。仅扣 XH2516 实际可用的回收热，负显热表示需冷却。
    preheat = c_in * (t_in - p["wash_temp_c"]) / 3600  # 湿油预热负荷，kW
    recovered = min(p["recovered_heat_kw"], max(0.0, preheat))  # 实际利用的回收热量，kW
    if preheat < 0:
        warnings.append("XH2516 出口温度低于入口，需要冷却，预热蒸汽取零。")
    if recovered < p["recovered_heat_kw"]:
        warnings.append("XH2516 回收热超过预热需求，仅抵扣所需显热。")
    # 每千瓦加热负荷折算的蒸汽流量，kg/h
    kg_h_per_kw = 3600 / (p["heating_efficiency"] * p["steam_delta_h_kj_kg"])
    steam = max(0.0, preheat - recovered) * kg_h_per_kw  # 预热器所需蒸汽量，kg/h
    dryer_steam = supplied * kg_h_per_kw  # 罐内外部供热折合蒸汽量，kg/h

    # 式 3-82、3-83、3-85 和 4-07、4-08。罐内蒸发热优先由湿油降温承担。
    def net_heat(temp):
        """功能　计算给定出口温度对应的干燥器净热负荷。
        输入　temp 为出口温度 °C，读取外层热容、入口温度、蒸发量及焓。
        输出　返回净热负荷 kW，正值表示需要供热。
        """
        return (c_in * (temp - t_in) + vapor * (hv - cw * temp)) / 3600

    if c_out <= 0:
        raise ValueError("S25 热容流率必须为正，无法求干燥出口温度")
    # 由能量衡算得到的干燥出口温度，℃
    t_out = (c_in * t_in + 3600 * (supplied - loss) - vapor * hv) / c_out
    if not isfinite(t_out) or t_out <= -273.15:
        raise ValueError("干燥能量不可行，请核对蒸发量、罐内供热和散热")
    if vapor and (t_out <= 0 or hv <= cw * t_out):
        raise ValueError("干燥能量不可行，计算温度或汽化焓超出液水蒸发模型范围")
    pressure = p["dryer_pressure_kpa"]  # 干燥器绝压，kPa
    if vapor and hv == 2670 and (abs(pressure - 6) > 1 or abs(t_out - 92) > 5):
        # 仅为提示查表的工程阈值，不代表物性精度或设备操作限值。
        warnings.append("干燥温压偏离 6 kPa(a)、92 °C，须核对汽相状态及蒸气焓。"
                        "定蒸发率模型不预测真空变化对产品水分的影响。")

    observed = p["dryer_observed_temp_c"]  # 用于独立核对能量的实测出口温度，℃
    observed_net = net_heat(observed) if observed is not None else None
    return {
        "outlet_temp_c": t_out,
        "pressure_kpa": pressure,
        "evaporation_kg_h": vapor,
        "evaporation_fraction": fraction,
        "preheat_kw": preheat,
        "recovered_heat_used_kw": recovered,
        "steam_kg_h": steam,
        "dryer_steam_equivalent_kg_h": dryer_steam,
        "total_steam_equivalent_kg_h": steam + dryer_steam,
        "evaporation_kw": vapor * (hv - cw * t_out) / 3600,
        "dryer_net_kw": net_heat(t_out),
        "energy_residual_kw": net_heat(t_out) + loss - supplied,
        "observed_net_kw": observed_net,
        "observed_residual_kw": observed_net + loss - supplied if observed is not None else None,
    }
