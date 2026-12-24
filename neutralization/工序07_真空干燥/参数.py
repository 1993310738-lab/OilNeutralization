"""真空干燥的参数、默认值、单位与边界。None 表示可由输入或模型决定。"""

from ..公共.参数类型 import field, fraction, percent, temp

FIELDS = {
    "preheat_temp_c": temp(95, "干燥前温度 TT2516"),
    "dryer_pressure_kpa": field(6, "kPa(a)", "真空干燥绝压，用于物性适用性检查"),
    "dryer_observed_temp_c": temp(None, "实测干燥温度，仅核对热量"),
    "evaporation_fraction": fraction(0.83, "水蒸发分率"),
    "product_moisture_target_pct": percent(None, "若给定则用 S25 水分反求蒸发量"),
    "vapor_enthalpy_kj_kg": field(2670, "kJ/kg", "蒸出水蒸气比焓，约 6 kPa(a)、92 °C"),
    "dry_cp": field(2.0, "kJ/(kg·K)", "非水组分平均比热"),
    "water_cp": field(4.18, "kJ/(kg·K)", "液态水比热"),
    "steam_delta_h_kj_kg": field(2133, "kJ/kg", "加热蒸汽至凝水可用焓差"),
    "heating_efficiency": fraction(0.90, "加热有效率"),
    "recovered_heat_kw": field(0, "kW", "XH2516 已回收热量"),
    "dryer_heat_kw": field(0, "kW", "罐内外部供热"),
    "dryer_loss_kw": field(0, "kW", "干燥罐散热"),
}
