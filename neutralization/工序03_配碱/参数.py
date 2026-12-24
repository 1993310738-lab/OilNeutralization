"""配碱的参数、默认值、单位与边界。None 表示可由输入或模型决定。"""

from ..公共.参数类型 import field, fraction, percent, temp

FIELDS = {
    # 配方估算专用，不能作为工序 04 的实际酯键转化率。
    "pl_reserve_fraction": fraction(0.01, "配方磷脂酯键耗碱预留比例"),
    "stock_pct": percent(32, "原碱 NaOH 质量浓度"),
    "working_pct": percent(9.49, "配方工作液 NaOH 质量浓度"),
    "excess_naoh_pct": field(0.005, "%进油", "纯 NaOH 超量占湿基进油百分数，可指定欠量", low=-100),
    "lye_stock_kg_h": field(None, "kg/h", "实投 S7 原碱液，须同时给 S8"),
    "dilution_water_kg_h": field(None, "kg/h", "实投 S8 配碱水，须同时给 S7"),
    "premix_kg_h": field(0, "kg/h", "独立 S10 预配碱，仅与实投 S7、S8 同用"),
    "premix_pct": percent(9.49, "S10 的 NaOH 质量浓度"),
    "lye_density_kg_m3": field(1103, "kg/m³", "工作碱液密度，近 9.5% 参考"),
    "lye_temp_c": temp(25, "工作碱液温度"),
}
