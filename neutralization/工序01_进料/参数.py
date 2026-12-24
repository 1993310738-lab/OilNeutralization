"""进料的参数、默认值、单位与边界。None 表示可由输入或模型决定。"""

from ..公共.参数类型 import field, fraction, percent, temp

FIELDS = {
    "feed_t_h": field(None, "t/h", "湿基进油量"),
    "ffa_pct": percent(None, "油酸计游离脂肪酸，与加酸前酸价二选一"),
    "acid_value": field(None, "mg KOH/g", "加酸前总酸价"),
    "other_acid_value": field(0, "mg KOH/g", "非 FFA 贡献的酸价"),
    "phosphorus_ppm": field(None, "mg P/kg", "进油总磷，当前按有机磷分型"),
    "moisture_pct": percent(None, "进油水分，使用 M&V 时假设失重全为水"),
    "impurities_pct": percent(None, "与各脂质不重叠的独立杂质"),
    "feed_temp_c": temp(30, "进油温度"),
    "nhp_p_ppm": field(None, "mg P/kg", "非水化磷脂磷独立估计值"),
    "nhp_fraction": fraction(None, "有机磷中的非水化部分"),
    "acid_per_p": field(1.7, "kg/kg P", "工厂折百磷酸与总磷质量比"),
    "calcium_fraction": fraction(1, "金属磷脂中的 CaPA 摩尔比例，其余为 MgPA"),
}
