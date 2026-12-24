"""离心脱皂的参数、默认值、单位与边界。None 表示可由输入或模型决定。"""

from ..公共.参数类型 import field, fraction, percent, temp

FIELDS = {
    "separator_temp_c": temp(85, "脱皂离心入口温度 TT2512"),
    "backpressure_kpa": field(380, "kPa", "轻相背压，需与参考点同口径"),
    "pressure_coefficient": field(0, "1", "背压对负荷修正的经验系数", low=None),
    "primary_contact_kg_h": field(0, "kg/h", "进入脱皂工艺相的 S27 接触水"),
    "soap_efficiency": fraction(0.970, "参考皂重相分率"),
    "pl_efficiency": fraction(0.980, "可及磷脂参考重相分率"),
    "nhp_efficiency": fraction(0.750, "未解 NHP 参考重相分率"),
    "salt_efficiency": fraction(0.990, "金属磷酸盐参考重相分率"),
    "impurity_efficiency": fraction(0.350, "独立 IM 参考重相分率"),
    "aqueous_efficiency": fraction(0.950, "水及水溶物参考重相分率"),
    "ffa_entrainment": fraction(0.005, "FFA 参考重相分率"),
    "foots_basis": field("dry", "枚举", "dry 干基、wet 湿基或 entrainment 独立夹带率"),
    "foots_oil_pct": percent(39.64, "干基或湿基夹油，独立夹带时是进机中性甘油酯 的百分数"),
    "foots_moisture_target_pct": percent(None, "干基含油已知时由实测皂脚水分反算水的重相分率"),
}
