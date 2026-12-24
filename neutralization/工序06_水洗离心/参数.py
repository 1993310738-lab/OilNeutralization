"""水洗离心的参数、默认值、单位与边界。None 表示可由输入或模型决定。"""

from ..公共.参数类型 import field, fraction, percent, temp

FIELDS = {
    "wash_water_pct": field(5.48, "%进油", "新鲜洗水比"),
    "wash_water_kg_h": field(None, "kg/h", "实投 S16 洗水"),
    "wash_contact_kg_h": field(0, "kg/h", "进入水洗分配的 S28 接触水"),
    "citric_kg_t": field(1.5, "kg/t", "柠檬酸工作液吨耗"),
    "citric_solution_kg_h": field(None, "kg/h", "实投 S17 柠檬酸液"),
    "citric_pct": percent(5, "柠檬酸液无水酸质量浓度"),
    "citric_equivalents": field(2, "mol/mol", "每摩尔柠檬酸有效酸当量", high=3),
    "acidulation_fraction": fraction(0.80, "可酸化的钠皂比例上限"),
    "soap_partition": field(45, "1", "按水和油载体定义的皂分配系数"),
    "pl_partition": field(20, "1", "可及磷脂有效分配系数"),
    "wash_salt_fraction": fraction(0.80, "无机悬浮盐分到水侧的比例"),
    "wash_im_fraction": fraction(0.35, "IM 分到水侧的比例"),
    "wash_oil_loss": fraction(0.0001, "油侧进入重相的分率"),
    "wash_water_carry": fraction(0.05, "水侧进入轻相的分率"),
    "wet_oil_target_pct": percent(None, "若给定则用 S19 水分反求水相夹带"),
    "wash_temp_c": temp(87, "洗后湿油温度 TT2514"),
}
