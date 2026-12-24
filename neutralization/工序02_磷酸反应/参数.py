"""磷酸反应的参数、默认值、单位与边界。None 表示可由输入或模型决定。"""

from ..公共.参数类型 import field, fraction, percent, temp

FIELDS = {
    "acid_pct": percent(55, "磷酸液质量浓度"),
    "acid_excess_pct": field(0, "%理论量", "相对 NHP 等摩尔磷酸的加成"),
    "acid_solution_kg_h": field(None, "kg/h", "实投 S3 磷酸溶液"),
    "acid_temp_c": temp(75, "S2 预热温度"),
    "acid_time_min": field(60, "min", "酸解有效接触时间"),
    # 等摩尔参考点只定义表观动力学初值，日常改变进料时不更新。
    "acid_conversion": fraction(0.90, "45 min 参考酸解转化率"),
    "acid_ref_mmol_kg": field(2.2459528935161854, "mmol/kg", "参考等摩尔负荷，来自主例折百酸量按98换算"),
    "acid_k": field(None, "kg/(mmol·min)", "酸解表观速率常数"),
}
