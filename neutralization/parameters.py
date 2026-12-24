"""统一管理输入名称、单位、模型初值和边界。日常计算与历史标定共用。"""

from math import isfinite
from collections import namedtuple

from .chemistry import AV_TO_FFA

Field = namedtuple("Field", "default unit label low high")


def field(value, unit, label, low=0, high=None):
    return Field(value, unit, label, low, high)


def fraction(value, label):
    return field(value, "0–1", label, high=1)


def percent(value, label):
    return field(value, "%", label, high=100)


def temp(value, label):
    return field(value, "°C", label, low=-273.15)


# 反算和当次求解共用的余碱半饱和浓度初值，kmol/m³，工程假设待标定。
REFERENCE_KB = 0.05

# None 表示外部指定或由模型求解。原料性质没有隐含的工厂默认值。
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
    "acid_pct": percent(55, "磷酸液质量浓度"),
    "acid_excess_pct": field(0, "%理论量", "相对 NHP 等摩尔磷酸的加成"),
    "acid_solution_kg_h": field(None, "kg/h", "实投 S3 磷酸溶液"),
    "acid_temp_c": temp(75, "S2 预热温度"),
    "acid_time_min": field(60, "min", "酸解有效接触时间"),
    # 等摩尔参考点只定义表观动力学初值，日常改变进料时不更新。
    "acid_conversion": fraction(0.90, "45 min 参考酸解转化率"),
    "acid_ref_mmol_kg": field(2.2459528935161854, "mmol/kg", "参考等摩尔负荷，来自主例折百酸量按98换算"),
    "acid_k": field(None, "kg/(mmol·min)", "酸解表观速率常数"),
    "stock_pct": percent(32, "原碱 NaOH 质量浓度"),
    "working_pct": percent(9.49, "配方工作液 NaOH 质量浓度"),
    "excess_naoh_pct": field(0.005, "%进油", "纯 NaOH 超量占湿基进油百分数，可指定欠量", low=-100),
    "lye_stock_kg_h": field(None, "kg/h", "实投 S7 原碱液，须同时给 S8"),
    "dilution_water_kg_h": field(None, "kg/h", "实投 S8 配碱水，须同时给 S7"),
    "premix_kg_h": field(0, "kg/h", "独立 S10 预配碱，仅与实投 S7、S8 同用"),
    "premix_pct": percent(9.49, "S10 的 NaOH 质量浓度"),
    "lye_density_kg_m3": field(1103, "kg/m³", "工作碱液密度，近 9.5% 参考"),
    "lye_temp_c": temp(25, "工作碱液温度"),
    "alkali_inlet_c": temp(76, "加碱前油温 S6"),
    "reaction_temp_c": temp(76, "有效反应温度，不使用离心前 TT2512"),
    "reaction_time_min": field(5, "min", "碱反应有效接触时间"),
    "ffa_model": field("cstr", "枚举", "cstr 单罐传质中和，legacy 旧时间模型"),
    # 固定参考工况为 2026-05-04 08:00。以下两项为现场实测，与当次输入独立。
    "ref_feed_t_h": field(33.108177534490814, "t/h", "参考进油量"),
    "ref_current_a": field(118.31384699046615, "A", "参考纳米中和电流"),
    # 同一时段物料衡算得到的体积流量和摩尔流量。
    "ref_oil_m3_h": field(37.63798526005981, "m³/h", "参考酸调理油体积流量"),
    "ref_lye_m3_h": field(0.4461274126044455, "m³/h", "参考碱液体积流量"),
    "ref_ffa_kmol_h": field(1.0080091436786502, "kmol/h", "参考入口游离脂肪酸"),
    "ref_base_kmol_h": field(1.09365081101881, "kmol/h", "参考可用氢氧化钠"),
    # 反算综合传质系数的工程假设，待标定。参考转化率与本次计算结果分开。
    "ref_time_min": field(5, "min", "反算传质系数的参考接触时间"),
    "ref_kb_kmol_m3": field(REFERENCE_KB, "kmol/m³", "反算用余碱半饱和浓度"),
    "ffa_conversion": fraction(0.97, "参考中和转化率，单罐模型仅用于反算传质系数"),
    # 本次工况可以单独改变传质系数、供碱响应或混合条件。
    "ffa_k_mix_ref_min": field(None, "min⁻¹", "参考综合传质系数，省略则由参考转化率反算"),
    "ffa_kb_kmol_m3": field(REFERENCE_KB, "kmol/m³", "余碱半饱和浓度，默认-待标定"),
    "oil_density_kg_m3": field(880, "kg/m³", "S6 油相参考密度，默认-待标定"),
    "nano_current_a": field(None, "A", "正常投运 MX2506A 的电流，中位数或稳态值"),
    "mixing_factor": field(None, "1", "直接给综合混合倍率，和电流二选一，均缺时取 1"),
    "mixing_exponent": field(0.30, "1", "单位进油负荷的相对电流指数，默认-待标定"),
    "ester_conversion": fraction(0.01, "可及磷脂酯键目标转化率"),
    "tag_conversion": fraction(0.0001, "参考状态的 TAG 转化率"),
    "tag_temp_factor_k": field(2500, "K", "副皂化经验温度系数"),
    "tag_concentration_power": field(1, "1", "副皂化浓度指数"),
    "tag_excess_power": field(1, "1", "副皂化超量指数"),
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
    "foots_oil_pct": percent(39.64, "干基或湿基夹油，独立夹带时是进机 TAG 的百分数"),
    "foots_moisture_target_pct": percent(None, "干基含油已知时由实测皂脚水分反算水的重相分率"),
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

# 实测值与对应配方不能同时输入，报告也用此表标识未采用的默认值。
ALTERNATIVES = (
    ("acid_solution_kg_h", ("acid_excess_pct",)),
    ("lye_stock_kg_h", ("excess_naoh_pct", "working_pct")),
    ("wash_water_kg_h", ("wash_water_pct",)),
    ("citric_solution_kg_h", ("citric_kg_t",)),
    ("wet_oil_target_pct", ("wash_water_carry",)),
    ("product_moisture_target_pct", ("evaporation_fraction",)),
)

REQUIRED = ("feed_t_h", "phosphorus_ppm", "moisture_pct", "impurities_pct")
POSITIVE = ("acid_ref_mmol_kg", "ref_feed_t_h", "ref_current_a", "ref_oil_m3_h", "ref_lye_m3_h",
            "ref_ffa_kmol_h", "ref_base_kmol_h", "ref_time_min", "ref_kb_kmol_m3",
            "feed_t_h", "acid_pct", "stock_pct", "working_pct", "lye_density_kg_m3",
            "oil_density_kg_m3", "ffa_kb_kmol_m3", "mixing_factor", "nano_current_a",
            "dryer_pressure_kpa", "vapor_enthalpy_kj_kg", "dry_cp", "water_cp",
            "steam_delta_h_kj_kg", "heating_efficiency")


def _check_number(name, x, spec):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(x):
        raise ValueError("{} 必须是有限数值，单位 {}".format(name, spec.unit))
    if spec.low is not None and x < spec.low or spec.high is not None and x > spec.high:
        raise ValueError("{} 超出取值范围，单位 {}".format(name, spec.unit))
    if name in POSITIVE and x <= 0 or spec.unit == "°C" and x <= -273.15:
        raise ValueError("{} 必须大于物理下限".format(name))


def resolve(case: dict) -> dict:
    """校验平铺输入，填充工程初值。既不修改调用方字典，也不混用投料路径。"""
    if not isinstance(case, dict):
        raise ValueError("输入应为字典")
    unknown = set(case) - set(FIELDS)
    if unknown:
        raise ValueError("未定义的参数 " + ", ".join(sorted(map(str, unknown))))
    p = {}
    for key, spec in FIELDS.items():
        x = case.get(key, spec.default)
        if key == "ffa_model":
            if x not in ("cstr", "legacy"):
                raise ValueError("ffa_model 仅支持 cstr / legacy")
        elif key == "foots_basis":
            if x not in ("dry", "wet", "entrainment"):
                raise ValueError("foots_basis 仅支持 dry / wet / entrainment")
        elif x is None:
            if key in REQUIRED or spec.default is not None:
                raise ValueError("缺少参数 " + key)
        else:
            _check_number(key, x, spec)
        p[key] = x

    if p["nhp_p_ppm"] is not None and p["nhp_fraction"] is not None:
        raise ValueError("非水化磷脂磷独立估计值与非水化分率只能填一项")
    if p["acid_k"] is not None and ("acid_conversion" in case or "acid_ref_mmol_kg" in case):
        raise ValueError("直接给定酸解速率常数时不能同时指定反算基准")
    if p["acid_k"] is None and p["acid_conversion"] == 1:
        raise ValueError("有限速率的参考酸解转化率必须小于 1")

    if p["ffa_model"] == "cstr":
        if p["ffa_conversion"] == 1:
            raise ValueError("有限传质不能以 100% 为参考，计量上限检查请使用 legacy")
        if p["ffa_k_mix_ref_min"] is not None and "ffa_conversion" in case:
            raise ValueError("直接给传质系数与给参考转化率只能选一项")
        if p["nano_current_a"] is not None and p["mixing_factor"] is not None:
            raise ValueError("nano_current_a 与 mixing_factor 不可同时指定")
    if p["acid_value"] is not None:
        av = p["acid_value"] - p["other_acid_value"]
        if av < 0:
            raise ValueError("非 FFA 酸价大于总酸价")
        calculated = av * AV_TO_FFA
        if p["ffa_pct"] is None:
            p["ffa_pct"] = calculated
        elif abs(p["ffa_pct"] - calculated) > 0.005 * (1 + AV_TO_FFA):
            raise ValueError("酸价和 FFA 超出两位小数联合舍入差，请核对口径")
    elif p["ffa_pct"] is None or p["other_acid_value"]:
        raise ValueError("请给 ffa_pct 或 acid_value，其他酸度必须与酸价同报")

    paired = p["lye_stock_kg_h"] is not None
    if paired != (p["dilution_water_kg_h"] is not None):
        raise ValueError("实投原碱与配水必须成对输入，未投的一项填 0")
    if p["premix_kg_h"] and not paired:
        raise ValueError("使用 S10 时请明示 S7、S8 实投量，仅预配时两项填 0")
    if not paired and p["working_pct"] > p["stock_pct"]:
        raise ValueError("配方工作液浓度不可高于原液浓度")
    for observed, controls in ALTERNATIVES:
        for control in controls:
            if p[observed] is not None and control in case:
                raise ValueError("{} 与 {} 不可同时指定".format(observed, control))
    if p["foots_basis"] != "dry" and "foots_oil_pct" not in case:
        raise ValueError("改变夹油基准时请明确指定 foots_oil_pct")
    if p["foots_oil_pct"] >= 100 or p["wash_oil_loss"] >= 1:
        raise ValueError("夹油输入导致油相消失或分母为零")
    if p["foots_moisture_target_pct"] is not None and p["foots_basis"] != "dry":
        raise ValueError("皂脚水分反算需要独立的干基中性油含量")
    for key in ("wet_oil_target_pct", "product_moisture_target_pct", "foots_moisture_target_pct"):
        if p[key] is not None and p[key] >= 100:
            raise ValueError(key + " 必须小于 100%")
    return p
