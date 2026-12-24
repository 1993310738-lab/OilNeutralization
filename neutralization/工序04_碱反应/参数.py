"""碱反应的参数、默认值、单位与边界。None 表示可由输入或模型决定。"""

from ..公共.参数类型 import field, fraction, temp

# 反算和当次求解共用的余碱半饱和浓度初值，kmol/m³，工程假设待标定。
REFERENCE_KB = 0.05

# 仅用于初始化，不能用本次计算结果重新标定。0.5 版 2026-05-04 08:00 主例：
# 余碱 0.0913643944 kmol/h，工作液 0.446127413 m³/h，接触 5 min。
# 等活性键的 CSTR 反算 k = X / [(1-X) τ C]。旧版每个完全皂化的 TAG
# 耗三份碱，故旧版完全皂化分率仅作为新模型的等耗碱断键分率。
REF_EXPOSURE = 5.0 * (0.0913643944285875 / 0.4461274126044455)
PL_BOND_REF = 0.01
TAG_BOND_REF = 0.00014299619323270433
PL_RATE = PL_BOND_REF / ((1 - PL_BOND_REF) * REF_EXPOSURE)
TAG_RATE = TAG_BOND_REF / ((1 - TAG_BOND_REF) * REF_EXPOSURE)

FIELDS = {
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
    # 两个表观系数独立标定，默认吸收参考温度、混合与油水接触影响。
    "pl_bond_k": field(PL_RATE, "m³/(kmol·min)", "磷脂酯键皂化表观速率常数"),
    "tag_bond_k": field(TAG_RATE, "m³/(kmol·min)", "中性油酯键皂化表观速率常数"),
}
