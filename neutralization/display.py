"""中文展示层。保留模拟器原有的字典接口，显示时才转换字段、物流名与枚举值。"""

import json
import re
from pathlib import Path
from unicodedata import east_asian_width

from .parameters import FIELDS

# 顺序对应物料衡算中的 S1 至 S29。预留流股始终保留，零流量的浓度无定义。
STREAMS = {"S" + str(i): name for i, name in enumerate((
    "脱胶油进料", "预热脱胶油", "磷酸溶液", "脱胶油与磷酸初混物", "酸反应罐出油",
    "加碱前酸调理油", "原碱液", "配碱水", "工作碱液", "独立预配碱液",
    "油碱初混物", "中和反应罐出料", "预热后待脱皂油", "一次离心脱皂油", "湿皂脚",
    "新鲜洗涤水", "柠檬酸溶液", "水洗油水混合物", "二次离心后湿油", "水洗离心废水",
    "预留回用支路一", "预留回用支路二", "外排废水", "干燥前预热湿油", "中和成品油",
    "干燥蒸出水", "脱皂离心接触水", "水洗离心接触水", "其他汇入废水（预留）"), 1)}

COMPONENTS = {
    "TAG": "中性油", "HA": "游离脂肪酸", "NaA": "脂肪酸钠皂", "A": "磷酸",
    "B": "氢氧化钠", "W": "水", "Gly": "甘油", "IM": "独立杂质",
    "CaPA": "磷脂酸钙", "MgPA": "磷脂酸镁", "Ca": "磷酸氢钙", "Mg": "磷酸氢镁",
    "P1": "磷酸二氢钠", "P2": "磷酸氢二钠", "PC": "磷脂酰胆碱",
    "H2PA": "磷脂酸", "NaPA": "磷脂酸单钠盐", "C0": "柠檬酸", "C1": "柠檬酸一钠",
    "C2": "柠檬酸二钠", "C3": "柠檬酸三钠",
}
for code in ("PC", "H2PA", "NaPA"):
    COMPONENTS[code + "1"] = COMPONENTS[code] + "单脱酰产物"
    COMPONENTS[code + "2"] = COMPONENTS[code] + "双脱酰产物"

ELEMENTS = dict(C="碳", H="氢", O="氧", N="氮", P="磷", Ca="钙", Mg="镁", Na="钠", acyl="脂肪酰基")
REACTIONS = dict(phosphate_1="磷酸第一步中和", phosphatidic="磷脂酸中和", ffa="游离脂肪酸中和",
                 phosphate_2="磷酸第二步中和", esters="磷脂酯键皂化", tag="中性油皂化")
MODES = dict(current_proxy="按电流和处理量估计", reference="采用参考混合强度", specified="手动指定",
             legacy="旧版时间模型", cstr="单罐全混模型", fixed_mixing="固定混合强度",
             dry="干基含油率", wet="湿基含油率", entrainment="独立夹带率",
             acid="可用酸量", soap="可酸化皂量", incomplete="采样不完整", pp="百分点",
             feed="仅进料预测", replay="实际投料回放", candidate="候选参数回放",
             training="训练组", holdout="留出组", all="全部时段")
ROUTES = dict(observed="现场化验", original="实投原参数", calibrated="实投候选参数",
              feed_only_original="配方原参数", feed_only_calibrated="配方候选参数")

# 数值单位保持原始口径。分率为 0 到 1，百分数已经乘过 100。
LABELS = dict(
    inputs="完整输入及默认值", specified="本次指定输入", default_keys="采用默认值的项目",
    feed="进料换算", acid="磷酸调理", lye="配碱与计量", reaction="碱炼反应",
    primary="一次离心脱皂", wash="柠檬酸水洗", drying="真空干燥", streams="各股物流",
    balance="物料衡算", summary="结果汇总", warnings="提示",
    phosphorus_kmol_h="元素磷（kmol/h）", nhp_kmol_h="非水化磷脂（kmol/h）",
    ffa_kmol_h="游离脂肪酸（kmol/h）", hp_kg_h="水化磷脂（kg/h）", nhp_kg_h="非水化磷脂（kg/h）",
    theoretical_kg_h="理论用量（kg/h）", pure_acid_kg_h="折百磷酸（kg/h）",
    actual_excess_pct="实际超量（%）", extent_kmol_h="反应进度（kmol/h）",
    conversion="非水化磷脂酸解转化率（分率）", free_acid_kmol_h="剩余游离磷酸（kmol/h）",
    demand_kg_h="各反应理论耗碱量（kg/h）", phosphoric="磷酸中和", pure_naoh_kg_h="折百投碱量（kg/h）",
    available_pl_kmol_h="可参与皂化的磷脂（kmol/h）", actual_excess_kg_h="实际超量碱（kg/h）",
    working_pct="工作碱液浓度（%）", solution_kg_h="工作碱液总量（kg/h）",
    solution_l_h="工作碱液体积流量（L/h）", mixed_temp_c="油碱混合温度（℃）",
    extents_kmol_h="各步反应进度（kmol/h）", remaining_naoh_kmol_h="逐步余碱（kmol/h）",
    ffa_model="中和模型", cstr="单罐中和计算明细", ffa_limited="是否受供碱计量上限限制",
    ffa_conversion="实际中和转化率（分率）", ester_conversion="磷脂酯键皂化率（分率）",
    tag_conversion="中性油皂化率（分率）", tag_factor="中性油皂化修正系数",
    tag_loss_kg_h="中性油皂化损失（kg/h）", soap_sources_kg_h="各反应产皂量（kg/h）",
    soap_kg_h="生成皂总量（kg/h）", remaining_naoh_kg_h="全部反应后剩余氢氧化钠（kg/h）",
    oil_m3_h="酸调理油流量（m³/h）", lye_m3_h="工作碱液流量（m³/h）", phase_ratio="碱油体积比",
    mixing_factor="综合混合倍率", mixing_source="混合强度来源", k_mix_ref_min="参考综合传质系数（min⁻¹）",
    available_naoh_kmol_h="中和前可用碱（kmol/h）", ffa_in_kmol_h="入口游离脂肪酸（kmol/h）",
    effective_naoh_kmol_m3="脂肪酸中和后有效余碱浓度（kmol/m³）", base_factor="有效供碱因子",
    da_max="供碱充分时的达姆科勒数", saturated_conversion="供碱充分时的转化率（分率）",
    stoich_ceiling="化学计量转化上限（分率）", iterations="二分迭代次数", residual="方程残差",
    feed_kg_h="进机量（kg/h）", oil_viscosity_mpa_s="油相黏度（mPa·s）",
    oil_density_kg_m3="油相密度（kg/m³）", heavy_density_kg_m3="重相密度（kg/m³）",
    load_factor="离心负荷因子", dry_non_oil_kg_h="皂脚非油干物质（kg/h）",
    moisture_kg_h="皂脚水量（kg/h）", oil_kg_h="皂脚夹带中性油（kg/h）",
    soap_efficiency="一次离心脱皂率（分率）", heavy_fractions="各组分进入重相的分率",
    oil_dry_pct="皂脚干基含油率（%）", oil_wet_pct="皂脚湿基含油率（%）",
    tag_loss_through_primary_kg_h="截至一次离心的中性油损失（kg/h）",
    citric_kmol_h="柠檬酸（kmol/h）", acid_capacity_kmol_eq_h="有效酸当量（kmol/h）",
    base_neutralized_kmol_h="中和余碱（kmol/h）", phosphate_converted_kmol_h="转化磷酸盐（kmol/h）",
    soap_to_acid_kmol_h="皂酸解再生脂肪酸（kmol/h）", acid_used_kmol_eq_h="消耗酸当量（kmol/h）",
    water_carrier_kg_h="水相载体（kg/h）", oil_carrier_kg_h="油相载体（kg/h）",
    soap_water_fraction="皂进入水相的分率", water_carry="水相夹带分率",
    apparent_soap_efficiency="水洗表观脱皂率（分率）", water_to_light_ratio="洗水与脱皂油质量比",
    outlet_temp_c="干燥出口温度（℃）", pressure_kpa="干燥绝压（kPa）",
    evaporation_kg_h="蒸发水量（kg/h）", evaporation_fraction="水蒸发分率",
    preheat_kw="预热需求（kW）", recovered_heat_used_kw="利用回收热（kW）",
    steam_kg_h="预热蒸汽量（kg/h）", dryer_steam_equivalent_kg_h="干燥器等效蒸汽（kg/h）",
    total_steam_equivalent_kg_h="总等效蒸汽（kg/h）", evaporation_kw="蒸发热负荷（kW）",
    dryer_net_kw="干燥净热负荷（kW）", energy_residual_kw="能量衡算残差（kW）",
    observed_net_kw="实测温度下净热负荷（kW）", observed_residual_kw="实测温度下热量差（kW）",
    mass_kg_h="质量流量（kg/h）", temperature_c="温度（℃）", components_kg_h="组分流量（kg/h）",
    ffa_pct="游离脂肪酸含量（%）", ffa_av_mg_koh_g="游离脂肪酸折合酸价（mg KOH/g）",
    soap_ppm="皂含量（ppm）", phosphorus_ppm="总磷（ppm）", moisture_pct="水分（%）",
    impurities_pct="杂质（%）", tag_pct="中性油含量（%）", phospholipids_ppm="磷脂含量（ppm）",
    input_kg_h="总进料（kg/h）", output_kg_h="总出料（kg/h）", residual_kg_h="质量差（kg/h）",
    relative_error_pct="质量相对误差（%）", unit_residuals_kg_h="各单元质量差（kg/h）",
    element_residuals_kmol_h="元素与酰基摩尔流量差（kmol/h）", tag_loss_residual_kg_h="中性油损失核对差（kg/h）",
    feed_heater="进料预热", acid_mix="加酸混合", acid_reaction="磷酸反应", conditioning="调温",
    lye_mix="配碱", oil_lye_mix="油碱混合", neutralization="中和", separator_heater="脱皂前加热",
    separator="一次离心", citric_wash="柠檬酸洗涤", wash_separator="水洗离心",
    wastewater="废水", preheater="干燥前预热", dryer="真空干燥",
    product_kg_h="中和油产量（kg/h）", yield_pct="湿基得率（%）", loss_pct="炼耗（%）",
    tag_recovery_pct="中性油回收率（%）", foots_pct="湿皂脚率（%）", wastewater_pct="废水率（%）",
    foots_kg_h="湿皂脚量（kg/h）", wastewater_kg_h="废水排量（kg/h）", vapor_kg_h="蒸出水量（kg/h）",
    tl_pct="理论炼耗（%）", empirical_loss_pct="经验最大炼耗（%）", ffa_reference_loss_pct="进料酸度参考炼耗（%）",
    consumption_kg_t="每吨进油单耗及排量（kg/t）", phosphoric_acid="折百磷酸", naoh="折百氢氧化钠",
    citric_acid="无水柠檬酸", wash_water="洗涤水", process_water="工艺水", steam_2516="预热蒸汽",
    feed_heating_kw="进料加热负荷（kW）", separator_heating_kw="脱皂前加热负荷（kW）",
)

LABELS.update(
    parameters="候选分离参数", inversions="按时段反演", diagnostics="验证诊断", samples="逐时段对照",
    baseline="基准结果", recipe="等效配方", scans="单因素扫描", limits="诊断交点", fixed_dose_ffa="固定投碱量变更进料酸度",
    initial="初始数量", selected="入选时段数", excluded="排除时段", complete="完整时段数",
    feed_ffa_range_pct="进料游离脂肪酸范围（%）", above_90_c="离心温度高于90℃的时段数", predictions="逐时段预测",
    n="样本数", unit="单位", mae="平均绝对误差", bias="平均偏差", rmse="均方根误差",
    date="采样时间", lab_row="化验表行号", reason="排除原因", feed_ffa_pct="进料游离脂肪酸（%）",
    all_complete="全部完整时段", training_ffa_max_pct="训练组最高进料游离脂肪酸（%）",
    above_training_ffa="超出训练组最高酸度", at_or_below_training_ffa="不高于训练组最高酸度",
    soap_comparison_n="残皂对比样本数", above_80_ppm="残皂超过80 ppm的时段数",
    overestimated="高估时段数", negative_excess="负超量碱时段数",
    group="时段分组", stoich_s14_ffa_pct="计量极限下脱皂油游离脂肪酸（%）",
    cstr_residual="全混方程残差", legacy_conversion="旧模型中和转化率（分率）", mass_error_pct="质量误差（%）",
    tag_saponified_kg_h="中性油皂化量（kg/h）", entrained_tag_kg_h="皂脚夹油（kg/h）",
    steam_2516_kg_h="预热器蒸汽量（kg/h）", center="中心值", offset="扫描半幅", points="试算点",
    local_slope="局部斜率", value="取值", outputs="计算结果", available_for_soap_kmol_h="可供皂酸解的酸当量（kmol/h）",
    accessible_soap_kmol_h="可酸化皂量（kmol/h）", acidulation_limiter="酸化限制因素",
    fixed_dose_ffa_limit_pct="固定投碱的进料酸度计量交点（%）", soap_efficiency_switch="酸化分支切换的参考脱皂率（分率）",
    version="计算场景", stream="物流名称", factor="试算因素", default="默认值", label="说明", low="下限", high="上限",
)
LABELS.update(REACTIONS)
LABELS.update(ROUTES)
for tag in ("s14", "s15", "s25"):
    for prop in ("ffa_pct", "soap_ppm", "phosphorus_ppm", "moisture_pct", "impurities_pct"):
        LABELS[tag + "_" + prop] = STREAMS[tag.upper()] + LABELS[prop]

INPUT_NAMES = dict(
    other_acid_value="其他酸性物质贡献的酸价", calcium_fraction="金属磷脂中的磷脂酸钙摩尔占比",
    acid_excess_pct="磷酸超量", stock_pct="原碱液氢氧化钠质量浓度", premix_kg_h="独立预配碱液用量",
    premix_pct="独立预配碱液浓度", alkali_inlet_c="加碱前油温", oil_density_kg_m3="酸调理油参考密度",
    primary_contact_kg_h="脱皂离心接触水量", wash_contact_kg_h="水洗离心接触水量",
    citric_solution_kg_h="实投柠檬酸溶液流量", wash_im_fraction="进入水相的杂质比例",
    wash_oil_loss="水洗油损失率", wash_water_carry="水相夹带率", foots_oil_pct="皂脚含油或夹带比例",
    foots_moisture_target_pct="皂脚目标水分", wet_oil_target_pct="洗后湿油目标水分",
    product_moisture_target_pct="中和油目标水分", tag_conversion="参考中性油皂化率",
    nhp_efficiency="未反应非水化磷脂参考重相分率", impurity_efficiency="杂质参考重相分率",
    ffa_entrainment="游离脂肪酸参考重相分率", ffa_model="中和算法", foots_basis="皂脚含油核算基准", ffa_conversion="参考中和转化率",
                   ffa_k_mix_ref_min="直接给定的参考综合传质系数", ffa_pct="进料游离脂肪酸含量",
                   soap_efficiency="参考一次离心脱皂率", nano_current_a="纳米中和运行电流",
                   mixing_factor="手动指定混合倍率", working_pct="配方工作碱液浓度",
                   phosphorus_ppm="进料总磷", moisture_pct="进料水分", impurities_pct="进料杂质",
                   acid_temp_c="加酸前预热温度", lye_stock_kg_h="实投原碱液流量",
                   dilution_water_kg_h="配碱水流量", acid_solution_kg_h="实投磷酸溶液流量",
                   reaction_time_min="碱反应接触时间", reaction_temp_c="碱反应温度",
                   separator_temp_c="一次离心入口温度", backpressure_kpa="轻相背压",
                   wash_water_kg_h="实投洗涤水量", dryer_pressure_kpa="干燥器绝压",
                   excess_naoh_pct="超量碱占进油质量比", soap_partition="水洗皂分配系数")


def message(text):
    """翻译告警中的简称，设备位号和计量单位原样保留。"""
    text = re.sub(r"\bS\d+", lambda m: STREAMS.get(m.group(), m.group()), text)
    for old, new in (("FFA", "游离脂肪酸"), ("NHP", "非水化磷脂"), ("TAG", "中性油"),
                     ("NaOH", "氢氧化钠"), ("CaPA", "磷脂酸钙"), ("MgPA", "磷脂酸镁"),
                     (" IM ", " 杂质 "), ("G=1", "倍率为1")):
        text = text.replace(old, new)
    return text


def input_name(key):
    """输入的参考值与输出的实际结果同名时，按所在位置区分。"""
    field = FIELDS[key]
    name = INPUT_NAMES.get(key, message(field.label.split("，")[0]))
    unit = {"0–1": "分率", "枚举": "", "1": ""}.get(field.unit, field.unit)
    if unit == "分率" and name.endswith("分率"):
        return name
    return name + ("（{}）".format(unit) if unit else "")


def label(key, parent=""):
    if parent in ("inputs", "specified", "recipe", "scans", "fields", "parameters", "inversions") and key in FIELDS:
        return input_name(key)
    if parent == "element_residuals_kmol_h":
        return ELEMENTS[key]
    if parent in ("components_kg_h", "heavy_fractions"):
        return COMPONENTS[key]
    if parent == "remaining_naoh_kmol_h" and key == "initial":
        return "投碱初始值"
    if parent == "diagnostics" and key == "ffa_limited":
        return "受计量上限限制的时段数"
    if key == "cstr" and parent in ("training", "holdout", "all", "samples"):
        return "全混模型按电流估计"
    if key in STREAMS:
        return STREAMS[key]
    if key.endswith("_kg_h") and key[:-5] in COMPONENTS:
        return COMPONENTS[key[:-5]] + "（kg/h）"
    if key in LABELS:
        return LABELS[key]
    if key in FIELDS:
        return input_name(key)
    if key in MODES:
        return MODES[key]
    for route, name in ROUTES.items():
        if key.startswith(route + "_"):
            return name + "·" + label(key[len(route)+1:])
    raise KeyError("缺少中文字段说明 " + key)


def chinese(value, parent=""):
    """给字典、试算列表、历史统计和表格行生成中文副本，不改动求解结果。"""
    if isinstance(value, dict):
        result = {}
        # 单次工况先给得率、主要产物和反应结果，完整参数留在末尾供追溯。
        keys = list(value)
        if "streams" in value and "summary" in value:
            first = ["summary", "reaction", "streams", "balance", "warnings"]
            keys = first + [key for key in keys if key not in first]
        for key in keys:
            item = value[key]
            name = label(key, parent)
            if name in result:
                raise ValueError("中文列名重复 " + name)
            if parent == "fields" and key in FIELDS:
                item = dict(item, label=INPUT_NAMES.get(key, message(item["label"])))
            result[name] = chinese(item, key)
        return result
    if isinstance(value, list):
        return [chinese(item, parent) for item in value]
    if isinstance(value, bool):
        return "是" if value else "否"
    if isinstance(value, str):
        if parent in ("default_keys", "factor"):
            return input_name(value) if value in FIELDS else label(value)
        if parent == "stream":
            return STREAMS[value]
        if parent == "reason":
            return {"FT2500": "进油流量", "FT2523": "磷酸溶液流量", "FT2520": "原碱液流量",
                    "FT2522": "配碱水流量", "FT2513": "洗水流量", "TT2512": "离心前油温"}.get(
                        value, MODES.get(value, value))
        if parent == "warnings":
            return message(value)
        return MODES.get(value, value)
    return value


def save_chinese(directory, name, data):
    """保存可直接阅读的中文结果，目录由调用脚本决定。"""
    folder = Path(directory) / "中文"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / (name + ".json")
    path.write_text(json.dumps(chinese(data), ensure_ascii=False, indent=2, allow_nan=False)
                    + "\n", encoding="utf-8")
    return path


def show_table(headers, rows):
    """按中英文字符宽度对齐控制台列。"""
    lines = [headers] + list(rows)
    def width(t):
        return sum(2 if east_asian_width(c) in ("F", "W") else 1 for c in t)
    sizes = [max(map(width, column)) for column in zip(*lines)]
    for line in lines:
        cells = []
        for i, text in enumerate(line):
            space = " " * (sizes[i] - width(text))
            cells.append(text + space if i == 0 else space + text)
        print("  ".join(cells))


def number(value, spec=".4f"):
    """无流量时浓度没有定义，不能显示为零。"""
    return "—" if value is None else format(value, spec)


def show_streams(streams, names):
    columns = (("mass_kg_h", ".3f"), ("ffa_pct", ".5f"), ("soap_ppm", ".2f"),
               ("phosphorus_ppm", ".2f"), ("moisture_pct", ".4f"))
    rows = [(STREAMS[tag],) + tuple(number(streams[tag][k], fmt) for k, fmt in columns)
            for tag in names]
    show_table(("物流名称", "流量 kg/h", "游离脂肪酸 %", "皂 ppm", "磷 ppm", "水分 %"), rows)


def show_reaction(result):
    p = result["inputs"]           # 用户给定及补全后的运行参数
    rx = result["reaction"]        # 反应步骤实际计算结果
    detail = rx["cstr"]            # 全混模型的中间量，旧模型为空
    if detail:
        if p["ffa_k_mix_ref_min"] is None:
            print("参考转化率 {}，仅用于反算传质系数。".format(number(p["ffa_conversion"], ".2%")))
        else:
            print("已直接指定传质系数，跳过参考转化率反算。")
        print("参考综合传质系数 {:.3f} min⁻¹，混合倍率 {:.4f}（{}）。".format(
            detail["k_mix_ref_min"], detail["mixing_factor"], MODES[detail["mixing_source"]]))
        print("本步反应前可用碱 {:.5f} kmol/h，反应后有效余碱浓度 {:.5f} kmol/m³。".format(
            detail["available_naoh_kmol_h"], detail["effective_naoh_kmol_m3"]))
    else:
        print("本次使用旧版时间模型。")
    print("本次游离脂肪酸中和转化率 {}，受供碱计量上限限制{}。".format(
        number(rx["ffa_conversion"], ".4%"), "（是）" if rx["ffa_limited"] else "（否）"))
