"""读写边界。工况文件转成 simulate 字典，成功生成报告后一次替换旧文件。"""

import configparser
import os
import re
from tempfile import NamedTemporaryFile

from neutralization.display import MODES, input_name, message
from neutralization.parameters import FIELDS

# 在这里定义哪些值随“使用实测工况”开关启停。新增模型参数自动放入模型参数节。
SECTIONS = {
    "进料": ("nhp_p_ppm", "nhp_fraction", "feed_t_h", "ffa_pct", "acid_value", "other_acid_value", "phosphorus_ppm",
           "moisture_pct", "impurities_pct", "feed_temp_c"),
    "实测工况": ("acid_solution_kg_h", "acid_temp_c", "lye_stock_kg_h", "dilution_water_kg_h",
             "nano_current_a", "separator_temp_c", "wash_water_kg_h", "citric_solution_kg_h",
             "wash_temp_c", "preheat_temp_c", "dryer_observed_temp_c", "premix_kg_h",
             "primary_contact_kg_h", "wash_contact_kg_h", "foots_moisture_target_pct",
             "wet_oil_target_pct", "product_moisture_target_pct"),
    "配方": ("acid_excess_pct", "working_pct", "excess_naoh_pct", "wash_water_pct", "citric_kg_t"),
}
SECTION_OF = {key: section for section, keys in SECTIONS.items() for key in keys}
NAMES = {input_name(key): key for key in FIELDS}
ENUMS = {"ffa_model": ("cstr", "legacy"), "foots_basis": ("dry", "wet", "entrainment")}


def section_of(key):
    return SECTION_OF.get(key, "模型参数")


def _parse_value(key, text):
    if key in ENUMS:
        choices = {MODES[item]: item for item in ENUMS[key]}
        if text not in choices:
            raise ValueError("{}可填 {}".format(input_name(key), "、".join(choices)))
        return choices[text]
    try:
        return float(text)
    except ValueError:
        raise ValueError("{} 请只填数字，单位已标在左侧".format(input_name(key))) from None


def read_case(path):
    """读取一个工况。空项不传给求解器，保留零值和用户实际指定的参数。"""
    cfg = configparser.ConfigParser(interpolation=None, delimiters=("=",), empty_lines_in_values=False)
    cfg.optionxform = str  # 保持单位中 K、P 和 A 等的大小写
    try:
        with path.open(encoding="utf-8-sig") as source:
            cfg.read_file(source)
    except configparser.Error as exc:
        line = getattr(exc, "lineno", None)
        where = "第 {} 行附近".format(line) if line else "文件中"
        raise ValueError(where + "有格式错误或重复项，请检查分组、等号和参数名") from None
    if cfg.defaults():
        raise ValueError("请勿用 DEFAULT 跨分组赋值")
    switch = cfg.get("计算", "使用实测工况", fallback=None)
    if switch not in ("是", "否"):
        raise ValueError("请在 [计算] 中将“使用实测工况”填为“是”或“否”")
    measured = switch == "是"
    case = {}
    for section in cfg.sections():
        if section not in ("计算", "模型参数") and section not in SECTIONS:
            raise ValueError("无法识别分组 [{}]".format(section))
        for name, value in cfg.items(section):
            if section == "计算" and name == "使用实测工况":
                continue
            if name not in NAMES:
                raise ValueError("[{}] 中无法识别“{}”，请核对名称和单位".format(section, name))
            key = NAMES[name]
            if section != section_of(key):
                raise ValueError("请把“{}”放在 [{}] 中".format(name, section_of(key)))
            if not value or (section == "实测工况" and not measured):
                continue
            case[key] = _parse_value(key, value)
    return case, measured


def explain_error(exc):
    """把求解器的内部字段换成用户能在输入文件里找到的名称。"""
    def replace(match):
        key = match.group()
        return input_name(key) if key in FIELDS else MODES.get(key, key)
    return message(re.sub(r"[a-z][a-z0-9_]*", replace, str(exc)))


def save_report(path, html):
    """写入同一目录的临时文件。计算或写入失败时保留上次成功的报告。"""
    target = NamedTemporaryFile(mode="w", encoding="utf-8", dir=str(path.parent),
                                prefix=".中和报告-", suffix=".tmp", delete=False)
    try:
        with target:
            target.write(html)
        # Windows 必须先释放临时文件的句柄。
        os.replace(target.name, str(path))
    finally:
        if os.path.exists(target.name):
            os.unlink(target.name)
