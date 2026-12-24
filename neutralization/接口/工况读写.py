"""读写边界。工况文件转成 simulate 字典，成功生成报告后一次替换旧文件。"""

import configparser
import os
import re
from tempfile import NamedTemporaryFile

from neutralization.接口.中文字段 import MODES, input_name, message
from neutralization.公共.参数校验 import FIELDS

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
    """功能　查询参数应写入工况文件的哪个分组。
    输入　key 为参数内部名称。
    输出　返回分组名称，未单列的参数归入模型参数。
    """
    return SECTION_OF.get(key, "模型参数")


def _parse_value(key, text):
    """功能　把单个中文枚举值或数字文本转成模型可用值。
    输入　key 为字段名，text 为等号右侧非空文本。
    输出　返回枚举代码或浮点数，无法识别时提示填写要求。
    """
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
    """功能　读取中文工况，判断实测开关，区分零值与留空。
    输入　path 为输入文件路径对象。
    输出　返回工况字典和是否启用实测值的布尔标记，格式错误时报错。
    """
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
    """功能　把异常文本中的程序参数名转换为中文。
    输入　exc 为读取或计算异常。
    输出　返回供控制台显示的中文错误信息。
    """
    def replace(match):
        """功能　替换错误消息中的一个字段或枚举值。
        输入　match 为外层正则表达式的匹配对象。
        输出　返回匹配到的中文名称或原文。
        """
        key = match.group()
        return input_name(key) if key in FIELDS else MODES.get(key, key)
    return message(re.sub(r"[a-z][a-z0-9_]*", replace, str(exc)))


def save_report(path, html):
    """功能　将完整报告写入临时文件，成功后原子替换旧报告。
    输入　path 为目标路径对象，html 为报告字符串。
    输出　更新目标文件，不返回数值，写入失败时清理临时文件。
    """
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
