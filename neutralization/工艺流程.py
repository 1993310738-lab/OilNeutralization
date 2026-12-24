"""中和工段总流程。按编号单步进入任一工序。"""

from .公共.参数校验 import FIELDS, resolve
from .公共.组分与物性 import add, describe
from .工序01_进料.进料换算 import prepare_feed
from .工序02_磷酸反应.磷酸调理 import acid_treatment
from .工序03_配碱.配碱计量 import prepare_lye
from .工序04_碱反应.碱炼反应 import neutralize
from .工序05_离心脱皂.离心脱皂 import run_primary
from .工序06_水洗离心.柠檬酸水洗 import run_wash
from .工序07_真空干燥.真空干燥 import run_drying
from .核算.物料衡算 import audit
from .核算.得率与单耗 import summarize


def simulate(case: dict) -> dict:
    """功能　依工艺顺序求解七个单元并核对守恒，不修改输入字典。
    输入　case 为单次工况字典，流量、浓度及温度按各工序参数表填写。
    输出　返回输入来源、七个单元结果、29 股物流、衡算、汇总和告警字典。

    S30、S31 在核算边界之外，未分配流量。输入与输出均可直接 JSON 序列化。
    """
    p = resolve(case)
    warnings = _operating_warnings(p)
    s = {i: add() for i in range(1, 30)}  # 按物流编号保存各组分的 kg/h
    s[27]["W"] = p["primary_contact_kg_h"]
    s[28]["W"] = p["wash_contact_kg_h"]

    # 每一步把出口写入 s，返回本工序的中间计算结果。
    feed = prepare_feed(s, p, warnings)            # 01  脱胶油进料与预热
    acid = acid_treatment(s, p, feed, warnings)    # 02  磷酸调理与平推流酸解
    lye = prepare_lye(s, p, warnings)              # 03  碱耗、配碱与混合
    reaction = neutralize(s, p, lye, warnings)     # 04  全混中和与副皂化
    primary = run_primary(s, p, warnings)          # 05  一次离心与湿皂脚
    wash = run_wash(s, p, warnings)                # 06  柠檬酸水洗与废水
    drying = run_drying(s, p, warnings)            # 07  真空干燥与中和油

    balance = audit(s, reaction)
    streams = _describe_streams(s, p, lye, drying)
    return {
        "inputs": p, "specified": dict(case),
        "default_keys": sorted(key for key in FIELDS if key not in case
                               and FIELDS[key].default is not None),
        "feed": feed, "acid": acid, "lye": lye, "reaction": reaction,
        "primary": primary, "wash": wash, "drying": drying,
        "streams": streams, "balance": balance,
        "summary": summarize(s, streams, p, lye, drying), "warnings": warnings,
    }


def _operating_warnings(p):
    """功能　核对进料负荷、游离脂肪酸和皂脚含油是否超出参考范围。
    输入　p 为校验并补值后的参数字典。
    输出　返回外推及口径提示列表，不修正工况。
    """
    warnings = []
    if not 25 <= p["feed_t_h"] <= 40:
        warnings.append("进料超出历史筛选区间 25–40 t/h，脱皂负荷修正属于外推。"
                        "每吨指标请按实际负荷求解后折算。")
    if not 0.77 <= p["ffa_pct"] <= 2.08:
        warnings.append("入口 FFA 超出 5–7 月估参范围 0.77%–2.08%，谨慎解释残皂")
    if p["foots_basis"] != "entrainment" and not 35 <= p["foots_oil_pct"] <= 45:
        warnings.append("给定皂脚含油率超出现场观察范围 35%–45%，请核对检测基准")
    return warnings


def _describe_streams(s, p, lye, drying):
    """功能　把已知温度与各股组成合并并计算质量指标。
    输入　s 为按编号存放的物流，p 为参数，lye 为配碱结果，drying 为干燥结果。
    输出　按 S1 至 S29 索引的物流字典，包含 kg/h、°C、百分数和 ppm。
    """
    temperatures = {
        1: p["feed_temp_c"], 2: p["acid_temp_c"], 4: p["acid_temp_c"],
        5: p["acid_temp_c"], 6: p["alkali_inlet_c"],
        9: p["lye_temp_c"], 10: p["lye_temp_c"], 11: lye["mixed_temp_c"],
        12: p["reaction_temp_c"], 13: p["separator_temp_c"],
        18: p["wash_temp_c"], 19: p["wash_temp_c"], 24: p["preheat_temp_c"],
        25: drying["outlet_temp_c"],
    }
    return {"S" + str(i): describe(s[i], temperatures.get(i)) for i in range(1, 30)}
