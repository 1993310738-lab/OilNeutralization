"""稳态求解入口。只读输入，不读取文件或修改全局状态。"""

from .balance import audit, summarize
from .chemistry import add, describe
from .drying import run_drying
from .parameters import FIELDS, resolve
from .reaction import prepare_feed, acid_treatment, prepare_lye, neutralize
from .separation import run_separation


def simulate(case: dict) -> dict:
    """输入工程单位字典，返回 S1–S29、各单元中间量、全段衡算及告警。

    S30、S31 在核算边界之外，未分配流量。输入与输出均可直接 JSON 序列化。
    """
    # 参数补全、单位及合理性检查
    # p:完整的输入参数集合	反应温度、碱浓度、参考转化率
    p = resolve(case)
    warnings = []  # 本工况的缺省条件、外推与约束提示
    if not 25 <= p["feed_t_h"] <= 40:
        warnings.append("进料超出历史筛选区间 25–40 t/h，脱皂负荷修正属于外推。"
                        "每吨指标请按实际负荷求解后折算。")
    if not 0.77 <= p["ffa_pct"] <= 2.08:
        warnings.append("入口 FFA 超出 5–7 月估参范围 0.77%–2.08%，谨慎解释残皂")
    if p["foots_basis"] != "entrainment" and not 35 <= p["foots_oil_pct"] <= 45:
        warnings.append("给定皂脚含油率超出现场观察范围 35%–45%，请核对检测基准")
    # s: 各股物流的组分质量流量	S14 中的水、皂、中性油
    s = {i: add() for i in range(1, 30)}
    s[27]["W"] = p["primary_contact_kg_h"]
    s[28]["W"] = p["wash_contact_kg_h"]
    # 进料组分计算
    feed = prepare_feed(s, p, warnings)

    # 磷酸与非水化磷脂反应
    acid = acid_treatment(s, p, feed, warnings)

    # 理论耗碱、碱液配制
    lye = prepare_lye(s, p, warnings)

    # FFA中和、磷脂皂化、中性油皂化
    reaction = neutralize(s, p, lye, warnings)

    # 一次离心 → 湿皂脚
    #        ├── 柠檬酸水洗
    #        └── 二次离心 → 废水
    separation = run_separation(s, p, warnings)

    # 真空干燥 → 水蒸气
    drying = run_drying(s, p, warnings)

    # 全段物料及元素守恒检查
    balance = audit(s, reaction)
    temperatures = {
        1: p["feed_temp_c"], 2: p["acid_temp_c"], 4: p["acid_temp_c"],
        5: p["acid_temp_c"], 6: p["alkali_inlet_c"],
        9: p["lye_temp_c"], 10: p["lye_temp_c"], 11: lye["mixed_temp_c"],
        12: p["reaction_temp_c"], 13: p["separator_temp_c"],
        18: p["wash_temp_c"], 19: p["wash_temp_c"], 24: p["preheat_temp_c"],
        25: drying["outlet_temp_c"],
    }
    # 以物流编号索引完整组分和化验指标，中文名称见 display.py
    streams = {"S" + str(i): describe(s[i], temperatures.get(i)) for i in range(1, 30)}

    # result
    # 整个模型的最终输出
    # 得率、出口质量、各工序中间结果
    return {
        "inputs": p, "specified": dict(case),
        "default_keys": sorted(key for key in FIELDS if key not in case
                               and FIELDS[key].default is not None),
        "feed": feed, "acid": acid, "lye": lye, "reaction": reaction,
        "primary": separation["primary"], "wash": separation["wash"], "drying": drying,
        "streams": streams, "balance": balance,
        "summary": summarize(s, streams, p, lye, drying), "warnings": warnings,
    }
