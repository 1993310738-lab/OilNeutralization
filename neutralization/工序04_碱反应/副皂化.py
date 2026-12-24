"""磷脂酯键断裂和中性油皂化。可用碱由碱炼反应模块统一分配。"""

from math import exp, expm1, log1p

from ..公共.组分与物性 import M, react


def conversion(reference, exposure):
    """功能　按相对暴露量换算一级表观转化率，用于中性油和旧版中和模型。
    输入　reference 为参考转化分率，exposure 为相对接触时间或修正后的无量纲暴露量。
    输出　返回目标转化分率，尚未限制可用碱量。
    """
    if exposure == 0:
        return 0.0
    if reference == 1:
        return 1.0
    return -expm1(exposure * log1p(-reference))


def saponify_esters(stream, extent, available):
    """功能　将可用反应进度按双酯键断裂概率分配给各类磷脂。
    输入　stream 为反应混合物，extent 为可断裂键量，available 为可及磷脂量，均按 kmol/h 计。
    输出　原地扣除磷脂及碱，生成脱酰产物和皂，返回实际酯键皂化分率。

    式 3-40 至 3-42，每次断开一条键就转移一个酰基到皂。
    """
    probability = extent / (2 * available) if available else 0.0  # 单条酯键水解概率
    for parent in ("PC", "H2PA", "NaPA"):
        n = stream[parent] / M[parent]  # 该类磷脂的摩尔流量，kmol/h
        single, double = parent + "1", parent + "2"
        # 至少一条酯键断开的分子数，其次为两条都断开的分子数。
        first = n * probability * (2 - probability)  # 至少失去一个酰基的分子流量，kmol/h
        second = n * probability ** 2  # 两个酰基都失去的分子流量，kmol/h
        react(stream, {parent: -1, single: 1, "B": -1, "NaA": 1}, first)
        react(stream, {single: -1, double: 1, "B": -1, "NaA": 1}, second)
    return probability


def tag_factor(lye, p):
    """功能　按工作碱浓度、超量碱和温度修正中性油皂化速率。
    输入　lye 为实际配碱及超量，p 为温度和经验指数。
    输出　返回无量纲倍率，无投碱时为零。

    式 3-43。参考浓度、超量和温度是经验式的标尺，不能随本次设定一起变化。
    """
    if not lye["pure_naoh_kg_h"]:
        return 0.0
    strength = lye["working_pct"] / 9.49  # 相对于参考碱液浓度的倍率
    excess = (1 + max(lye["actual_excess_pct"], 0) / 0.005) / 2  # 正超量碱修正项，无量纲
    temp = p["reaction_temp_c"] + 273.15  # 副皂化温度，K
    return (strength ** p["tag_concentration_power"]
            * excess ** p["tag_excess_power"]
            * exp(p["tag_temp_factor_k"] * (1 / 349.15 - 1 / temp)))
