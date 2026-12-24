"""步骤 16–17。守恒审计独立于单元算法，经验上限不参与机理求解。"""

from math import fsum, isfinite

from ..公共.组分与物性 import ATOMIC, GLYCERIDES, M, add, amount, flow, neutral_oil

INLETS = (1, 3, 7, 8, 10, 16, 17, 27, 28)
OUTLETS = (15, 23, 25, 26)

# (入口，出口，是否发生反应)。化学单元检查元素，物理单元还核对各组分。
UNITS = {
    "feed_heater": ((1,), (2,), False),
    "acid_mix": ((2, 3), (4,), False),
    "acid_reaction": ((4,), (5,), True),
    "conditioning": ((5,), (6,), False),
    "lye_mix": ((7, 8), (9,), False),
    "oil_lye_mix": ((6, 9, 10), (11,), False),
    "neutralization": ((11,), (12,), True),
    "separator_heater": ((12,), (13,), False),
    "separator": ((13, 27), (14, 15), False),
    "citric_wash": ((14, 16, 17), (18,), True),
    "wash_separator": ((18, 28), (19, 20), False),
    "wastewater": ((20, 29), (23,), False),
    "preheater": ((19,), (24,), False),
    "dryer": ((24,), (25, 26), False),
}


def _check(label, left, right):
    """功能　按统一容差检查守恒。
    输入　label 为核算名称，left 和 right 为同单位的入口量与出口量。
    输出　返回入口减出口之差，超限时抛出带核算位置的异常。
    """
    if not isfinite(right) or abs(left - right) > 1e-9 * max(1.0, abs(left)):
        raise ArithmeticError("{} 不闭合，入口 {}，出口 {}".format(label, left, right))
    return left - right


def _totals(s, indices):
    """功能　选择指定物流并按组分合并。
    输入　s 为整段物流，indices 为参与核算的编号序列。
    输出　返回合计组分流量字典，kg/h。
    """
    return add(*(s[j] for j in indices))


def audit(s, reaction):
    """功能　依次核查单元和全段质量、元素、脂肪酰基、中性油损失及产皂。
    输入　s 为全部物流，reaction 为反应结果。
    输出　返回各项衡算残差和总质量相对误差，出现异常直接报错。

    式 3-86 至 3-91。先检查单元以定位错误，再独立检查总边界。
    """
    for i, stream in s.items():
        for component, value in stream.items():
            if not isfinite(value) or value < -1e-9:
                raise ArithmeticError("S{} 组分 {} 出现无效流量 {}".format(i, component, value))
    elements = tuple(ATOMIC) + ("acyl",)  # 需要闭合的元素及脂肪酰基
    unit_errors = {}  # 各单元进出质量差，kg/h
    for name, (inputs, outputs, reactive) in UNITS.items():
        a, b = _totals(s, inputs), _totals(s, outputs)
        unit_errors[name] = _check(name, flow(a), flow(b))
        if reactive:
            for e in elements:
                _check(name + "." + e, amount(a, e), amount(b, e))
            _check(name + ".IM", a["IM"], b["IM"])
        else:
            for j in M:
                _check(name + "." + j, a[j], b[j])

    inc, out = _totals(s, INLETS), _totals(s, OUTLETS)
    mass_error = _check("总质量", flow(inc), flow(out))  # 全段质量差，kg/h
    # 元素及酰基的摩尔流量差，kmol/h
    element_errors = {e: _check(e, amount(inc, e), amount(out, e)) for e in elements}
    # 单独核算甘油酯所含酰基，排除磷脂和游离脂肪酸来源的皂。
    side = reaction["side_reactions"]
    acyl_in, acyl_out = (fsum((3-j)*s[i][key]/M[key] for j, key in enumerate(GLYCERIDES))
                         for i in (11, 12))
    _check("甘油酯酰基去向", acyl_in, acyl_out + side["oil_used_kmol_h"])
    _check("副皂化耗碱", side["base_in_kmol_h"], side["base_out_kmol_h"]
           + side["pl_used_kmol_h"] + side["oil_used_kmol_h"])
    _check("副皂化余碱浓度", side["base_out_kmol_h"],
           side["aqueous_m3_h"] * (side["base_out_kmol_m3"] or 0.0))
    tag_error = _check("中性甘油酯损失", neutral_oil(s[1]) - neutral_oil(s[25]),
                       reaction["tag_loss_kg_h"] + neutral_oil(s[15]) + neutral_oil(s[23]))
    _check("皂生成", fsum(reaction["soap_sources_kg_h"].values()), s[12]["NaA"])
    return {
        "input_kg_h": flow(inc), "output_kg_h": flow(out),
        "residual_kg_h": mass_error, "relative_error_pct": abs(mass_error) / flow(inc) * 100,
        "unit_residuals_kg_h": unit_errors, "element_residuals_kmol_h": element_errors,
        "tag_loss_residual_kg_h": tag_error,
    }
