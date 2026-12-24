"""S11 油碱初混物 → S12 中和反应罐出料 → S13 待脱皂油。"""

from ..公共.组分与物性 import M, flow, react
from .FFA中和 import legacy_conversion, solve_ffa_cstr
from .副皂化 import saponify


def neutralize(s, p, lye, warnings):
    """功能　在同一碱量约束下完成中和与两类副皂化，记录每步余碱。
    输入　s 提供 S6 和 S11，p 为反应参数，lye 为配碱结果，warnings 接收反应限制提示。
    输出　写入 S12 和 S13，返回各步转化率、反应量、产皂量、油损及余碱。

    前四步按优先级分配 NaOH。两类酯键按副皂化机理说明的式（1）至（6）联立求解。
    """
    mixture = s[11].copy()  # 油碱初混物副本，各组分单位为 kg/h
    extents = {}  # 各步实际反应进度，kmol/h
    remaining = {"initial": mixture["B"] / M["B"]}  # 每步完成后的剩余氢氧化钠，kmol/h

    # 只有 consume 修改 FFA 反应的物流，试算转化率时不扣碱。
    def consume(name, stoich, target):
        """功能　以当前余碱限制目标反应进度，对该步只扣一次碱。
        输入　name 为反应名，stoich 为计量数，target 为目标进度 kmol/h，读取外层混合物。
        输出　返回实际进度 kmol/h，原地更新混合物、进度表和逐步余碱表。
        """
        # 目标反应量受当前余碱和耗碱计量系数限制，kmol/h
        extent = min(target, mixture["B"] / M["B"] / -stoich["B"])
        react(mixture, stoich, extent)
        extents[name] = extent
        remaining[name] = mixture["B"] / M["B"]
        return extent

    # 理论配方需求独立于实际接触。零接触视作 S11 到 S12 的无反应极限。
    contact = p["reaction_time_min"] > 0  # 是否有正的反应接触时间
    if not contact:
        warnings.append("碱接触时间为零，S12 按未反应混合物传递，后续品质超出适用域")
    first = consume("phosphate_1", dict(A=-1, B=-1, P1=1, W=1),
                    mixture["A"] / M["A"] if contact else 0.0)
    consume("phosphatidic", dict(H2PA=-1, B=-1, NaPA=1, W=1),
            mixture["H2PA"] / M["H2PA"] if contact else 0.0)

    # FFA 与前两步共用碱池。单罐解同时受余碱浓度、相比和混合条件约束。
    initial_ffa = mixture["HA"] / M["HA"]  # 进入碱炼的游离脂肪酸，kmol/h
    exposure = p["reaction_time_min"] / 5  # 仅旧中和模型使用的相对接触时间
    available = remaining["phosphatidic"]  # 扣除磷酸第一步和磷脂酸耗碱后的可用碱，kmol/h

    # 碱浓度与混合强度影响转化率
    cstr = None  # 单罐全混求解明细，旧时间模型下为空
    if p["ffa_model"] == "cstr":
        cstr = solve_ffa_cstr(p, flow(s[6]), lye, initial_ffa, available)
        target = cstr["extent_kmol_h"]  # 全混模型求得的反应量，kmol/h，尚未扣减物流
        # 限量诊断比较同一工况的饱和供碱极限，不拿数值求根终点比较。
        limited = contact and initial_ffa > 0 and (
            available == 0 or available + 1e-12 < initial_ffa * cstr["saturated_conversion"])
        if cstr["mixing_source"] == "reference":
            warnings.append("缺少混合信号，按参考混合强度 G=1 计算")
        elif cstr["mixing_source"] == "current_proxy":
            warnings.append("混合强度由单位进油量的相对电流估计，指数待标定")
    else:
        target = initial_ffa * legacy_conversion(p["ffa_conversion"], exposure)
        limited = available + 1e-12 < target
    # 实际中和掉的游离脂肪酸，kmol/h
    ffa = consume("ffa", dict(HA=-1, B=-1, NaA=1, W=1), target)

    consume("phosphate_2", dict(P1=-1, B=-1, P2=1, W=1), first)
    if limited:
        warnings.append("S12 可用碱不足以支持充分供碱时的 FFA 转化率")
    if mixture["A"] > 1e-9:
        warnings.append("S12 仍有游离磷酸，水洗品质预测超出适用域")

    # 同时消耗磷酸第二步之后的余碱。两个反应没有先后余碱之分。
    side = saponify(mixture, p, lye)
    ester = extents["esters"] = side["pl_used_kmol_h"]
    oil = extents["tag"] = side["oil_used_kmol_h"]
    remaining["side_reactions"] = side["base_out_kmol_h"]
    s[12] = mixture
    s[13] = mixture.copy()
    return {
        "extents_kmol_h": extents, "remaining_naoh_kmol_h": remaining,
        "ffa_model": p["ffa_model"], "cstr": cstr,
        "ffa_limited": limited, "ffa_conversion": ffa / initial_ffa if initial_ffa else None,
        "side_reactions": side, "ester_conversion": side["ester_conversion"],
        "oil_bond_conversion": side["oil_bond_conversion"],
        "tag_disappearance": side["tag_disappearance"],
        "tag_conversion": side["tag_conversion"], "tag_loss_kg_h": side["tag_loss_kg_h"],
        "soap_sources_kg_h": {"ffa": ffa * M["NaA"], "esters": ester * M["NaA"],
                              "tag": oil * M["NaA"]},
        "soap_kg_h": mixture["NaA"], "remaining_naoh_kg_h": mixture["B"],
    }
