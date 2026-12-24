"""磷脂酯键断裂和中性油皂化。两个反应在同一全混罐中竞争余碱。"""

from math import fsum, isfinite

from ..公共.组分与物性 import GLYCERIDES, M, PL_PREFIXES, react


# 数值求根控制项，与实际停留时间和反应速率无关。
RELATIVE_TOLERANCE = 1e-13  # 允许的残差占可用碱量的比例
MAX_ITERATIONS = 160        # 二分求解的迭代次数上限


def _fraction(exposure):
    """功能　把单罐的无量纲暴露量换成稳态转化率。
    输入　exposure 为停留时间、表观系数、余碱浓度的乘积，可含剩余键数。
    输出　0 到 1 的转化分率。
    """
    return exposure / (1.0 + exposure)


def solve_shared_base(base, water, minutes, pl_bonds, oil_bonds, k_pl, k_oil):
    """功能　二分求解两类酯键竞争余碱的单罐方程，试算全程不扣碱。
    输入　base、pl_bonds、oil_bonds 分别为余碱及两类酯键 kmol/h，water 为
    有效水相 m³/h，minutes 为接触时间 min，两个表观常数用 m³/(kmol·min)。
    输出　返回出口有效余碱浓度 kmol/m³、方程残差 kmol/h 和二分迭代次数。
    """
    values = (base, water, minutes, pl_bonds, oil_bonds, k_pl, k_oil)
    if any(v < 0 or not isfinite(v) for v in values):
        raise ValueError("副皂化输入须为非负有限数")
    if not base:
        return 0.0, 0.0, 0
    if not water:
        raise ValueError("存在游离碱但有效水相体积为零，请核对配碱量和密度")
    lo, hi = 0.0, base / water
    if not minutes or not ((k_pl and pl_bonds) or (k_oil and oil_bonds)):
        return hi, 0.0, 0

    # 在消耗比例很小时仍需准确保留产皂量。对高反应速率，用单支路
    # 独自消耗全部碱的浓度进一步收紧上界。
    for bonds, rate in ((pl_bonds, k_pl), (oil_bonds, k_oil)):
        if rate and bonds > base:
            hi = min(hi, base / (bonds - base) / rate / minutes)
    for step in range(1, MAX_ITERATIONS + 1):
        c = lo + (hi - lo) / 2
        d_pl, d_oil = minutes * k_pl * c, minutes * k_oil * c
        if not isfinite(d_pl) or not isfinite(d_oil):
            raise ValueError("副皂化速率超出数值范围，请核对速率单位")
        residual = fsum((water*c, pl_bonds*_fraction(d_pl),
                         oil_bonds*_fraction(d_oil), -base))
        if abs(residual) <= RELATIVE_TOLERANCE * base:
            return c, residual, step
        if residual > 0:
            hi = c
        else:
            lo = c
    raise ArithmeticError("副皂化余碱方程未收敛，请核对速率常数与单位")


def _apply_chain(stream, chain, exposure):
    """功能　按剩余酯键数递减的顺序，计算同一全混罐内各级稳态通量。
    输入　stream 为混合物，chain 为从母体到零键产物的组分序列，
    exposure 为单键暴露量。各级使用同一出口余碱浓度。
    输出　原地更新母体和各级产物，返回逐级断键量 kmol/h，碱与皂留到最后汇总。
    """
    extents = []
    for index, parent in enumerate(chain[:-1]):
        # 上一级已经将生成量加入本级。该级有 j 条等活性键，表观速率为单键的 j 倍。
        bonds = len(chain) - index - 1
        extent = stream[parent] / M[parent] * _fraction(bonds * exposure)
        react(stream, {parent: -1, chain[index+1]: 1}, extent)
        extents.append(extent)
    return extents


def saponify(stream, p, lye):
    """功能　同时求磷脂及中性油断键率，解出各级产物后一次性扣碱、产皂。
    输入　stream 为前四步中和后的混合物，p 提供接触时间和两类表观系数，
    lye 提供工作液体积流量，暂作有效水相流量。
    输出　原地更新混合物，返回两个支路的反应量、转化率、油损和余碱诊断。
    """
    base = stream["B"] / M["B"]
    water = lye["solution_l_h"] / 1000.0
    minutes = p["reaction_time_min"]
    k_pl, k_oil = p["pl_bond_k"], p["tag_bond_k"]
    # 当前进料只给双酰基磷脂与三酯。保留已有中间体对断键总数的贡献。
    pl_bonds = fsum(2 * stream[j] / M[j] + stream[j+"1"] / M[j+"1"] for j in PL_PREFIXES)
    oil_bonds = fsum((3-i) * stream[j] / M[j] for i, j in enumerate(GLYCERIDES))
    tag_in = stream["TAG"] / M["TAG"]
    c, residual, iterations = solve_shared_base(
        base, water, minutes, pl_bonds, oil_bonds, k_pl, k_oil)
    pl_steps = [_apply_chain(stream, (j, j+"1", j+"2"), minutes*k_pl*c)
                for j in PL_PREFIXES]
    first, second = (fsum(column) for column in zip(*pl_steps))
    oil_steps = _apply_chain(stream, GLYCERIDES + ("Gly",), minutes*k_oil*c)
    pl_used, oil_used = first + second, fsum(oil_steps)
    react(stream, {"B": -1, "NaA": 1}, pl_used + oil_used)

    # 进入皂的酰基对应净质量差。仅最后一级再将甘油骨架移出中性油。
    oil_loss = oil_used * (M["NaA"] - M["B"]) + oil_steps[2] * M["Gly"]
    return {
        "base_in_kmol_h": base, "aqueous_m3_h": water,
        "base_out_kmol_m3": c if water else None, "base_out_kmol_h": stream["B"]/M["B"],
        "pl_bond_k": k_pl, "tag_bond_k": k_oil,
        "pl_bonds_kmol_h": pl_bonds, "oil_bonds_kmol_h": oil_bonds,
        "pl_first_kmol_h": first, "pl_second_kmol_h": second,
        "tag_to_dag_kmol_h": oil_steps[0], "dag_to_mag_kmol_h": oil_steps[1],
        "mag_to_gly_kmol_h": oil_steps[2],
        "pl_used_kmol_h": pl_used, "oil_used_kmol_h": oil_used,
        "ester_conversion": pl_used / pl_bonds if pl_bonds else None,
        "oil_bond_conversion": oil_used / oil_bonds if oil_bonds else None,
        "tag_disappearance": oil_steps[0] / tag_in if tag_in else None,
        "tag_conversion": oil_steps[2] / tag_in if tag_in else None,
        "tag_loss_kg_h": oil_loss, "iterations": iterations, "base_residual_kmol_h": residual,
    }
