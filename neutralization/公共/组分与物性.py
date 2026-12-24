"""式 3-01 至 3-07。内部每股物流为 {组分代码: kg/h}，反应用 kmol/h。"""

from math import fsum
from typing import Dict

Stream = Dict[str, float]
"""
TAG	甘油三酯	三油酸甘油酯
DAG	甘油二酯	二油酸甘油酯
MAG	甘油一酯	单油酸甘油酯
HA	游离脂肪酸	油酸
NaA	钠皂	油酸钠
B	碱	NaOH
A	磷酸	H₃PO₄
W	水	H₂O
Gly	甘油	甘油
PC	水化磷脂	磷脂酰胆碱
CaPA	非水化磷脂	磷脂酸钙
MgPA	非水化磷脂	磷脂酸镁
"""

# 与阶段 2 的表值一致，kg/kmol。acyl 是脂肪酰基计数，不进入分子量。
ATOMIC = dict(C=12.011, H=1.008, O=15.999, N=14.007, P=30.974,
              Ca=40.078, Mg=24.305, Na=22.990)
COUNTS = {
    "CaPA": dict(C=39, H=71, O=8, P=1, Ca=1, acyl=2),
    "MgPA": dict(C=39, H=71, O=8, P=1, Mg=1, acyl=2),
    "A": dict(H=3, P=1, O=4),
    "H2PA": dict(C=39, H=73, O=8, P=1, acyl=2),
    "Ca": dict(Ca=1, H=1, P=1, O=4),
    "Mg": dict(Mg=1, H=1, P=1, O=4),
    "B": dict(Na=1, O=1, H=1),
    "W": dict(H=2, O=1),
    "P1": dict(Na=1, H=2, P=1, O=4),
    "P2": dict(Na=2, H=1, P=1, O=4),
    "NaPA": dict(C=39, H=72, O=8, P=1, Na=1, acyl=2),
    "HA": dict(C=18, H=34, O=2, acyl=1),
    "NaA": dict(C=18, H=33, O=2, Na=1, acyl=1),
    "TAG": dict(C=57, H=104, O=6, acyl=3),
    "DAG": dict(C=39, H=72, O=5, acyl=2),
    "MAG": dict(C=21, H=40, O=4, acyl=1),
    "Gly": dict(C=3, H=8, O=3),
    "PC": dict(C=44, H=84, N=1, O=8, P=1, acyl=2),
    "PC1": dict(C=26, H=52, N=1, O=7, P=1, acyl=1),
    "PC2": dict(C=8, H=20, N=1, O=6, P=1),
    "H2PA1": dict(C=21, H=41, O=7, P=1, acyl=1),
    "H2PA2": dict(C=3, H=9, O=6, P=1),
    "NaPA1": dict(C=21, H=40, O=7, P=1, Na=1, acyl=1),
    "NaPA2": dict(C=3, H=8, O=6, P=1, Na=1),
    "C0": dict(C=6, H=8, O=7),
    "C1": dict(C=6, H=7, O=7, Na=1),
    "C2": dict(C=6, H=6, O=7, Na=2),
    "C3": dict(C=6, H=5, O=7, Na=3),
    "IM": dict(),
}
M = {
    key: round(fsum(mass * atoms.get(e, 0) for e, mass in ATOMIC.items()), 3)
    for key, atoms in COUNTS.items()
}
M["IM"] = 1.0  # 惰性杂质单独按 kg 记账，不将其折算为任何元素
AV_TO_FFA = M["HA"] / (10 * 56.105)  # mg KOH/g -> 油酸当量质量百分数


PL_PREFIXES = ("PC", "H2PA", "NaPA")  # 含对应的单、双脱酰产物


GLYCERIDES = ("TAG", "DAG", "MAG")


def neutral_oil(stream):
    """功能　按中性甘油酯合计质量统一分离、回收率与化学损失口径。
    输入　stream 为单股组分流量字典。
    输出　三酯、二酯和一酯的合计质量流量 kg/h，不含甘油、磷脂或皂。
    """
    return fsum(stream[j] for j in GLYCERIDES)


def add(*streams: Stream) -> Stream:
    """功能　按组分合并多股物料，未给出的组分按零计。
    输入　streams 为任意数量的组分质量流量字典，单位 kg/h。
    输出　返回全新的物流字典，空输入得到全零物流。
    """
    return {j: fsum(s.get(j, 0.0) for s in streams) for j in M}


def flow(stream: Stream) -> float:
    """功能　对单股物流的所有组分质量流量求和。
    输入　stream 为组分质量流量字典。
    输出　总质量流量，kg/h。
    """
    return fsum(stream.values())


def capacity(stream: Stream, p: dict) -> float:
    """功能　按水和非水组分分别计算热容流率。
    输入　stream 为物流，p 提供液水和干物质比热。
    输出　热容流率，kJ/(h·K)。
    """
    return ((flow(stream) - stream["W"]) * p["dry_cp"]
            + stream["W"] * p["water_cp"])


def amount(stream: Stream, element: str) -> float:
    """功能　由各组分摩尔质量及所含原子数核算元素或酰基。
    输入　stream 为物流，element 为元素符号或 acyl。
    输出　该元素或酰基的摩尔流率，kmol/h。
    """
    return fsum(mass / M[j] * COUNTS[j].get(element, 0) for j, mass in stream.items())


def react(stream: Stream, stoich: dict, extent_kmol_h: float) -> None:
    """功能　按化学计量扣除反应物、加入产物，消除微小舍入尾差。
    输入　stream 为待更新物流，stoich 为带正负号的计量数，extent_kmol_h 为反应进度。
    输出　原地更新 stream，不返回数值，反应物不足时报错。
    """
    if extent_kmol_h < -1e-12:
        raise ValueError("反应进度为负")
    for j, nu in stoich.items():
        new_mass = stream[j] + M[j] * nu * extent_kmol_h
        if new_mass < -1e-8:
            raise ValueError("反应物 {} 不足，余量 {} kg/h".format(j, new_mass))
        stream[j] = max(0.0, new_mass)


def describe(stream: Stream, temperature_c=None) -> dict:
    """功能　计算流量、化验指标及磷脂代表组分含量。
    输入　stream 为组分质量流量，temperature_c 为可选温度 °C。
    输出　返回含组分副本的单股物流明细，零流量的浓度为 None。
    """
    total = flow(stream)

    def fraction(key, scale):
        """功能　将单组分质量占比换为百分数或 ppm。
        输入　key 为组分代码，scale 为换算倍数，读取外层 stream 和 total。
        输出　返回换算后的浓度，零流量返回 None。
        """
        return scale * stream[key] / total if total else None

    return {
        "mass_kg_h": total,
        "temperature_c": temperature_c if total else None,
        "components_kg_h": stream.copy(),
        "ffa_pct": fraction("HA", 100),
        "ffa_av_mg_koh_g": fraction("HA", 100 / AV_TO_FFA),
        "soap_ppm": fraction("NaA", 1e6),
        "phosphorus_ppm": 1e6 * amount(stream, "P") * ATOMIC["P"] / total if total else None,
        "moisture_pct": fraction("W", 100),
        "impurities_pct": fraction("IM", 100),
        "tag_pct": fraction("TAG", 100),
        "neutral_oil_pct": 100 * neutral_oil(stream) / total if total else None,
        "phospholipids_ppm": (1e6 * fsum(v for j, v in stream.items()
                                          if "PA" in j or j.startswith("PC")) / total
                              if total else None),
    }
