"""按工艺顺序收集参数。只做输入校验和补值，不运行反应或分离。"""

from math import isfinite
from .组分与物性 import AV_TO_FFA
from ..工序01_进料.参数 import FIELDS as 进料参数
from ..工序02_磷酸反应.参数 import FIELDS as 磷酸反应参数
from ..工序03_配碱.参数 import FIELDS as 配碱参数
from ..工序04_碱反应.参数 import FIELDS as 碱反应参数
from ..工序05_离心脱皂.参数 import FIELDS as 离心脱皂参数
from ..工序06_水洗离心.参数 import FIELDS as 水洗离心参数
from ..工序07_真空干燥.参数 import FIELDS as 真空干燥参数

# 各工序共享一份校验后的参数字典。禁止重名覆盖上游定义。
FIELDS = {}
for group in (进料参数, 磷酸反应参数, 配碱参数, 碱反应参数, 离心脱皂参数, 水洗离心参数, 真空干燥参数):
    duplicates = set(group).intersection(FIELDS)
    if duplicates:
        raise ValueError("不同工序存在重名参数 " + ", ".join(sorted(duplicates)))
    FIELDS.update(group)

# 实测值与对应配方不能同时输入，报告也用此表标识未采用的默认值。
ALTERNATIVES = (
    ("acid_solution_kg_h", ("acid_excess_pct",)),
    ("lye_stock_kg_h", ("excess_naoh_pct", "working_pct")),
    ("wash_water_kg_h", ("wash_water_pct",)),
    ("citric_solution_kg_h", ("citric_kg_t",)),
    ("wet_oil_target_pct", ("wash_water_carry",)),
    ("product_moisture_target_pct", ("evaporation_fraction",)),
)

REQUIRED = ("feed_t_h", "phosphorus_ppm", "moisture_pct", "impurities_pct")
POSITIVE = ("acid_ref_mmol_kg", "ref_feed_t_h", "ref_current_a", "ref_oil_m3_h", "ref_lye_m3_h",
            "ref_ffa_kmol_h", "ref_base_kmol_h", "ref_time_min", "ref_kb_kmol_m3",
            "feed_t_h", "acid_pct", "stock_pct", "working_pct", "lye_density_kg_m3",
            "oil_density_kg_m3", "ffa_kb_kmol_m3", "mixing_factor", "nano_current_a",
            "dryer_pressure_kpa", "vapor_enthalpy_kj_kg", "dry_cp", "water_cp",
            "steam_delta_h_kj_kg", "heating_efficiency")


def _check_number(name, x, spec):
    """功能　排除布尔值、非有限数、越界值和不允许的零值。
    输入　name 为字段名，x 为输入数值，spec 为参数定义。
    输出　通过时不返回数值，异常时抛出含参数名的 ValueError。
    """
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not isfinite(x):
        raise ValueError("{} 必须是有限数值，单位 {}".format(name, spec.unit))
    if spec.low is not None and x < spec.low or spec.high is not None and x > spec.high:
        raise ValueError("{} 超出取值范围，单位 {}".format(name, spec.unit))
    if name in POSITIVE and x <= 0 or spec.unit == "°C" and x <= -273.15:
        raise ValueError("{} 必须大于物理下限".format(name))


def resolve(case: dict) -> dict:
    """功能　补齐默认值，核对酸价、配方与实投、反算条件及互斥约束。
    输入　case 为调用方提交的单一工况字典。
    输出　返回新参数字典 p，输入矛盾或缺项时抛出 ValueError。
    """
    if not isinstance(case, dict):
        raise ValueError("输入应为字典")
    if "ester_conversion" in case or "tag_conversion" in case:
        raise ValueError("新版转化率由余碱联立求解。配方预留请用 pl_reserve_fraction，动力学请用 pl_bond_k 或 tag_bond_k")
    unknown = set(case) - set(FIELDS)
    if unknown:
        raise ValueError("未定义的参数 " + ", ".join(sorted(map(str, unknown))))
    p = {}
    for key, spec in FIELDS.items():
        x = case.get(key, spec.default)
        if key == "ffa_model":
            if x not in ("cstr", "legacy"):
                raise ValueError("ffa_model 仅支持 cstr / legacy")
        elif key == "foots_basis":
            if x not in ("dry", "wet", "entrainment"):
                raise ValueError("foots_basis 仅支持 dry / wet / entrainment")
        elif x is None:
            if key in REQUIRED or spec.default is not None:
                raise ValueError("缺少参数 " + key)
        else:
            _check_number(key, x, spec)
        p[key] = x

    if p["nhp_p_ppm"] is not None and p["nhp_fraction"] is not None:
        raise ValueError("非水化磷脂磷独立估计值与非水化分率只能填一项")
    if p["acid_k"] is not None and ("acid_conversion" in case or "acid_ref_mmol_kg" in case):
        raise ValueError("直接给定酸解速率常数时不能同时指定反算基准")
    if p["acid_k"] is None and p["acid_conversion"] == 1:
        raise ValueError("有限速率的参考酸解转化率必须小于 1")

    if p["ffa_model"] == "cstr":
        if p["ffa_conversion"] == 1:
            raise ValueError("有限传质不能以 100% 为参考，计量上限检查请使用 legacy")
        if p["ffa_k_mix_ref_min"] is not None and "ffa_conversion" in case:
            raise ValueError("直接给传质系数与给参考转化率只能选一项")
        if p["nano_current_a"] is not None and p["mixing_factor"] is not None:
            raise ValueError("nano_current_a 与 mixing_factor 不可同时指定")
    if p["acid_value"] is not None:
        av = p["acid_value"] - p["other_acid_value"]
        if av < 0:
            raise ValueError("非 FFA 酸价大于总酸价")
        calculated = av * AV_TO_FFA
        if p["ffa_pct"] is None:
            p["ffa_pct"] = calculated
        elif abs(p["ffa_pct"] - calculated) > 0.005 * (1 + AV_TO_FFA):
            raise ValueError("酸价和 FFA 超出两位小数联合舍入差，请核对口径")
    elif p["ffa_pct"] is None or p["other_acid_value"]:
        raise ValueError("请给 ffa_pct 或 acid_value，其他酸度必须与酸价同报")

    paired = p["lye_stock_kg_h"] is not None
    if paired != (p["dilution_water_kg_h"] is not None):
        raise ValueError("实投原碱与配水必须成对输入，未投的一项填 0")
    if p["premix_kg_h"] and not paired:
        raise ValueError("使用 S10 时请明示 S7、S8 实投量，仅预配时两项填 0")
    if not paired and p["working_pct"] > p["stock_pct"]:
        raise ValueError("配方工作液浓度不可高于原液浓度")
    for observed, controls in ALTERNATIVES:
        for control in controls:
            if p[observed] is not None and control in case:
                raise ValueError("{} 与 {} 不可同时指定".format(observed, control))
    if p["foots_basis"] != "dry" and "foots_oil_pct" not in case:
        raise ValueError("改变夹油基准时请明确指定 foots_oil_pct")
    if p["foots_oil_pct"] >= 100 or p["wash_oil_loss"] >= 1:
        raise ValueError("夹油输入导致油相消失或分母为零")
    if p["foots_moisture_target_pct"] is not None and p["foots_basis"] != "dry":
        raise ValueError("皂脚水分反算需要独立的干基中性油含量")
    for key in ("wet_oil_target_pct", "product_moisture_target_pct", "foots_moisture_target_pct"):
        if p[key] is not None and p[key] >= 100:
            raise ValueError(key + " 必须小于 100%")
    return p
