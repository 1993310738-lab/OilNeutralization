"""读码示例。运行 python read_model.py，或追加 --history 复算历史窗口。

仅从项目内读取 JSON，调用原求解器，不改模型参数文件或 results。
可从 PyCharm 进入 main()，在 result = simulate(case) 处按 F7 单步进入。
"""

import argparse
import io
import json
import sys
from pathlib import Path

from neutralization import simulate


ROOT = Path(__file__).resolve().parent


def read_json(relative_path):
    """相对于本脚本找文件，IDE 选的工作目录不影响读取。"""
    with (ROOT / relative_path).open(encoding="utf-8-sig") as source:
        return json.load(source)


def trace_case(result):
    """顺着一股油，查看输入、反应进度、分相和最后的化验指标。"""
    p = result["inputs"]        # 补过默认值的参数，供查看
    streams = result["streams"]
    reaction = result["reaction"]
    primary = result["primary"]
    wash = result["wash"]

    print("\n一、参考参数与本次计算结果。以下各分率均由模型给出。")
    print("参考接触时间为 5 min，本例采用 {:.2f} min。".format(p["reaction_time_min"]))
    # Python 的百分比格式会自动乘 100。带 _pct 的数据已经是百分数。
    print("FFA 转化率     参考 {:.4%}    计算 {:.4%}    受碱限制 {}".format(
        p["ffa_conversion"], reaction["ffa_conversion"], reaction["ffa_limited"]))
    print("皂进入重相比例  参考 {:.4%}    计算 {:.4%}    负荷因子 {:.6f}".format(
        p["soap_efficiency"], primary["soap_efficiency"], primary["load_factor"]))
    print("TAG 皂化率     参考 {:.6%}  计算 {:.6%}  综合修正系数 {:.6f}".format(
        p["tag_conversion"], reaction["tag_conversion"], reaction["tag_factor"]))
    print("水洗分配系数 {:.3f}，酸解后皂分入水相 {:.4%}，全水洗段表观脱皂 {:.4%}。".format(
        p["soap_partition"], wash["soap_water_fraction"], wash["apparent_soap_efficiency"]))

    print("\n二、碱先给谁？依次看 reaction.py 中的 consume 和酯键皂化。")
    lye = result["lye"]
    print("理论 NaOH {:.4f} kg/h，投加 {:.4f} kg/h，反应后剩 {:.4f} kg/h。".format(
        lye["theoretical_kg_h"], lye["pure_naoh_kg_h"], reaction["remaining_naoh_kg_h"]))
    pool = reaction["remaining_naoh_kmol_h"]
    print("初始 NaOH 为 {:.6f} kmol/h。".format(pool["initial"]))
    print("反应名            反应进度 kmol/h    此步后剩余 NaOH kmol/h")
    for key in ("phosphate_1", "phosphatidic", "ffa", "phosphate_2", "esters", "tag"):
        print("{:<15}  {:12.6f}             {:12.6f}".format(
            key, reaction["extents_kmol_h"][key], pool[key]))
    print("最后一行每皂化 1 mol TAG 需 3 mol NaOH。")

    print("\n三、沿物流追踪质量。HA 是 FFA，NaA 是皂，TAG 是中性油。")
    print("物流     总量 kg/h     HA kg/h    NaA kg/h    TAG kg/h      水 kg/h    FFA %    皂 ppm")
    for sid in ("S1", "S11", "S12", "S13", "S15", "S14", "S18", "S19", "S23", "S25", "S26"):
        s = streams[sid]
        m = s["components_kg_h"]
        print("{:<4} {:12.3f} {:11.4f} {:11.4f} {:11.3f} {:11.3f} {:8.4f} {:10.2f}".format(
            sid, s["mass_kg_h"], m["HA"], m["NaA"], m["TAG"], m["W"],
            s["ffa_pct"], s["soap_ppm"]))
    print("仅列主要组分。S15、S23、S26 分别为皂脚、废水和蒸出水。")
    # 以组分流量直接核对效率，不用两股油的 ppm 直接相除。
    before = streams["S13"]["components_kg_h"]["NaA"]
    after = streams["S14"]["components_kg_h"]["NaA"]
    if before > 0:
        print("一级脱皂率复核  1 − {:.6f} / {:.6f} = {:.4%}".format(
            after, before, 1 - after / before))
    print("湿基得率 {:.5f}%    总质量相对误差 {:.3g}%".format(
        result["summary"]["yield_pct"], result["balance"]["relative_error_pct"]))
    for message in result["warnings"]:
        print("提示", message)


def compare(case):
    """每次从原始输入复制一份，只改一个键，便于判断哪条公式在起作用。"""
    print("\n四、单因素试算。其余输入与 replay.json 相同。以下均为模拟值。")
    print("输入变化                      FFA转化%  TAG损失kg/h  脱皂率%  S14皂ppm  S25皂ppm  S25水分%")
    changes = [
        ("baseline", None), ("reaction_time_min", 2.5), ("reaction_time_min", 10),
        ("lye_stock_kg_h", 120), ("reaction_temp_c", 81),
        ("separator_temp_c", 80), ("separator_temp_c", 90),
        ("backpressure_kpa", 450), ("wash_water_kg_h", 2400), ("dryer_pressure_kpa", 8),
    ]
    for name, value in changes:
        changed = case.copy()
        label = name
        if value is not None:
            changed[name] = value
            label += "=" + str(value)
        r = simulate(changed)
        s = r["streams"]
        print("{:<28} {:9.4f} {:11.4f} {:10.4f} {:10.2f} {:9.2f} {:9.5f}".format(
            label, 100 * r["reaction"]["ffa_conversion"], r["reaction"]["tag_loss_kg_h"],
            100 * r["primary"]["soap_efficiency"], s["S14"]["soap_ppm"],
            s["S25"]["soap_ppm"], s["S25"]["moisture_pct"]))
        for message in r["warnings"]:
            print("  提示", message)
    print("背压系数默认 0。干燥压力只参与物性检查。上述改变不是操作建议。")


def history():
    """可选。按项目原筛选规则，逐时段复算。入选时段仅由运行条件决定。"""
    from neutralization.calibration import FEED, OPERATION, calibrate

    rows = read_json("data/windows.json")
    report = calibrate(rows)
    by_date = {row["date"]: row for row in rows}
    print("\n五、原参数实投回放。转化率和分离率来自模型，非仪器实测。")
    total, at_ref, limited = 0, 0, 0
    gap_cases = []  # 只做一致性检查，每次仍用实投 S7、S8，不用化验校正模型
    for key, label in (("training", "5–7 月"), ("holdout", "8 月")):
        group = report[key]
        runs = []
        for entry in group["predictions"]:
            raw = by_date[entry["date"]]
            case = {k: raw["feed"][k] for k in FEED}
            case.update({k: raw["operation"][k] for k in OPERATION})
            runs.append(simulate(case))  # 未向 simulate 传入化验出口或候选参数
            # 把动力学目标放宽到 100%，保留碱的计量约束。只比较 S14，不用酸洗后的 S25。
            upper = simulate(dict(case, ffa_conversion=1.0))
            measured = raw["observed"]["s14_ffa_pct"]
            predicted = upper["streams"]["S14"]["ffa_pct"]
            if measured is not None and predicted > measured + 1e-9:
                gap_cases.append((predicted - measured, entry["date"], predicted, measured,
                                  upper["reaction"]["ffa_conversion"]))
        if not runs:
            continue
        at = sum(abs(r["reaction"]["ffa_conversion"] - r["inputs"]["ffa_conversion"])
                 < 1e-10 for r in runs)
        lim = sum(r["reaction"]["ffa_limited"] for r in runs)
        eta = [r["primary"]["soap_efficiency"] for r in runs]
        total += len(runs)
        at_ref += at
        limited += lim
        print("{}，入选 {}，达到 FFA 参考值 {}，碱受限 {}，脱皂率 {:.4%} 至 {:.4%}。".format(
            label, len(runs), at, lim, min(eta), max(eta)))
        print("  S25 残皂平均绝对误差，原参数 {:.2f} ppm，候选参数 {:.2f} ppm。".format(
            group["original"]["s25_soap_ppm"]["mae"],
            group["calibrated"]["s25_soap_ppm"]["mae"]))
    print("共 {} 个时段，{} 个达到参考值，{} 个碱受限。".format(total, at_ref, limited))
    print("仅用 5–7 月反演出的候选值", report["parameters"])
    print("\n六、反事实检查。把 FFA 目标提到 100%，仍受投碱量和耗碱顺序限制。")
    print("有 {} 个时段 S14 的 FFA 仍高于同刻化验，其中 {} 个高出 0.005 个百分点以上。".format(
        len(gap_cases), sum(item[0] > 0.005 for item in gap_cases)))
    if gap_cases:
        gap, date, predicted, measured, x = max(gap_cases)
        print("差值最大的时段 {}，转化率 {:.4%}，S14 计算 {:.5f}%，化验 {:.3f}%。".format(
            date, x, predicted, measured))
    print("0.005 是显示到 0.01% 时的半个末位，仅作差值参照。")
    print("还需检查时滞、实际碱浓度、流量及反应假设。该检查不能单独判定工厂缺碱。")


def main():
    parser = argparse.ArgumentParser(description="读懂中和模型，追踪一股油和两个 97%")
    parser.add_argument("--history", action="store_true", help="追加训练和留出时段复算")
    args = parser.parse_args()
    case = read_json("examples/replay.json")
    result = simulate(case)  # 在这一行加断点，按 F7 可进入 model.py
    trace_case(result)
    compare(case)
    if args.history:
        history()


if __name__ == "__main__":
    if not sys.stdout.isatty() and hasattr(sys.stdout, "buffer"):
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
    main()
