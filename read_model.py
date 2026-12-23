"""读码示例。运行 python read_model.py，或追加 --history 复算历史窗口。

读取 examples/replay.json，逐步显示结果并写入 results/中文/实际投料回放.json。
可从 PyCharm 进入 main()，在 result = simulate(case) 处按 F7 单步进入。
"""

import argparse
import io
import json
import sys
from pathlib import Path

from neutralization import simulate
from neutralization.display import (MODES, REACTIONS, STREAMS, input_name, message,
                                    number, save_chinese, show_reaction, show_table)


ROOT = Path(__file__).resolve().parent


def read_json(relative_path):
    """相对于本脚本找文件，IDE 选的工作目录不影响读取。"""
    with (ROOT / relative_path).open(encoding="utf-8-sig") as source:
        return json.load(source)


def trace_case(result):
    """顺着一股油，查看输入、反应进度、分相和最后的化验指标。"""
    p = result["inputs"]        # 补过默认值的参数，供查看
    streams = result["streams"]     # 各股物流的质量、组成和温度
    reaction = result["reaction"]   # 反应进度、转化率和余碱
    primary = result["primary"]     # 一次离心分相结果
    wash = result["wash"]           # 柠檬酸水洗分配与二次离心结果
    lye = result["lye"]             # 工作碱液和理论耗碱量
    print("一、反应与分离结果")
    print("碱反应接触时间 {:.2f} 分钟，工作碱液浓度 {}%。".format(
        p["reaction_time_min"], number(lye["working_pct"])))
    show_reaction(result)
    detail = reaction["cstr"]       # 单罐模型的体积流量和供碱因子
    if detail:
        print("酸调理油 {:.4f} m³/h，工作碱液 {:.4f} m³/h，供碱因子 {:.5f}。".format(
            detail["oil_m3_h"], detail["lye_m3_h"], detail["base_factor"]))
    print("一次离心脱皂率 {:.4%}，中性油皂化率 {:.6%}。".format(
        primary["soap_efficiency"], reaction["tag_conversion"]))
    print("水洗皂分配系数 {:.3f}，水洗表观脱皂率 {}。".format(
        p["soap_partition"], number(wash["apparent_soap_efficiency"], ".4%")))

    print("\n二、各步耗碱顺序")
    print("理论耗碱 {:.4f} kg/h，折百投碱 {:.4f} kg/h，反应后剩余 {:.4f} kg/h。".format(
        lye["theoretical_kg_h"], lye["pure_naoh_kg_h"], reaction["remaining_naoh_kg_h"]))
    pool = reaction["remaining_naoh_kmol_h"]  # 每一步完成后剩余的氢氧化钠，kmol/h
    print("初始氢氧化钠 {:.6f} kmol/h。".format(pool["initial"]))
    show_table(("反应名称", "反应进度 kmol/h", "剩余碱量 kmol/h"),
               [(name, number(reaction["extents_kmol_h"][key], ".6f"), number(pool[key], ".6f"))
                for key, name in REACTIONS.items()])
    print("每皂化 1 mol 中性油消耗 3 mol 氢氧化钠。")

    print("\n三、各股物流及主要组分（流量均为 kg/h）")
    rows = []
    for tag, name in STREAMS.items():
        stream = streams[tag]                 # 该物流的总量和组分
        mass = stream["components_kg_h"]      # 主要组分的质量流量，kg/h
        if stream["mass_kg_h"] > 0:
            row = (name, number(stream["mass_kg_h"], ".3f"))
            rows.append(row + tuple(number(mass[j], ".3f") for j in ("HA", "NaA", "TAG", "W")))
    show_table(("物流名称", "总量", "游离脂肪酸", "钠皂", "中性油", "水"), rows)
    print("仅列有流量的物流。水洗离心废水汇入外排废水，核算时只计一次。")
    # 以组分流量直接核对效率，不用两股油的 ppm 直接相除。
    before = streams["S13"]["components_kg_h"]["NaA"]
    after = streams["S14"]["components_kg_h"]["NaA"]
    if before > 0:
        print("一级脱皂率复核  1 − {:.6f} / {:.6f} = {:.4%}".format(
            after, before, 1 - after / before))
    print("湿基得率 {:.5f}%    总质量相对误差 {:.3g}%".format(
        result["summary"]["yield_pct"], result["balance"]["relative_error_pct"]))
    for text in result["warnings"]:
        print("提示", message(text))


def compare(case):
    """每次从原始输入复制一份，只改一个键，便于判断哪条公式在起作用。"""
    print("\n四、单因素试算（每次只改一项输入）")
    rows = []
    changes = [
        ("baseline", None), ("reaction_time_min", 2.5), ("reaction_time_min", 10),
        ("dilution_water_kg_h", 437.972689), ("nano_current_a", 95), ("nano_current_a", 135),
        ("ffa_model", "legacy"),
        ("lye_stock_kg_h", 120), ("reaction_temp_c", 81),
        ("separator_temp_c", 80), ("separator_temp_c", 90),
        ("backpressure_kpa", 450), ("wash_water_kg_h", 2400), ("dryer_pressure_kpa", 8),
    ]
    for name, value in changes:
        changed = case.copy()
        label = "原始工况"
        if value is not None:
            # 电流和手动混合倍率互斥，指定实投时也不能同时保留配方约束。
            if name == "nano_current_a":
                changed.pop("mixing_factor", None)
            if name == "wash_water_kg_h":
                changed.pop("wash_water_pct", None)
            if name in ("lye_stock_kg_h", "dilution_water_kg_h") and "lye_stock_kg_h" not in case:
                continue
            changed[name] = value
            label = MODES[value] if name == "ffa_model" else "{} {}".format(input_name(name), value)
        r = simulate(changed)
        streams = r["streams"]
        rows.append((label, number(r["reaction"]["ffa_conversion"], ".4%"),
                     number(r["reaction"]["tag_loss_kg_h"]), number(r["primary"]["soap_efficiency"], ".4%"),
                     number(streams["S14"]["soap_ppm"], ".2f"), number(streams["S25"]["soap_ppm"], ".2f")))
    show_table(("变更条件", "中和转化率", "皂化油损 kg/h", "脱皂率", "脱皂油皂 ppm", "中和油皂 ppm"), rows)
    print("背压系数默认 0。干燥压力只参与物性检查。上述改变仅用于比较模型响应。")


def history():
    """可选。按项目原筛选规则，逐时段复算。入选时段仅由运行条件决定。"""
    from neutralization.calibration import _case, calibrate, compare_ffa

    rows = read_json("data/windows.json")
    report = calibrate(rows)
    by_date = {row["date"]: row for row in rows}
    print("\n五、原参数实投回放。转化率和分离率来自模型，非仪器实测。")
    total, matched, limited = 0, 0, 0
    gap_cases = []  # 只做一致性检查，每次仍用实投 S7、S8，不用化验校正模型
    for key, label in (("training", "5–7 月"), ("holdout", "8 月")):
        group = report[key]
        runs = []
        for entry in group["predictions"]:
            raw = by_date[entry["date"]]
            case = _case(raw)
            runs.append(simulate(case))  # 未向 simulate 传入化验出口或候选参数
            # 把动力学目标放宽到 100%，保留碱的计量约束。只比较 S14，不用酸洗后的 S25。
            upper = simulate(dict(case, ffa_model="legacy", ffa_conversion=1.0))
            measured = raw["observed"]["s14_ffa_pct"]
            predicted = upper["streams"]["S14"]["ffa_pct"]
            if measured is not None and predicted > measured + 1e-9:
                gap_cases.append((predicted - measured, entry["date"], predicted, measured,
                                  upper["reaction"]["ffa_conversion"]))
        if not runs:
            continue
        conversions = [r["reaction"]["ffa_conversion"] for r in runs]
        signals = sum(r["reaction"]["cstr"]["mixing_source"] == "current_proxy" for r in runs)
        lim = sum(r["reaction"]["ffa_limited"] for r in runs)
        eta = [r["primary"]["soap_efficiency"] for r in runs]
        total += len(runs)
        matched += signals
        limited += lim
        print("{}，入选 {}，有电流 {}，计量受限 {}，脱皂率 {:.4%} 至 {:.4%}。".format(
            label, len(runs), signals, lim, min(eta), max(eta)))
        print("  游离脂肪酸中和转化率 {:.4%} 至 {:.4%}。".format(min(conversions), max(conversions)))
        print("  中和油残皂平均绝对误差，原参数 {:.2f} ppm，候选参数 {:.2f} ppm。".format(
            group["original"]["s25_soap_ppm"]["mae"],
            group["calibrated"]["s25_soap_ppm"]["mae"]))
    print("共 {} 个时段，{} 个使用电流，{} 个取参考混合倍率，{} 个计量受限。".format(
        total, matched, total - matched, limited))
    print("5–7 月反演的参考脱皂率 {:.4%}，水洗皂分配系数 {:.4f}。".format(
        report["parameters"]["soap_efficiency"], report["parameters"]["soap_partition"]))
    scores = compare_ffa(rows)["summary"]
    print("另列主线候选时段。脱皂油游离脂肪酸平均绝对误差，单位为百分点。")
    for group in ("training", "holdout", "all"):
        for mode, values in scores[group].items():
            score = values["s14_ffa_pct"]
            model_name = "按电流估计混合强度" if mode == "cstr" else MODES[mode]
            print("{}  {}  {} 个时段  {}".format(MODES[group], model_name, score["n"], number(score["mae"], ".5f")))
    print("\n六、反事实检查。把游离脂肪酸转化目标提到 100%，仍受投碱量和耗碱顺序限制。")
    print("有 {} 个时段的脱皂油游离脂肪酸仍高于同刻化验，其中 {} 个高出 0.005 个百分点以上。".format(
        len(gap_cases), sum(item[0] > 0.005 for item in gap_cases)))
    if gap_cases:
        gap, date, predicted, measured, x = max(gap_cases)
        print("差值最大的时段 {}，转化率 {:.4%}，脱皂油计算 {:.5f}%，化验 {:.3f}%。".format(
            date, x, predicted, measured))
    print("0.005 是显示到 0.01% 时的半个末位，仅作差值参照。")
    print("还需检查时滞、实际碱浓度、流量及反应假设。该检查不能单独判定工厂缺碱。")


def main():
    parser = argparse.ArgumentParser(description="读懂中和模型，追踪一股油和两个 97%")
    parser.add_argument("--history", action="store_true", help="追加训练和留出时段复算")
    args = parser.parse_args()
    case = read_json("examples/replay.json")

    result = simulate(case)  # 在这一行加断点，按 F7 可进入 model.py

    path = save_chinese(ROOT / "results", "实际投料回放", result)
    trace_case(result)
    compare(case)
    if args.history:
        history()
    print("\n本次中文结果已保存至", path)


if __name__ == "__main__":
    if not sys.stdout.isatty() and hasattr(sys.stdout, "buffer"):
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
    main()
