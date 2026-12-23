"""从项目自带的历史窗口重跑整套基准。仅写 results 与生成的参数索引。"""

import csv
import io
import sys
import json
from pathlib import Path

from neutralization import simulate
from neutralization.display import MODES, ROUTES, chinese, save_chinese
from neutralization.calibration import calibrate, compare_ffa
from neutralization.parameters import FIELDS
from neutralization.sensitivity import sensitivity

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"  # 兼容旧程序的原始数据
CHINESE = RESULTS / "中文"    # 项目使用者直接打开的中文结果


def read(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8-sig"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)
                    + "\n", encoding="utf-8")


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def scan_rows(version, scan):
    curves = dict(scan["scans"], fixed_dose_ffa=scan["fixed_dose_ffa"])
    for name, curve in curves.items():
        for point in curve["points"]:
            row = dict(version=version, factor=name, value=point["value"])
            row.update(point["outputs"])
            for key in ("ffa_limited", "acidulation_limiter", "available_for_soap_kmol_h",
                        "accessible_soap_kmol_h", "soap_to_acid_kmol_h", "mass_error_pct"):
                row[key] = point[key]
            yield row


def main():
    RESULTS.mkdir(exist_ok=True)
    windows = read("data/windows.json")
    report = calibrate(windows)
    comparison = compare_ffa(windows)
    write_json(RESULTS / "ffa_comparison.json", comparison)
    save_chinese(RESULTS, "中和反应新旧模型对照", comparison)
    save_chinese(RESULTS, "分离参数反演与验证", report)
    write_json(RESULTS / "calibration.json", report)
    replay = read("examples/replay.json")
    cases = {"feed": read("examples/feed.json"), "replay": replay,
             "candidate": dict(replay, **report["parameters"])}
    streams, scans = [], []
    for name, case in cases.items():
        result = simulate(case)
        write_json(RESULTS / (name + ".json"), result)
        save_chinese(RESULTS, MODES[name], result)
        for index in range(1, 30):
            key = "S" + str(index)
            current = dict(result["streams"][key])
            components = current.pop("components_kg_h")
            row = dict(version=name, stream=key, **current)
            row.update({code + "_kg_h": mass for code, mass in components.items()})
            streams.append(row)
        if name != "feed":
            scan = sensitivity(case)
            filename = "sensitivity.json" if name == "replay" else "sensitivity_candidate.json"
            write_json(RESULTS / filename, scan)
            save_chinese(RESULTS, MODES[name] + "敏感性", scan)
            scans.extend(scan_rows(name, scan))
        print("{}  湿基得率 {:.5f}%  中和油残皂 {:.3f} ppm".format(
            MODES[name], result["summary"]["yield_pct"], result["streams"]["S25"]["soap_ppm"]))
    write_rows(RESULTS / "streams.csv", streams)
    write_rows(RESULTS / "sensitivity.csv", scans)
    write_json(ROOT / "docs" / "parameters.json",
               {k: dict(v._asdict()) for k, v in FIELDS.items()})
    validation = []
    for group in ("training", "holdout"):
        for sample in report[group]["predictions"]:
            row = dict(group=group, date=sample["date"], lab_row=sample["lab_row"],
                       feed_ffa_pct=sample["feed_ffa_pct"], ffa_limited=sample["ffa_limited"])
            for field in ("nano_current_a", "mixing_source", "mixing_factor", "ffa_conversion"):
                row[field] = sample[field]
            for route in ("observed", "original", "calibrated",
                          "feed_only_original", "feed_only_calibrated"):
                row.update({route + "_" + key: val for key, val in sample[route].items()})
            validation.append(row)
    write_rows(RESULTS / "validation.csv", validation)
    # 中文表头、场景名称和物流名称统一由展示层生成，原始数值保持不变。
    for title, data in (("各股物流与组分", streams), ("单因素敏感性", scans), ("历史工况验证", validation)):
        write_rows(CHINESE / (title + ".csv"), chinese(data))
    print("中文结果目录", CHINESE)
    for route in ("original", "calibrated"):
        score = report["holdout"][route]["s25_soap_ppm"]
        print("留出组{}，共 {} 个时段，中和油残皂平均绝对误差 {:.3f} ppm".format(ROUTES[route], score["n"], score["mae"]))


if __name__ == "__main__":
    if not sys.stdout.isatty() and hasattr(sys.stdout, "buffer"):
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
    main()
