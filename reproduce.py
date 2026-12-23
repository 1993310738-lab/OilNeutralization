"""从项目自带的历史窗口重跑整套基准。仅写 results 与生成的参数索引。"""

import csv
import json
from pathlib import Path

from neutralization import simulate
from neutralization.calibration import calibrate
from neutralization.parameters import FIELDS
from neutralization.sensitivity import sensitivity

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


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
    report = calibrate(read("data/windows.json"))
    write_json(RESULTS / "calibration.json", report)
    replay = read("examples/replay.json")
    cases = {"feed": read("examples/feed.json"), "replay": replay,
             "candidate": dict(replay, **report["parameters"])}
    streams, scans = [], []
    for name, case in cases.items():
        result = simulate(case)
        write_json(RESULTS / (name + ".json"), result)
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
            scans.extend(scan_rows(name, scan))
        print("{}  Y={:.5f}%  S25 soap={:.3f} ppm".format(
            name, result["summary"]["yield_pct"], result["streams"]["S25"]["soap_ppm"]))
    write_rows(RESULTS / "streams.csv", streams)
    write_rows(RESULTS / "sensitivity.csv", scans)
    write_json(ROOT / "docs" / "parameters.json",
               {k: dict(v._asdict()) for k, v in FIELDS.items()})
    validation = []
    for group in ("training", "holdout"):
        for sample in report[group]["predictions"]:
            row = dict(group=group, date=sample["date"], lab_row=sample["lab_row"],
                       feed_ffa_pct=sample["feed_ffa_pct"], ffa_limited=sample["ffa_limited"])
            for route in ("observed", "original", "calibrated",
                          "feed_only_original", "feed_only_calibrated"):
                row.update({route + "_" + key: val for key, val in sample[route].items()})
            validation.append(row)
    write_rows(RESULTS / "validation.csv", validation)
    for route in ("original", "calibrated"):
        score = report["holdout"][route]["s25_soap_ppm"]
        print("Holdout {}: n={}, MAE={:.3f} ppm".format(route, score["n"], score["mae"]))


if __name__ == "__main__":
    main()
