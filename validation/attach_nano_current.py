"""从现场工作簿更新 2026 年纳米中和候选小时的电流。仅此整理工具使用 openpyxl。"""

import argparse
from datetime import datetime, timedelta
import json
from math import isfinite
from pathlib import Path
from statistics import median
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from neutralization.calibration import _screen


TAG = "YKO-GO-OT147CD.AMX2506A.INTSCL"
CUTOFF = datetime(2026, 8, 17)
KEY = "nano_current_a"


def hourly_current(sheet, starts):
    """每个入选时刻配对起点起的 60 个一分钟时标。缺测、冲突均不插补。"""
    rows = sheet.iter_rows(values_only=True, max_col=2)
    if next(rows, None) != ("Timestamp", TAG):
        raise ValueError("请检查 Sheet2 的 A、B 列时间和实测电流位号")
    minutes = {start: [start + timedelta(minutes=i) for i in range(60)]
               for start in starts}
    needed = {t for hour in minutes.values() for t in hour}
    readings = {}
    for stamp, current in rows:
        if stamp not in needed:
            continue
        if stamp in readings:
            raise ValueError("重复的电流采样时刻 {}".format(stamp))
        if type(current) not in (int, float) or not isfinite(current) or current <= 0:
            raise ValueError("{} 的电流值无效，请检查缺测及设备状态".format(stamp))
        readings[stamp] = current
    missing = needed.difference(readings)
    if missing:
        raise ValueError("缺少 {} 个分钟值，首个为 {}".format(len(missing), min(missing)))
    return {s: median(readings[t] for t in times) for s, times in minutes.items()}


def main():
    from openpyxl import load_workbook

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", help="纳米中和点位_处理后.xlsx 的路径")
    parser.add_argument("--write", action="store_true", help="核对通过后写回 validation/windows.json")
    args = parser.parse_args()
    path = Path(__file__).with_name("windows.json")
    raw = path.read_bytes()
    rows = json.loads(raw.decode("utf-8"))
    selected, _, _ = _screen(rows)
    candidates = {}
    for group in selected.values():
        for row in group:
            ts = datetime.strptime(row["date"], "%Y-%m-%d %H:%M")
            if ts.year == CUTOFF.year and ts < CUTOFF:
                candidates[ts] = row
    if not candidates:
        raise ValueError("没有符合日期及运行条件的纳米中和候选时段")
    book = load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        currents = hourly_current(book["Sheet2"], candidates)
    finally:
        book.close()
    changes = 0
    for ts, value in currents.items():
        op = candidates[ts]["operation"]
        if op.get(KEY) != value:
            op[KEY] = value
            changes += 1
    print("配对 {} 小时，电流中位数范围 {:.2f}–{:.2f} A，差异 {} 条".format(
        len(currents), min(currents.values()), max(currents.values()), changes))
    if args.write and changes:
        newline = "\r\n" if b"\r\n" in raw else "\n"
        text = json.dumps(rows, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        path.write_bytes(text.replace("\n", newline).encode("utf-8"))
        print("已更新", path)


if __name__ == "__main__":
    main()
