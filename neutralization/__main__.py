"""命令行调用，与字典 API 共用求解函数。"""

import argparse
import json
import sys
from pathlib import Path

from .calibration import calibrate
from .model import simulate
from .display import chinese
from .parameters import FIELDS
from .sensitivity import sensitivity


def _read(path):
    with path.open(encoding="utf-8-sig") as file:
        return json.load(file)


def main():
    parser = argparse.ArgumentParser(description="中和工段稳态计算、敏感性与历史验证")
    parser.add_argument("action", choices=("run", "sensitivity", "calibrate", "parameters"))
    parser.add_argument("input", nargs="?", type=Path, help="算例 JSON 或验证窗口 JSON")
    parser.add_argument("-o", "--output", type=Path, help="输出 JSON 文件，省略则打印")
    parser.add_argument("--raw", action="store_true", help="保留程序接口原始字段，供脚本读取")
    args = parser.parse_args()
    if args.action != "parameters" and args.input is None:
        parser.error("必须指定输入 JSON")
    if args.input and args.output and args.input.resolve() == args.output.resolve():
        parser.error("不能用输出覆盖输入")
    try:
        if args.action == "parameters":
            result = {k: dict(v._asdict()) for k, v in FIELDS.items()}
        else:
            action = {"run": simulate, "sensitivity": sensitivity, "calibrate": calibrate}
            result = action[args.action](_read(args.input))
        if not args.raw:
            result = chinese(result, "fields" if args.action == "parameters" else "")
        text = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(text, encoding="utf-8")
            saved = "已保存至 " + str(args.output) + "\n"
            if not sys.stdout.isatty() and hasattr(sys.stdout, "buffer"):
                sys.stdout.buffer.write(saved.encode("utf-8"))
            else:
                sys.stdout.write(saved)
        else:
            if sys.stdout.isatty() or not hasattr(sys.stdout, "buffer"):
                sys.stdout.write(text)
            else:
                sys.stdout.buffer.write(text.encode("utf-8"))
    except (ValueError, ArithmeticError, OSError, TypeError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
