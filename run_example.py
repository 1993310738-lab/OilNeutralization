"""直接运行本文件，或在 IDE 中打开项目后修改 examples/feed.json。无需安装第三方库。"""

import io
import sys

from read_model import ROOT, read_json
from neutralization import simulate
from neutralization.display import message, save_chinese, show_reaction, show_streams

# 日常更换进料只改这个文件。流量为 t/h，游离脂肪酸、水分和杂质用 %，总磷用 ppm。
case = read_json("examples/feed.json")


def main():
    result = simulate(case)  # 计算整股油及外排物流，保留完整的原始数值
    print("仅进料预测，使用预设配方和原始分离参数")
    show_reaction(result)
    show_streams(result["streams"], ("S1", "S2", "S3", "S6", "S9", "S12", "S13", "S14",
                                     "S15", "S16", "S17", "S19", "S23", "S25", "S26"))
    print("得率 {yield_pct:.4f}%   炼耗 {loss_pct:.4f}%".format(**result["summary"]))
    print("全段质量相对误差 {:.3g}%".format(result["balance"]["relative_error_pct"]))
    basis = {"dry": "干基中性油", "wet": "湿基中性油", "entrainment": "进机中性油夹带"}
    print("皂脚核算采用{}，输入 {:.3f}%。".format(
        basis[result["inputs"]["foots_basis"]], result["inputs"]["foots_oil_pct"]))
    print("结果用于离线核算，残皂和实测得率仍待核实。")
    for warning in result["warnings"]:
        print("提示", message(warning))
    print("本次中文结果已保存至", save_chinese(ROOT / "results", "仅进料预测", result))


if __name__ == "__main__":
    # 旧版 Windows Python 在重定向时可能默认写入本地代码页。
    if not sys.stdout.isatty() and hasattr(sys.stdout, "buffer"):
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
    main()
