"""直接运行本文件，或在 IDE 中打开项目后修改 case。无需安装第三方库。"""

import io
import sys

from neutralization import simulate

case = {
    "feed_t_h": 33.108177534490814,  # 湿基脱胶油 t/h
    "ffa_pct": 0.86,               # 油酸计 %，也可改为 "acid_value": 1.71
    "phosphorus_ppm": 145,         # 元素磷 mg/kg
    "moisture_pct": 0.14,          # 质量 %
    "impurities_pct": 0.08,        # 独立杂质 %
    "feed_temp_c": 30.45666,       # 进油温度 °C
}


def main():
    result = simulate(case)
    print("仅进料预测，使用预设配方和原始分离参数")
    print("物流   流量 kg/h    FFA %    皂 ppm   磷 ppm   水分 %")
    for name in ("S1", "S5", "S13", "S14", "S15", "S19", "S23", "S25"):
        stream = result["streams"][name]
        if stream["mass_kg_h"]:
            print("{:<4} {:10.3f} {:8.4f} {:9.2f} {:8.2f} {:8.4f}".format(
                name, stream["mass_kg_h"], stream["ffa_pct"], stream["soap_ppm"],
                stream["phosphorus_ppm"], stream["moisture_pct"]))
    print("得率 {yield_pct:.4f}%   炼耗 {loss_pct:.4f}%".format(**result["summary"]))
    print("全段质量相对误差 {:.3g}%".format(result["balance"]["relative_error_pct"]))
    basis = {"dry": "干基中性油", "wet": "湿基中性油", "entrainment": "进机 TAG 夹带"}
    print("皂脚核算采用{}，输入 {:.3f}%。".format(
        basis[result["inputs"]["foots_basis"]], result["inputs"]["foots_oil_pct"]))
    print("结果用于离线核算，残皂和实测得率仍待核实。")
    for warning in result["warnings"]:
        print("提示", warning)


if __name__ == "__main__":
    # 旧版 Windows Python 在重定向时可能默认写入本地代码页。
    if not sys.stdout.isatty() and hasattr(sys.stdout, "buffer"):
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
    main()
