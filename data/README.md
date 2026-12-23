# 2026 年 5–8 月中和窗口

[windows.json](windows.json) 保存 93 个现场化验时刻及配套的小时统计量。文件为 UTF-8 数组，可直接使用 Python 标准库读取。运行和复算均无需 Excel 原表。

## 复算

在项目根目录运行以下 Python 代码。

```python
import json
from pathlib import Path
from neutralization.calibration import calibrate

rows = json.loads(Path("data/windows.json").read_text(encoding="utf-8"))
report = calibrate(rows)
print(report["parameters"])
print(report["holdout"]["calibrated"]["s25_soap_ppm"])
```

用 [当前版本回放结果](../results/calibration.json) 核对两项候选参数和 8 月留出误差。单元测试同时覆盖原参数、仅进料路径、反演可行性、留出集隔离和缺测处理。

## 数据来源和配对

品管源为《4-8月品管检验指标数据.xlsx》的 5 月至 8 月工作表。按 B、E、F 三列筛选 CL02、CSBO、NSBO，按 C、D 两列确定采样时刻。每个窗口要求同一行有进油、脱皂油和产品的下列数值，皂脚水分允许缺测。

- `date` 为现场采样时刻，`lab_row` 为当月品管工作表的 Excel 行号。
- `dcs` 记录 DCS 文件名、工作表、起止行号和时间列。文件为《DATA5.1-7.15.xlsx》和《DATA107.15-9.30.xlsx》。从化验时刻起取连续 60 分钟，含起点及其后 59 个时标。逐分钟核对位号，采用 `.INTSCL` 实测值。空白、错误及 `Bad` 不计，不使用设定值，不插补。
- `feed` 和 `operation` 分别提供进料与操作条件。除纳米中和电流采用中位数外，测点给出窗口内有效读数的算术平均数。每个化验窗口只占一个样本。
- `observed` 保存下游现场对照。IM 表示杂质，M&V 暂按水分解释。产品化验暂与干燥后 S25 对照，采样位置和物料时延尚未核实。
- `quality` 保留筛选所需的统计量。`min_valid_points` 是 25 个测点各自有效点数中的最小值。`minimum` 和 `std` 分别保存五个流量测点的最小值和总体标准差，单位同原测点。`feed_max_t_h` 是进油最大值，单位 t/h。

### 模型输入与现场字段

| 数据组 | JSON 键 | 来源 | 单位 |
|---|---|---|---|
| feed | feed_t_h、feed_temp_c | FT2500、TT2500 | t/h、°C |
| feed | ffa_pct、phosphorus_ppm | 品管 L、N | 油酸计 %、mg P/kg |
| feed | moisture_pct、impurities_pct | 品管 P、Q | % |
| operation | acid_solution_kg_h、lye_stock_kg_h | FT2523、FT2520 | kg/h 溶液 |
| operation | dilution_water_kg_h、wash_water_kg_h | FT2522、FT2513 | kg/h |
| operation | acid_temp_c、separator_temp_c | TT2503、TT2512 | °C |
| operation | wash_temp_c、preheat_temp_c | TT2514、TT2516 | °C |
| operation | nano_current_a（选填） | AMX2506A 实测电流的小时中位数 | A |
| observed | s14_ffa_pct、s14_soap_ppm | 品管 AK、AL | 油酸计 %、ppm |
| observed | s15_moisture_pct | 品管 AM | % |
| observed | s25_moisture_pct、s25_impurities_pct | 品管 AT、AU | % |
| observed | s25_ffa_pct、s25_phosphorus_ppm、s25_soap_ppm | 品管 AX、AY、AZ | 油酸计 %、mg P/kg、ppm |

除电流外，上述 10 个 DCS 测点与 LT2505、FT2505、PT2515、SOAP2515、TT2519、FT2515、LT2514、FT2514、PT2512、PT2517A、TT2517B、LT2517A、LT2517B、FT2602 和 FT2524 共同参与 25 点位完整性检查。数据集只保留重做筛选和验证所需的汇总值。核查单个分钟读数仍需回查原工作簿。

### 纳米中和电流的来源与重建

先按下节规则筛选 93 个时段，再对 73 个入选时段中早于 2026 年 8 月 17 日的 60 个主路线候选时段配对电流，包含训练组 54 个和留出组 6 个。8 月 17 日起的 13 个入选时段因设备路线不确定而保留原记录，不填电流。候选日期只用于划定比较范围，不能证明当时的阀位。缺少此字段不等于设备电流为零。

来源为《纳米中和点位_处理后.xlsx》的 Sheet2，按 A 列 Timestamp 精确配对 B 列 `YKO-GO-OT147CD.AMX2506A.INTSCL`。每小时从化验时刻起连续 60 个唯一分钟值均应为正且有限，排除负值缺测标记。当前 60 个候选小时均配齐，小时中位数为 81.25–140.24 A。电流只表示相对负荷，不具有功率单位。C 列压力未参与计算。

如需从现场原表核查配对，可在装有 openpyxl 的环境中，从项目根目录运行以下命令。默认只报告差异，加 `--write` 才会更新候选时段的 `operation.nano_current_a`。缺测、重复时标或位号不符时工具停止，不写回文件。日常仿真和验证无需这个依赖。

```powershell
python tools/attach_nano_current.py 'E:\3研二\益海嘉里\3数据分析\纳米中和\纳米中和点位_处理后.xlsx'
```

## 运行筛选

按阶段 5 式（5-47），用总体标准差除以正均值计算变异系数 CV。按下表顺序记录首条未通过的条件。阈值是此次建模假设，不作为工厂操作限值。

| 逐步筛选条件 | 5–7 月剩余数 | 8 月剩余数 |
|---|---:|---:|
| 同行化验齐全 | 64 | 29 |
| 25 个 PV 各有 60 点 | 59 | 29 |
| FT2500 各点在 25–40 t/h，CV 不超过 2% | 56 | 26 |
| FT2523、FT2520 各点为正，各自 CV 不超过 10% | 56 | 26 |
| FT2522 各点为正，CV 不超过 10% | 56 | 24 |
| FT2513 各点为正，CV 不超过 10% | 55 | 23 |
| TT2512 均温在 80–92 °C | 54 | 19 |

5 月 6、16、31 日和 6 月 16 日 08 时未配到 DCS，7 月 9 日 13 时仅 26 个有效点。全部保留在文件中，缺测写为 `null`。入选窗口中有 9 个训练窗口和 5 个留出窗口的 TT2512 超过 90 °C，黏度取插值上端点，密度差仍按实测温度计算。

## 参数与结果

实现见 [calibration.py](../neutralization/calibration.py)。按阶段 5 式（5-48）至（5-51）先用 S14 皂反推参考皂重相分率，再重算轻相和柠檬酸酸化，用 S25 皂反推有效分配系数。每项取 54 个训练结果的中位数，统一用于训练回放和 8 月留出验证。固定的皂脚干基含油率 39.64% 采用阶段 5 的历史初值，原统计口径为 5–7 月另外筛得的 65 个有皂脚水分和含油的样本。该初值不在此数据集内重新估计。

- `parameters` 为两项候选值。`inversions` 记录各训练窗口的反演结果，不能作为同窗预测的已知参数。
- `training`、`holdout` 分别给出 5–7 月与 8 月的筛选数、排除原因、误差和逐窗预测。`original` 与 `calibrated` 使用实投流量和温度，`feed_only_original` 与 `feed_only_calibrated` 只使用进料信息和模型配方。柠檬酸液用量与浓度在两条路径下均采用假设值。
- `n` 为该指标有效对照数。按式（5-52）计算预测减实测的平均偏差、平均绝对误差和均方根误差。误差单位 `pp` 为百分点，`ppm` 为 mg/kg。皂脚水分分别只有 52 和 17 个有效对照，缺测不影响其他指标。
- `diagnostics` 给出 8 月完整小时的实投成品残皂误差、按训练 FFA 上限分层的误差、超过 80 ppm 的次数、负超量碱次数及 FFA 中和受限次数。全小时结果单列，不改变训练与留出筛选。

本数据仅支持按月分开的历史对照。进出口化验同刻配对，尚未按停留时间、库存或罐区分流校正。厂内残皂上限只用于对照，不能由此确认实际得率或直接制定投药指令。
