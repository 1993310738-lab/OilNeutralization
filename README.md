# OilNeutralization · 脱胶豆油中和工段

从加酸前 S1 进油算到 S25 中和油。计入 S15 湿皂脚、S23 净废水和 S26 蒸出水，洗涤酸用柠檬酸，无回用。项目可以离线运行。Python 3.6.5、3.12.14 已测试，运行与测试仅用标准库。

**先读结果边界**　主例按干基中性油 39.64%、5% 无水基柠檬酸液 1.50 kg/t 的情景计算。两套分离参数对残皂的预测有明显差异。8 月 19 个窗口修正后残皂平均绝对误差仍为 45.68 ppm，跨罐存量尚未核实。请用于离线研究，不可直接作为现场投药指令或验收依据。项目含本地运行与化验摘要，外发前请核对数据授权。

## 从一个例子开始

用 PyCharm 或 VS Code 打开本目录，可直接运行 [run_example.py](run_example.py)。或在 PowerShell 执行以下命令。

```powershell
Set-Location -LiteralPath 'F:\模拟软件建模\OilNeutralization'
python run_example.py
```

这个例子只给进料，按默认配方预测得率 97.82791%。要复核阶段 5 的实投主例，用 [replay.json](examples/replay.json)，对应得率 97.82137%。二者给液量和温度不同。

```powershell
python -m neutralization run examples/replay.json -o results/local/my_run.json
python -m neutralization sensitivity examples/replay.json -o results/local/my_scan.json
python -m neutralization calibrate data/windows.json -o results/local/my_fit.json
python -m neutralization parameters -o results/local/fields.json
python -m unittest discover -s tests -v
```

命令中的 `-o` 可省略，此时打印 JSON。给出路径时会覆盖该输出文件。使用 [reproduce.py](reproduce.py) 重建 results 中的基准文件及 docs/parameters.json。自定义试验放在 results/local 或另外的目录。重跑不会覆盖原始 Excel、输入示例或阶段报告。

## 直接调用字典接口

```python
from neutralization import simulate

case = {
    "feed_t_h": 33.108177534490814,  # 湿基 t/h
    "ffa_pct": 0.86,                 # 油酸当量质量 %
    "phosphorus_ppm": 145,           # mg P/kg
    "moisture_pct": 0.14,
    "impurities_pct": 0.08,
}
r = simulate(case)
print(r["summary"]["yield_pct"])
print(r["streams"]["S25"]["soap_ppm"])
print(r["streams"]["S15"]["components_kg_h"]["TAG"])
print(r["balance"]["relative_error_pct"], r["warnings"])
```

### 修改工况

- `feed_t_h` 是实际设备进油负荷。先按实际负荷运行，再从 `summary.consumption_kg_t` 取每吨单耗。填成 1 t/h 会改变离心分离效率和乳液负荷。历史筛选区间为 25–40 t/h。
- `reaction_time_min` 为零时按无接触极限处理，S11 至 S12 的全部反应进度均为零，仅用于边界测试。正接触时间下磷脂酯键使用给定综合转化率。
- `results/sensitivity.json` 的 `limits` 给出当前固定投碱工况下的 FFA 计量交点及酸化受限项切换的参考皂分离效率。交点无定义时为 null。这些数值随工况变化，不作为设备操作限制。
- 入口可用 `acid_value`（mg KOH/g）替代 `ffa_pct`，有其他滴定酸度时另填 `other_acid_value`。二者同时出现时先检查舍入一致性。
- 以 `_pct` 结尾的输入给百分数。0.86 表示 0.86%，超量碱 0.005 表示每吨进油额外 0.05 kg 纯 NaOH。效率是 0 至 1 分率。压力 `dryer_pressure_kpa` 是绝压。
- 仅给进料时使用配方。实投磷酸液与 `acid_excess_pct` 互斥。S7 和 S8 要成对输入，已知实投后不能再锁定 `working_pct` 或 `excess_naoh_pct`。如只使用 S10 独立预配液，给 S7 和 S8 各填 0。洗水、柠檬酸也各自在实投和配方间二选一。
- `foots_basis` 支持 `dry`、`wet`、`entrainment`。后两项必须明确给出 `foots_oil_pct`。独立夹带率模式以进机 TAG 为分母。干基模式可用 `foots_moisture_target_pct` 反推 S15 的水分率，保持其他水溶物分率独立。不能将总萃取物直接视作 TAG。
- 可用 `wet_oil_target_pct` 反求 S19 水相夹带率，或用 `product_moisture_target_pct` 反求干燥蒸发量。不要把用于反求的化验值再列入精度检验。
- 拷贝 `r["specified"]` 继续改工况。`r["inputs"]` 包含未启用分支的默认值，直接回传会触发互斥参数校验。输入错误抛出 `ValueError`，质量账异常抛出 `ArithmeticError`。
- [参数索引](docs/parameters.json) 由代码生成，列出每个字段及单位。low 和 high 为外层校验边界，正值、严格小于 100% 及互斥条件另见 [parameters.py](neutralization/parameters.py)。数值边界不代表厂内操作范围。

## 输出和文件

| 入口 | 内容 |
|---|---|
| [阶段 6 报告](docs/阶段6_敏感性与模型扩展.html) | 原参数与候选参数的五因素扫描、校准方法和适用限制 |
| [仅进料](examples/feed.json) · [实投](examples/replay.json) · [候选](examples/candidate.json) | 候选示例使用训练中位数，不替换全局初值 |
| [主例 JSON](results/replay.json) | 反应、分离、干燥、每股物流、总量与告警 |
| [物流表](results/streams.csv) | 三个场景各 29 股，组分列为 kg/h，零流量浓度留空 |
| [敏感性表](results/sensitivity.csv) | 两版参数各 5 个因素，每个取 5 点，另含固定投碱 FFA 对照 |
| [验证表](results/validation.csv) · [反演详情](results/calibration.json) | 每个入选窗口的化验和四条预测路径，含 5–7 月和 8 月分组 |
| [数据说明](data/README.md) | 历史数据来源、时标、筛选与字段含义 |

每股物流中的 `temperature_c` 未知时为 null。S30、S31 属边界外产品去向，未假定分流比例。S21、S22 无回用时为零。S20 与 S23 不重复计量。总得率按湿基 S1 和 S25，TAG 回收率另列。蒸汽 `steam_2516` 仅是湿油预热器的等效单耗。

**组分代码**　TAG 为中性油，HA 为游离油酸，NaA 为钠皂，Gly 为甘油，W 为水，IM 为独立杂质。A、B 为磷酸和 NaOH，P1、P2 为磷酸二氢钠与磷酸氢二钠。Ca、Mg 在物流中指磷酸氢钙、磷酸氢镁，元素账中则指相应金属。PC 为可水化磷脂代表物，CaPA、MgPA 为金属磷脂，H2PA 与 NaPA 为磷脂酸及单钠形式。三类骨架末尾的 1、2 代表单、双脱酰，C0 至 C3 是柠檬酸及其等效钠盐。

## 如何维护

| 要修改的内容 | 入口文件 | 修改后优先检查 |
|---|---|---|
| 参数、单位、互斥关系 | [parameters.py](neutralization/parameters.py) | FIELDS 和 resolve，同步生成参数索引 |
| 分子式与化学计量 | [chemistry.py](neutralization/chemistry.py) | COUNTS、原子量、酰基守恒和新物种分相 |
| 进料、酸解、配碱、反应 | [reaction.py](neutralization/reaction.py) | 分步耗碱、TAG 与磷脂皂化、水和钠 |
| 脱皂、夹油、柠檬酸洗 | [separation.py](neutralization/separation.py) | 分率边界、湿基干基换算、反求水分 |
| 干燥与热量 | [drying.py](neutralization/drying.py) | 物性基准、有效焓差、供热与散热 |
| 编排、守恒、得率 | [model.py](neutralization/model.py) · [balance.py](neutralization/balance.py) | 边界股及各单元、湿基与 TAG 分母 |
| 反演与跨月验证 | [calibration.py](neutralization/calibration.py) | 更换月份时修改筛选与分组，重新留出验证数据 |
| 灵敏度和候选点预测 | [sensitivity.py](neutralization/sensitivity.py) · [prediction.py](neutralization/prediction.py) | 使用相同的中心点，明确固定量和联动量 |

建议把新工况单独保存为 JSON，保留数据出处与版本。新增组分时同时更新物种表、计量、两次分相和衡算。用 `python -m unittest discover -s tests` 回归，再运行 `python reproduce.py` 对照主例和跨月误差。历史窗口是简化快照，刷新数据时按 data/README.md 重新配对。报告记录本次版本，修改参数后以重算的 JSON、CSV 为准。
