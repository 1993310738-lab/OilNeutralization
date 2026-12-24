# 脱胶豆油中和工段模型

**改 [输入.ini](input/输入.ini) → 运行 [main.py](main.py) → 打开同目录的 `结果.html`。**

在 PyCharm 中右键 `main.py` 选择“运行”。也可以在项目根目录执行 `python main.py`。日常计算只依赖 Python 3.6 以上版本的标准库，不需要安装项目、Excel 或数据库。

## 换一批油时改哪里

打开 `输入.ini`，用 UTF-8 保存。只改等号右边，单位已经写在左边。初始输入对应 2026 年 5 月 4 日 08:00 的实投主例。

| 手头有什么 | 在输入文件中怎么填 |
|---|---|
| 只有脱胶油进料信息 | 把“使用实测工况”改为“否”，填好 [进料]。将 [配方] 和 [模型参数] 的值留空即可使用默认值。 |
| 进料和现场同期的实投记录 | 选择“是”，更换 [进料] 与 [实测工况]。没有测量的项目清空，避免沿用上批数值。 |
| 想试不同的配碱浓度 | 选择“否”，在 [配方] 填写“配方工作碱液浓度（%）”。若仍需其他现场值，可保留“是”，同时清空实投原碱和配碱水。 |
| 想比较反应时间 | 在 [模型参数] 中填写“碱反应接触时间（min）”。保持其余数据相同，查看报告第 02 节的中和转化率和余碱。 |

- 百分数填 `0.86` 表示 0.86%。分率填 `0.97` 表示 97%。总磷的 mg P/kg 与 ppm 数值相同。
- 进料游离脂肪酸和加酸前酸价选填一项。原碱和配碱水成对填写。留空表示未指定，填 `0` 表示确实为零。
- “否”会忽略整节 [实测工况]，仍会使用手动填写的配方和模型参数。指定实投量后请清空对应的配方项。
- 报告第 05 节列出所有参数的完整中文名、单位、所属分组和来源。需要其他参数时，将完整名称复制到对应分组，追加等号和值。已有的项直接改值。
- “中和算法”可填“单罐全混模型”或“旧版时间模型”。“皂脚含油核算基准”可填“干基含油率”“湿基含油率”或“独立夹带率”。初始口径为干基，换口径需同时填含油或夹带比例。

## 看结果

`结果.html` 可直接用浏览器离线打开。顶部显示中和油产量、湿基得率、炼耗和成品残皂。向下查看主线油品、各步反应与分离、29 股物流及组分、物料衡算、参数来源。点开标题查看明细，鼠标停在数值上查看原值。

每次成功运行都替换同一份报告，已打开的页面需刷新。输入或计算失败时保留上次成功结果，请核对报告时间。质量闭合只检验守恒，现场预测误差需用独立化验数据评估。

## 开发时从哪里读

日常入口只管读写和调度。工艺求解器接受一个字典并返回一个字典，既不访问文件，也不改动传入数据。按下面顺序读代码即可跟踪一股油。

| 代码位置 | 职责 |
|---|---|
| [main.py](main.py) | `run()` 依次读取、求解、生成报告、保存。路径以入口文件所在目录为准。 |
| [case_io.py](input/case_io.py) | `read_case()` 处理中文分组、开关和空值。`save_report()` 在写入成功后替换报告。 |
| [parameters.py](neutralization/parameters.py) | `FIELDS` 统一定义单位、默认值、上下限和参考工况。`resolve()` 检查必填、互斥和适用范围。 |
| [model.py](neutralization/model.py) | `simulate()` 是工艺总流程。调试时在这里打断点，跟踪进料、反应、分离、干燥与衡算。 |
| [chemistry.py](neutralization/chemistry.py) | 组分、摩尔质量、化学计量、流股相加与化验指标换算。 |
| [reaction.py](neutralization/reaction.py) 与 [cstr.py](neutralization/cstr.py) | 依次计算进料、磷酸调理、配碱和碱炼。单罐求解考虑有效供碱、混合强度和接触时间。 |
| [separation.py](neutralization/separation.py) 与 [drying.py](neutralization/drying.py) | 一次离心、柠檬酸水洗、二次离心、真空干燥和热负荷。 |
| [balance.py](neutralization/balance.py) | `audit()` 校验守恒，`summarize()` 汇总得率、炼耗和单耗。 |
| [display.py](neutralization/display.py) 与 [report.py](CSS/report.py) | 参数名、物流名和单位的中文映射，以及报告排版。样式在 `report.css`。改中文输入名时同步更新 `输入.ini`。 |

本次整理保留原有工艺公式及默认值。参考中和转化率用于反算综合传质系数，实际值见报告“碱炼反应”。历史工况的基准参数与本次工况分开维护。

### 接入新的分析程序

下列调用直接在内存中获得完整数值，不写第二份报告。

```python
from pathlib import Path
from neutralization import simulate
from input.case_io import read_case

case, _ = read_case(Path("input/输入.ini"))
result = simulate(case)
print(result["summary"]["yield_pct"])
print(result["reaction"]["ffa_conversion"])
```

- [sensitivity.py](neutralization/sensitivity.py) 的 `sensitivity(case)` 做单因素扫描。[prediction.py](neutralization/prediction.py) 的 `evaluate_plan()` 逐点评估候选方案。
- [calibration.py](neutralization/calibration.py) 的 `calibrate(rows)` 和 `compare_ffa(rows)` 执行历史验证。唯一保留的 JSON 是 [validation/windows.json](validation/windows.json)，存放 93 个历史窗口。来源、筛选口径和电流核对工具见 [验证说明](validation/README.md)。日常计算不读取这个文件。
- `docs/` 保存此前汇报和推导资料，其中的旧版运行命令仅作历史记录。当前项目使用本页的入口，旧的多份 JSON、CSV 批量导出已移除。
- `tests/` 使用独立回归样本。改动后在项目根目录运行 `python -B -m unittest discover -s tests`。日常更换输入不会改变测试基准。
