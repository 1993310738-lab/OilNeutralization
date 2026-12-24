"""阶段 5.7 的现场数据反演和按月验证。只在 5–7 月实投窗口估计两个参数。"""

from datetime import datetime
from math import fsum, isfinite, sqrt
from statistics import median

from ..工艺流程 import simulate


# 入口、操作和出口分开列举，确保任何实测出口都不能进入前向计算。
FEED = ("feed_t_h", "ffa_pct", "phosphorus_ppm", "moisture_pct",
        "impurities_pct", "feed_temp_c")
DOSING = (("FT2523", "acid_solution_kg_h"), ("FT2520", "lye_stock_kg_h"),
          ("FT2522", "dilution_water_kg_h"), ("FT2513", "wash_water_kg_h"))
OPERATION = tuple(key for _, key in DOSING) + (
    "acid_temp_c", "separator_temp_c", "wash_temp_c", "preheat_temp_c")
METRICS = ("s14_ffa_pct", "s14_soap_ppm", "s25_ffa_pct", "s25_soap_ppm",
           "s25_phosphorus_ppm", "s25_moisture_pct", "s25_impurities_pct",
           "s15_moisture_pct")
ROUTES = ("original", "calibrated", "feed_only_original", "feed_only_calibrated")
PRODUCT_SOAP = "s25_soap_ppm"


def _reason(row):
    """功能　检查历史窗口的采样完整性、运行稳定性与负荷范围。
    输入　row 为单个时段的历史记录。
    输出　返回首个排除原因代码，通过时返回 None。

    式 5-47。返回首个不满足的运行条件，任何出口化验都不参与筛选。
    """
    q = row["quality"]
    if q["min_valid_points"] != 60:
        return "incomplete"
    minimum, std = q["minimum"], q["std"]
    feed = row["feed"]["feed_t_h"]
    if not (25 <= minimum["FT2500"] <= feed <= q["feed_max_t_h"] <= 40
            and 0 <= std["FT2500"] / feed <= 0.02):
        return "FT2500"
    op = row["operation"]
    for tag, key in DOSING:
        if not (0 < minimum[tag] <= op[key] and 0 <= std[tag] / op[key] <= 0.10):
            return tag
    if not 80 <= op["separator_temp_c"] <= 92:
        return "TT2512"
    return None


def _screen(rows):
    """功能　按运行条件筛选窗口并隔离训练与留出月份。
    输入　rows 为历史记录序列。
    输出　返回入选组、排除记录及额外的完整留出窗口。
    """
    selected = {"training": [], "holdout": []}
    excluded = {"training": [], "holdout": []}
    complete_holdout = []
    seen = set()
    for row in rows:
        stamp = datetime.strptime(row["date"], "%Y-%m-%d %H:%M")
        if stamp in seen:
            raise ValueError("重复化验时标 " + row["date"])
        seen.add(stamp)
        if not 5 <= stamp.month <= 8:
            raise ValueError("仅支持同一年 5–8 月的窗口")
        group = "holdout" if stamp.month == 8 else "training"
        reason = _reason(row)
        if group == "holdout" and reason and reason != "incomplete":
            complete_holdout.append(row)
        if reason:
            excluded[group].append(dict(date=row["date"], lab_row=row["lab_row"],
                                        reason=reason))
        else:
            selected[group].append(row)
    if len({stamp.year for stamp in seen}) > 1:
        raise ValueError("训练和留出窗口应来自同一年")
    if not selected["training"]:
        raise ValueError("5–7 月无满足条件的训练窗口")
    return selected, excluded, complete_holdout


def _case(row, feed_only=False, ffa_model="cstr"):
    """功能　把现场记录转换成求解器工况，不传入出口化验。
    输入　row 为窗口记录，feed_only 控制是否只用进料，ffa_model 选择中和模型。
    输出　返回可直接传给 simulate 的字典。
    """
    case = {key: row["feed"][key] for key in FEED}
    case["ffa_model"] = ffa_model
    if not feed_only:
        case.update({key: row["operation"][key] for key in OPERATION})
        # 纳米中和设备稳态电流，A，缺测时使用参考混合倍率
        current = row["operation"].get("nano_current_a")
        if current is not None and ffa_model == "cstr":
            case["nano_current_a"] = current
    return case


def _efficiency(result, measured_ppm):
    """功能　由脱皂油实测残皂反推参考重相分率，考虑夹油随干物质变化。
    输入　result 为模拟结果，measured_ppm 为 S14 实测残皂 ppm。
    输出　返回参考一次离心脱皂分率，无可行解时报错。

    式 5-48、5-49。S14 质量随皂脚带走的干物质和油量共同变化。
    """
    primary = result["primary"]
    feed = result["streams"]["S13"]
    soap = feed["components_kg_h"]["NaA"]               # S，kg/h
    load = primary["load_factor"]                         # Λ，无量纲
    c = 1 / (1 - result["inputs"]["foots_oil_pct"] / 100)  # 按干基含油率估算的干物质放大倍数
    h = measured_ppm * 1e-6  # 实测脱皂油残皂质量分数
    if not (soap > 0 and load > 0 and 0 <= h < 1 and abs(1 - h * c) > 1e-12):
        raise ValueError("脱皂反演缺少正皂量、正负荷或有效的 S14 浓度")
    # 扣除皂后的非油干物质量，kg/h
    dry = primary["dry_non_oil_kg_h"] - soap * primary["soap_efficiency"]
    base = feed["mass_kg_h"] - primary["moisture_kg_h"] - c * dry
    actual = (soap - h * base) / (soap * (1 - h * c))  # 反演出的实际皂重相分率
    if not 0 <= actual <= 1:
        raise ValueError("S14 化验对应的实际皂重相分率超出 0–1")
    return 1 - (1 - actual) ** (1 / load)


def _partition(result, measured_ppm):
    """功能　用重算后的水洗进料和成品残皂反求有效分配系数。
    输入　result 为更新一次离心后的模拟结果，measured_ppm 为 S25 残皂 ppm。
    输出　返回水洗皂分配系数，无可行解时报错。

    式 5-50、5-51。以重新计算的 S18 皂量和 S25 无皂质量反求有效 K。
    """
    streams = result["streams"]
    soap = streams["S18"]["components_kg_h"]["NaA"]         # H，kg/h
    product = streams["S25"]
    nonsoap = product["mass_kg_h"] - product["components_kg_h"]["NaA"]  # J
    wash = result["wash"]
    oil, water = wash["oil_carrier_kg_h"], wash["water_carrier_kg_h"]
    retain = 1 - result["inputs"]["wash_oil_loss"]
    delta = retain - wash["water_carry"]
    h = measured_ppm * 1e-6  # 实测中和油残皂质量分数
    if not (min(soap, nonsoap, oil, water) > 0 and 0 <= h < 1 and abs(delta) > 1e-12):
        raise ValueError("水洗反演缺少正载体、正皂量、有效的分流差或 S25 浓度")
    ratio = h * nonsoap / ((1 - h) * soap)
    fraction = (retain - ratio) / delta  # 夹带前的皂水相分率
    if not (0 <= ratio <= 1 and 0 <= fraction < 1):
        raise ValueError("S25 化验对应的水相分率不可用于有限非负 K 的反演")
    return oil * fraction / (water * (1 - fraction))


def _invert(row, ffa_model):
    """功能　先反演一次离心脱皂率，再重算并反演水洗分配系数。
    输入　row 为训练窗口，ffa_model 为中和模型。
    输出　返回含时标、化验行号和两个候选参数的记录。
    """
    case = _case(row, ffa_model=ffa_model)
    observed = row["observed"]
    try:
        efficiency = _efficiency(simulate(case), observed["s14_soap_ppm"])
        case["soap_efficiency"] = efficiency
        partition = _partition(simulate(case), observed[PRODUCT_SOAP])
    except (ValueError, TypeError, KeyError) as err:
        raise ValueError("{} 反演失败，{}".format(row["date"], err)) from err
    return dict(date=row["date"], lab_row=row["lab_row"],
                soap_efficiency=efficiency, soap_partition=partition)


def _project(result):
    """功能　提取与化验项目同口径的预测值。
    输入　result 为完整模拟结果。
    输出　返回按物流号和化验项索引的指标字典。
    """
    values = {}
    for key in METRICS:
        stream, field = key.split("_", 1)
        values[key] = result["streams"][stream.upper()][field]
    return values


def _predict(row, parameters, ffa_model):
    """功能　按实投与配方两种路径分别复算原参数及候选参数。
    输入　row 为历史窗口，parameters 为候选参数，ffa_model 为中和模型。
    输出　返回化验对照、四组预测及反应诊断。
    """
    case = _case(row, ffa_model=ffa_model)
    corrected = simulate(dict(case, **parameters))
    feed = _case(row, feed_only=True, ffa_model=ffa_model)
    cstr = corrected["reaction"]["cstr"] or {}
    return dict(
        date=row["date"], lab_row=row["lab_row"], feed_ffa_pct=feed["ffa_pct"],
        observed={key: row["observed"][key] for key in METRICS},
        original=_project(simulate(case)), calibrated=_project(corrected),
        feed_only_original=_project(simulate(feed)),
        feed_only_calibrated=_project(simulate(dict(feed, **parameters))),
        actual_excess_pct=corrected["lye"]["actual_excess_pct"],
        nano_current_a=case.get("nano_current_a"),
        mixing_source=cstr.get("mixing_source"), mixing_factor=cstr.get("mixing_factor"),
        ffa_conversion=corrected["reaction"]["ffa_conversion"],
        ffa_limited=corrected["reaction"]["ffa_limited"],
    )


def _score(predictions, route, metric):
    """功能　只对有化验值的样本计算预测误差。
    输入　predictions 为逐窗结果，route 为预测路径，metric 为指标名。
    输出　返回样本数、单位、平均绝对误差、偏差和均方根误差。

    误差按预测减实测计算，缺测不补零。
    """
    differences = [r[route][metric] - r["observed"][metric] for r in predictions
                   if r["observed"][metric] is not None]
    n = len(differences)
    unit = "ppm" if metric.endswith("_ppm") else "pp"
    if not all(isfinite(x) for x in differences):
        raise ValueError(metric + " 出现非有限误差")
    return dict(n=n, unit=unit, mae=fsum(map(abs, differences)) / n if n else None,
                bias=fsum(differences) / n if n else None,
                rmse=sqrt(fsum(x * x for x in differences) / n) if n else None)


def _evaluate(rows, excluded, parameters, ffa_model):
    """功能　汇总一个月份组的模拟及各路径误差。
    输入　rows 和 excluded 为入选与排除窗口，parameters 为候选参数，ffa_model 为中和模型。
    输出　返回窗口数、逐窗预测、排除原因与误差统计。
    """
    predictions = [_predict(row, parameters, ffa_model) for row in rows]
    report = {route: {key: _score(predictions, route, key) for key in METRICS}
              for route in ROUTES}
    initial = len(rows) + len(excluded)
    ffa = [row["feed"]["ffa_pct"] for row in rows]
    report.update(
        initial=initial, selected=len(rows), excluded=excluded,
        complete=initial - sum(r["reason"] == "incomplete" for r in excluded),
        feed_ffa_range_pct=[min(ffa), max(ffa)] if ffa else None,
        above_90_c=sum(r["operation"]["separator_temp_c"] > 90 for r in rows),
        predictions=predictions,
    )
    return report


def _diagnostics(training, holdout, extra, parameters, ffa_model):
    """功能　按训练组最高酸度划分留出窗口并核查残皂偏差。
    输入　training、holdout 为两组评估，extra 为额外完整窗口，parameters 为候选参数，ffa_model 为中和模型。
    输出　返回分组误差、超阈值次数、负超量与受限次数。
    """
    cutoff = training["feed_ffa_range_pct"][1]
    rows = holdout["predictions"]
    comparable = [r for r in rows if r["observed"][PRODUCT_SOAP] is not None]
    high = [r for r in rows if r["feed_ffa_pct"] > cutoff]
    other = [r for r in rows if r["feed_ffa_pct"] <= cutoff]
    # 另对 8 月有齐全 PV、但未通过运行筛选的窗口做实投回放，训练组不扩充。
    complete = list(rows)
    for row in extra:
        case = _case(row, ffa_model=ffa_model)
        complete.append(dict(observed=row["observed"], original=_project(simulate(case)),
                             calibrated=_project(simulate(dict(case, **parameters)))))
    return dict(
        all_complete={route: _score(complete, route, PRODUCT_SOAP)
                      for route in ("original", "calibrated")},
        training_ffa_max_pct=cutoff,
        above_training_ffa=_score(high, "calibrated", PRODUCT_SOAP),
        at_or_below_training_ffa=_score(other, "calibrated", PRODUCT_SOAP),
        soap_comparison_n=len(comparable),
        above_80_ppm={route: sum(r[route][PRODUCT_SOAP] > 80 for r in comparable)
                      for route in ("observed", "original", "calibrated")},
        overestimated={route: sum(r[route][PRODUCT_SOAP] > r["observed"][PRODUCT_SOAP]
                                  for r in comparable) for route in ("original", "calibrated")},
        negative_excess=sum(r["actual_excess_pct"] < 0 for r in rows),
        ffa_limited=sum(r["ffa_limited"] for r in rows),
    )


def calibrate(rows, ffa_model="cstr"):
    """功能　只用训练月份估计两个分离参数，并用独立月份验证。
    输入　rows 为历史记录，ffa_model 选择中和模型。
    输出　返回候选参数、逐窗反演、训练与留出统计和诊断。

    遇到物理不可行的反演时报出时刻，不按化验误差删除训练行。
    训练与留出集的前向计算仅使用训练集两项中位数或模型原值。
    """
    selected, excluded, extra = _screen(rows)
    inversions = [_invert(row, ffa_model) for row in selected["training"]]
    parameters = {key: median(r[key] for r in inversions)
                  for key in ("soap_efficiency", "soap_partition")}
    training = _evaluate(selected["training"], excluded["training"], parameters, ffa_model)
    holdout = _evaluate(selected["holdout"], excluded["holdout"], parameters, ffa_model)
    return dict(ffa_model=ffa_model, parameters=parameters, training=training, holdout=holdout,
                inversions=inversions,
                diagnostics=_diagnostics(training, holdout, extra, parameters, ffa_model))


def compare_ffa(rows):
    """功能　用相同的有电流窗口比较旧模型、固定混合与电流修正模型。
    输入　rows 为历史窗口序列。
    输出　返回逐窗明细和按时段汇总的误差统计。

    出口化验只在预测完成后参与误差统计，不反演反应或分离参数。
    """
    selected, _, _ = _screen(rows)
    samples = []
    metrics = ("s14_ffa_pct", "s14_soap_ppm", "s25_soap_ppm")
    for group, items in selected.items():
        for row in items:
            case = _case(row)
            if "nano_current_a" not in case:
                continue
            r = simulate(case)
            c = r["reaction"]["cstr"]
            fixed = dict(case)
            del fixed["nano_current_a"]
            previous = simulate(dict(fixed, ffa_model="legacy"))
            # 同一剂量与顺序下，移除动力学限制。只用作化学计量对照。
            upper = simulate(dict(fixed, ffa_model="legacy", ffa_conversion=1.0))
            samples.append(dict(
                date=row["date"], group=group, nano_current_a=case["nano_current_a"],
                mixing_factor=c["mixing_factor"], working_pct=r["lye"]["working_pct"],
                ffa_conversion=r["reaction"]["ffa_conversion"],
                stoich_ceiling=c["stoich_ceiling"],
                stoich_s14_ffa_pct=upper["streams"]["S14"]["ffa_pct"],
                cstr_residual=c["residual"],
                legacy_conversion=previous["reaction"]["ffa_conversion"],
                mass_error_pct=r["balance"]["relative_error_pct"],
                observed={key: row["observed"][key] for key in metrics},
                legacy=_project(previous), fixed_mixing=_project(simulate(fixed)), cstr=_project(r)))
    summary = {}
    for group in ("training", "holdout", "all"):
        subset = [s for s in samples if group == "all" or s["group"] == group]
        summary[group] = {
            route: {metric: _score(subset, route, metric) for metric in metrics}
            for route in ("legacy", "fixed_mixing", "cstr")}
    return dict(summary=summary, samples=samples)
