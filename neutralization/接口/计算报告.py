"""把一次模拟渲染为独立的中文 HTML。这里负责选取与排版，不重新计算工艺量。"""

from datetime import datetime
from html import escape
from math import isfinite
from pathlib import Path

from neutralization import __version__
from neutralization.接口.工况读写 import section_of
from neutralization.接口.中文字段 import LABELS, STREAMS, chinese, input_name
from neutralization.公共.参数校验 import ALTERNATIVES

# 表内仅列油相主线。辅料、外排、预留支路和全部组分在物流明细中逐股展开。
OIL_PATH = ("S1", "S5", "S12", "S14", "S19", "S25")
STAGES = ("feed", "acid", "lye", "reaction", "primary", "wash", "drying")
COLUMNS = (("mass_kg_h", ",.3f"), ("temperature_c", ".2f"), ("ffa_pct", ".5f"),
           ("soap_ppm", ".2f"), ("phosphorus_ppm", ".3f"), ("moisture_pct", ".4f"))


def _value(value, fmt=".8g"):
    """功能　格式化并转义单个显示值，数值悬停时展示原始精度。
    输入　value 为数值、文本或空值，fmt 为数字显示格式。
    输出　返回安全的页面片段，未定义值显示为横线。
    """
    if value is None:
        return "—"
    if isinstance(value, (int, float)):
        if not isfinite(value):
            raise ValueError("存在非有限计算值，无法生成报告")
        return '<span title="{}">{}</span>'.format(value, format(value, fmt))
    return escape(str(value))


def _table(headings, rows):
    """功能　生成带表头和横向滚动容器的表格。
    输入　headings 为列标题，rows 为已经处理的各行单元格片段。
    输出　返回完整表格的 HTML 字符串。
    """
    head = "".join("<th>{}</th>".format(escape(name)) for name in headings)
    body = "".join("<tr>" + "".join("<td>{}</td>".format(cell) for cell in row)
                   + "</tr>" for row in rows)
    return ('<div class="scroll"><table><thead><tr>' + head + "</tr></thead><tbody>"
            + body + "</tbody></table></div>")


def _details(title, content):
    """功能　将内容包装为可展开的明细区。
    输入　title 为标题，content 为已渲染页面内容。
    输出　返回带标题的折叠区域 HTML。
    """
    return "<details><summary>{}</summary>{}</details>".format(escape(title), content)


def _metrics(items):
    """功能　把同级指标整理成表格，子字典递归展开。
    输入　items 为使用中文键的指标字典。
    输出　返回表格与嵌套明细的 HTML。
    """
    rows, groups = [], []
    for name, value in items.items():
        if isinstance(value, dict):
            groups.append(_details(name, _metrics(value)))
        else:
            rows.append((escape(name), _value(value)))
    return (_table(("指标", "数值"), rows) if rows else "") + "".join(groups)


def _streams(streams, tags):
    """功能　按给定顺序显示物流量、温度及主要化验指标。
    输入　streams 为原始物流明细，tags 为需要显示的物流编号序列。
    输出　返回带中文物流名的表格 HTML。
    """
    headers = ("物流", "流量 kg/h", "温度 °C", "游离脂肪酸 %", "皂 ppm", "磷 ppm", "水分 %")
    rows = [(STREAMS[tag],) + tuple(_value(streams[tag][key], fmt) for key, fmt in COLUMNS)
            for tag in tags]
    return _table(headers, rows)


def _settings(result):
    """功能　标记用户指定、默认、换算和未采用的工况参数。
    输入　result 为模拟结果，包含输入与来源。
    输出　返回参数名、分组、来源和数值的表格 HTML。
    """
    inputs = result["inputs"]
    unused = {key for actual, controls in ALTERNATIVES if inputs[actual] is not None
              for key in controls}
    if inputs["acid_k"] is not None:
        unused.update(("acid_ref_mmol_kg", "acid_conversion"))
    if result["feed"]["nhp_source"] != "工厂经验式估计":
        unused.add("acid_per_p")
    if inputs["ffa_k_mix_ref_min"] is not None and inputs["ffa_model"] == "cstr":
        unused.add("ffa_conversion")
    rows = []
    for key, value in inputs.items():
        if key in unused:
            source = "未采用"
        elif key in result["specified"]:
            source = "本次填写"
        elif key in result["default_keys"]:
            source = "默认值"
        else:
            source = "换算" if value is not None else "未提供"
        rows.append((input_name(key), section_of(key), source, _value(chinese(value))))
    return _table(("参数名称及单位", "输入分组", "来源", "参数值"), rows)


def render_report(result, measured):
    """功能　汇总一次模拟的全部报告章节并内嵌样式。
    输入　result 为求解结果，measured 为是否启用实测的标记。
    输出　返回独立 HTML 文本，不写入磁盘。
    """
    css = Path(__file__).with_name("report.css").read_text(encoding="utf-8")
    data = {key: chinese(value, key) for key, value in result.items()
            if key not in ("inputs", "default_keys")}
    streams = result["streams"]
    total = result["summary"]
    cards = (("中和油产量", total["product_kg_h"], ",.2f", "kg/h"),
             ("湿基得率", total["yield_pct"], ".4f", "%"),
             ("炼耗", total["loss_pct"], ".4f", "%"),
             ("成品残皂", streams["S25"]["soap_ppm"], ".2f", "ppm"))
    highlights = "".join("<div>{}<strong>{} <small>{}</small></strong></div>".format(
        name, _value(value, fmt), unit) for name, value, fmt, unit in cards)
    alerts = "".join("<aside>{}</aside>".format(escape(text)) for text in data["warnings"])
    mode = "实测工况已启用" if measured else "已忽略实测工况"
    dosing = "实投配碱" if result["inputs"]["lye_stock_kg_h"] is not None else "配方计算碱量"
    side_detail = data["reaction"].pop(LABELS["side_reactions"])
    units = "".join(_details(LABELS[key], _metrics(data[key])) for key in STAGES)
    materials = "".join(_details(name, _metrics(values)) for name, values in data["streams"].items())
    feed, pfr = result["feed"], result["acid"]["pfr"]
    reaction = result["reaction"]
    side = reaction["side_reactions"]
    if reaction["cstr"] is None:
        note = "本次采用旧版时间模型。"
    elif result["inputs"]["ffa_k_mix_ref_min"] is not None:
        note = "已直接指定传质系数，跳过参考转化率反算。"
    else:
        note = "单罐全混模型使用参考转化率反算传质系数，再根据本次供碱和混合条件求解。"
    return f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>中和工段计算报告</title><style>{css}</style></head>
<body><main>
<header><small>脱胶豆油　/　稳态物料衡算　·　版本 {__version__}</small>
<h1>中和工段计算报告</h1>
<div>{datetime.now():%Y-%m-%d %H:%M:%S}　·　{mode}　·　{dosing}　·　进料 {_value(result['inputs']['feed_t_h'], '.3f')} t/h</div>
</header>
<div class="cards">{highlights}</div>
<nav><a href="#oil">主线</a><a href="#units">反应与分离</a><a href="#streams">全部物流</a>
<a href="#audit">衡算</a><a href="#inputs">输入与默认值</a></nav>
{alerts}
<h2 id="oil">01　油品沿程变化</h2>
{_streams(streams, OIL_PATH)}
<p>湿皂脚 {_value(total['foots_kg_h'], ',.2f')} kg/h　·　外排废水 {_value(total['wastewater_kg_h'], ',.2f')} kg/h　·　蒸出水 {_value(total['vapor_kg_h'], ',.2f')} kg/h</p>
{_details("得率、炼耗及每吨进油单耗", _metrics(data["summary"]))}
<h2 id="units">02　反应与分离</h2>
<p>平均磷脂 <b>{_value(feed['pl_equiv_pct'], '.6f')}%</b>（总磷按 26.31 折算）　·　
非水化磷脂磷采用值 <b>{_value(feed['nhp_p_ppm'], '.6f')}</b> mg P/kg（{escape(feed['nhp_source'])}）</p>
<p>等温平推流　{_value(pfr['acid_temp_c'], '.2f')} °C　·　{_value(pfr['acid_time_min'])} min　·　
入口酸与非水化磷脂摩尔比 {_value(pfr['acid_ratio'], '.5f')}</p>
<p>平均磷脂为进料折算当量。物流按代表组分核算，差额见“进料换算”。酸解表观速率常数待标定。</p>
<p>非水化磷脂酸解转化率 <b>{_value(result['acid']['conversion'], '.3%')}</b>　·　
游离脂肪酸中和转化率 <b>{_value(reaction['ffa_conversion'], '.4%')}</b>　·　
一次离心脱皂率 <b>{_value(result['primary']['soap_efficiency'], '.4%')}</b></p>
<p>{note} 展开下方各工序可查看计算细节，分率以 0 到 1 表示。</p>
<h3>副皂化　·　两类酯键共用余碱</h3>
{_table(("反应物", "入口酯键 kmol/h", "断键率", "耗碱 kmol/h", "产皂 kg/h"), [
    ("可及磷脂", _value(side["pl_bonds_kmol_h"]), _value(side["ester_conversion"], ".5%"),
     _value(side["pl_used_kmol_h"]), _value(reaction["soap_sources_kg_h"]["esters"], ".5f")),
    ("中性油", _value(side["oil_bonds_kmol_h"]), _value(side["oil_bond_conversion"], ".6%"),
     _value(side["oil_used_kmol_h"]), _value(reaction["soap_sources_kg_h"]["tag"], ".5f"))])}
<p>副皂化前可用碱 {_value(side["base_in_kmol_h"])} kmol/h　·　出口余碱 {_value(side["base_out_kmol_h"])} kmol/h　·　
出口有效余碱浓度 {_value(side["base_out_kmol_m3"])} kmol/m³</p>
<p>中性油化学损失 <b>{_value(side["tag_loss_kg_h"], ".4f")} kg/h</b>　·　
皂脚夹油 {_value(result["primary"]["oil_kg_h"], ".3f")} kg/h　·　
水洗排油 {_value(total["wash_oil_kg_h"], ".3f")} kg/h</p>
<p>三酯逐步变为二酯、一酯和甘油。二酯与一酯计入中性油，原料中暂按零计。两项速率常数的默认值由旧主例耗碱量反推，待独立标定。</p>
{_details("查看各级反应量与余碱求解明细", _metrics(side_detail))}
{units}
<h2 id="streams">03　物流及组分</h2>
<p>“—”表示未提供或无定义。数值按显示精度舍入，鼠标悬停可查看原值。水洗离心废水计入外排废水，勿重复累加。</p>
{_details("全部物流对照表", _streams(streams, STREAMS))}
{_details("逐股查看流量、化验指标和组分", materials)}
<h2 id="audit">04　全段物料衡算</h2>
{_metrics(data["balance"])}
<p>衡算误差用于检查守恒。预测精度需要用独立化验数据验证。</p>
<h2 id="inputs">05　输入及参数来源</h2>
<p>实投量与配方互斥时，标为“未采用”的配方值仅供参考。实际碱液浓度见“配碱与计量”。</p>
{_details("本次填写的有效参数", _metrics(data["specified"]))}
{_details("完整参数表及所属输入分组", _settings(result))}
<footer>来源　input/输入.ini　 /　 离线模拟结果　 /　 修改输入后重新运行 main.py 并刷新本页</footer>
</main></body></html>
"""
