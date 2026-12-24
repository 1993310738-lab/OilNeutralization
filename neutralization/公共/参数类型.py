"""创建参数定义。上下限仅用于输入检查。"""

from collections import namedtuple

Field = namedtuple("Field", "default unit label low high")


def field(value, unit, label, low=0, high=None):
    """功能　创建一个供校验和显示共用的参数定义。
    输入　value 为默认值，unit 和 label 为单位及中文含义，low 和 high 为可选边界。
    输出　返回包含这五项信息的 Field 记录。
    """
    return Field(value, unit, label, low, high)


def fraction(value, label):
    """功能　定义取值为 0 至 1 的无量纲分率。
    输入　value 为默认分率，label 为中文含义。
    输出　返回带分率单位和上下限的 Field。
    """
    return field(value, "0–1", label, high=1)


def percent(value, label):
    """功能　定义按百分数输入的参数。
    输入　value 为百分数默认值，label 为中文含义。
    输出　返回单位为 %、范围为 0 至 100 的 Field。
    """
    return field(value, "%", label, high=100)


def temp(value, label):
    """功能　定义摄氏温度参数。
    输入　value 为默认温度，label 为中文含义。
    输出　返回含绝对零度下限的 Field。
    """
    return field(value, "°C", label, low=-273.15)
