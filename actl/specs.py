"""阶跃响应性能指标提取。

按教材（胡寿松《自动控制原理》第三章）的定义计算：

=================  ==========================================================
指标               定义
=================  ==========================================================
超调量 :math:`\\sigma\\%`  峰值相对稳态值的百分比
峰值时间 :math:`t_p`     首次到达峰值的时刻
上升时间 :math:`t_r`     首次从 10% 升到 90% 稳态值的时刻
调节时间 :math:`t_s`     最后一次离开 ±Δ 误差带的时刻
稳态误差              单位阶跃输入下 1 - y(∞)
=================  ==========================================================
"""

from __future__ import annotations

import math

__all__ = ["step_specs", "format_specs"]


def _cross_time(t, y, level):
    """线性插值求曲线首次穿越 ``level`` 的时刻，穿越不到则返回 None。"""
    for i in range(1, len(y)):
        a, b = y[i - 1], y[i]
        if (a - level) * (b - level) <= 0 and b != a:
            return t[i - 1] + (level - a) * (t[i] - t[i - 1]) / (b - a)
    return None


def step_specs(t, y, tolerance=0.02):
    """从响应曲线提取性能指标。

    Parameters
    ----------
    t, y : sequence
        等间隔时间点与输出值。
    tolerance : float
        调节时间的误差带宽度，默认 0.02（即 ±2%）。

    Returns
    -------
    dict
        各指标值。不适用时对应字段为 ``None``。
    """
    if len(t) < 2:
        raise ValueError("响应数据过短")

    yss = y[-1]
    ref = abs(yss) if abs(yss) > 1e-12 else 1.0

    peak_val = max(y)
    peak_idx = y.index(peak_val)
    overshoot = (peak_val - yss) / ref * 100.0
    if overshoot < 0:
        overshoot = 0.0
    peak_time = None
    if overshoot > 1e-9:
        peak_time = t[peak_idx]
        # 采样点只是逼近极值，用相邻三点拟合抛物线求顶点，把时间精度从
        # O(dt) 提到 O(dt^2)，避免 t_p 被步长卡死在采样格点上
        if 0 < peak_idx < len(y) - 1:
            y0, y1, y2 = y[peak_idx - 1], y[peak_idx], y[peak_idx + 1]
            denom = y0 - 2.0 * y1 + y2
            if abs(denom) > 1e-15:
                delta = 0.5 * (y0 - y2) / denom
                if abs(delta) <= 1.0:
                    peak_time = t[peak_idx] + delta * (t[peak_idx + 1] - t[peak_idx])

    t10 = _cross_time(t, y, 0.1 * yss)
    t90 = _cross_time(t, y, 0.9 * yss)
    rise_time = None
    if t10 is not None and t90 is not None and t90 >= t10:
        rise_time = t90 - t10

    # 从尾部向前找最后一次越出误差带的位置
    band = tolerance * ref
    settle_idx = 0
    for i in range(len(y) - 1, -1, -1):
        if abs(y[i] - yss) > band:
            settle_idx = i
            break
    settling_time = t[settle_idx] if settle_idx < len(y) - 1 else 0.0

    damping = None
    if overshoot > 1e-9:
        # 由二阶系统关系 sigma% = exp(-pi*zeta/sqrt(1-zeta^2)) 反解等效阻尼比
        ratio = overshoot / 100.0
        ln_r = math.log(ratio)
        damping = -ln_r / math.sqrt(math.pi ** 2 + ln_r ** 2)

    return {
        "steady_state": yss,
        "peak_value": peak_val,
        "overshoot_pct": overshoot,
        "peak_time": peak_time,
        "rise_time": rise_time,
        "settling_time": settling_time,
        "steady_error": 1.0 - yss,
        "equivalent_damping": damping,
        "tolerance": tolerance,
    }


def _num(v, digits=4, suffix=""):
    if v is None:
        return "—"
    return f"{v:.{digits}g}{suffix}"


def format_specs(specs):
    """把指标字典渲染成对齐文本。"""
    rows = [
        ("稳态值 y(∞)", _num(specs["steady_state"])),
        ("峰值 y_max", _num(specs["peak_value"])),
        ("超调量 σ%", _num(specs["overshoot_pct"], suffix=" %")),
        ("峰值时间 t_p", _num(specs["peak_time"], suffix=" s")),
        ("上升时间 t_r", _num(specs["rise_time"], suffix=" s")),
        (f"调节时间 t_s (±{specs['tolerance'] * 100:g}%)", _num(specs["settling_time"], suffix=" s")),
        ("稳态误差 e_ss", _num(specs["steady_error"])),
        ("等效阻尼比 ζ", _num(specs["equivalent_damping"])),
    ]
    width = max(len(k) for k, _ in rows)
    return "\n".join(f"{k:<{width}} : {v}" for k, v in rows)
