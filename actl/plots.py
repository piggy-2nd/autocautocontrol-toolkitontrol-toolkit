"""把分析结果绘制成 SVG 图形。

四种图对应经典控制的核心分析手段：

* :func:`bode_plot` —— 开环 Bode 图，标注剪切频率与相位穿越频率；
* :func:`root_locus_plot` —— 根轨迹，标注开环零极点与分离点；
* :func:`nyquist_plot` —— Nyquist 轨迹，标注临界点 :math:`(-1, j0)`；
* :func:`step_plot` —— 单位阶跃响应，标注误差带与调节时间。
"""

from __future__ import annotations

import cmath
import math

from . import svg
from .freq import auto_freq_range, freq_response, stability_margins
from .locus import breakaway_points, root_locus
from .response import step_response
from .specs import step_specs

__all__ = ["bode_plot", "root_locus_plot", "nyquist_plot", "step_plot"]

_COLORS = ["#0969da", "#d1242f", "#1a7f37", "#8250df", "#bc4c00", "#0a7ea4"]


def _equal_axes(ax, xs, ys, box_w, box_h, pad=0.12):
    """把坐标范围调整成 1:1 的像素比例，避免圆被画成椭圆。"""
    x_min, x_max = min(xs), max(xs)
    y_min, y_max = min(ys), max(ys)
    cx = (x_min + x_max) / 2.0
    cy = (y_min + y_max) / 2.0
    span_x = max(x_max - x_min, 1e-6)
    span_y = max(y_max - y_min, 1e-6)
    span = max(span_x, span_y) * (1 + pad * 2)
    # 按画框宽高比扩展，保证 x、y 单位长度对应相同像素数
    ratio = box_w / box_h
    if span_x / span_y > ratio:
        half_x = span / 2
        half_y = half_x / ratio
    else:
        half_y = span / 2
        half_x = half_y * ratio
    ax.set_xlim(cx - half_x, cx + half_x)
    ax.set_ylim(cy - half_y, cy + half_y)


def bode_plot(sys, w_min=None, w_max=None, n=900):
    """开环 Bode 图，返回 SVG 字符串。"""
    ws, mag_db, phase = freq_response(sys, w_min, w_max, n)
    margins = stability_margins(sys, w_min, w_max, n=max(2000, n))

    fig = svg.Figure(800, 600)
    ax1 = fig.add_axes((86, 50, 670, 205), xscale="log")
    ax2 = fig.add_axes((86, 320, 670, 205), xscale="log")

    ax1.plot(ws, mag_db, color=_COLORS[0], label="幅值 L(ω)  [dB]")
    ax2.plot(ws, phase, color=_COLORS[1], label="相位 φ(ω)  [deg]")

    lo = min(min(mag_db), -20.0)
    hi = max(max(mag_db), 20.0)
    ax1.set_xlim(ws[0], ws[-1])
    ax1.set_ylim(lo - 6, hi + 6)
    ax1.axhline(0.0, color="#1a7f37", dash="6 4", width=1.2)
    ax1.set_title(f"Bode 图 — 开环 {sys.name}(s) 幅频 / 相频特性")
    ax1.set_ylabel("幅值 L(ω) / dB")

    p_lo = min(min(phase), -180.0)
    p_hi = max(max(phase), 0.0)
    ax2.set_xlim(ws[0], ws[-1])
    ax2.set_ylim(p_lo - 12, p_hi + 12)
    ax2.axhline(-180.0, color="#1a7f37", dash="6 4", width=1.2)
    ax2.set_ylabel("相位 φ(ω) / (°)")
    ax2.set_xlabel("角频率 ω / (rad/s)，对数刻度")

    wc = margins["crossover_freq"]
    if wc:
        g = sys.freqresp(wc)
        ph_at = math.degrees(cmath.phase(g))
        ax1.mark_point(wc, 0.0, color=_COLORS[3], label=f"ωc={wc:.3g}")
        ax2.mark_point(wc, ph_at, color=_COLORS[3], label=f"φ={ph_at:.1f}°")

    wg = margins["phase_crossover_freq"]
    if wg:
        g2 = sys.freqresp(wg)
        m_db = 20 * math.log10(abs(g2)) if abs(g2) > 1e-30 else -400
        ax2.mark_point(wg, -180.0, color=_COLORS[4], label=f"ωg={wg:.3g}")
        ax1.mark_point(wg, m_db, color=_COLORS[4], label=f"{m_db:.1f}dB")

    pm = margins["phase_margin_deg"]
    gm = margins["gain_margin_db"]
    summary = []
    summary.append(f"相位裕度 γ = {pm:.2f}°" if pm is not None else "相位裕度 γ = —（无穿越）")
    summary.append(f"幅值裕度 Kg = {gm:.2f} dB" if gm is not None else "幅值裕度 Kg = ∞")
    top = p_hi + 12
    # 贴近相位图顶部放置，避开底部 -180° 虚线与曲线
    y_text = top - (top - (p_lo - 12)) * 0.15
    ax2.text(ws[0] * 1.15, y_text, "      ".join(summary), color="#57606a", size=11)
    return fig.render()


def root_locus_plot(sys, n_points=500, k_max=None):
    """根轨迹图，返回 SVG 字符串。"""
    results = root_locus(sys, k_max=k_max, n_points=n_points)
    order = sys.order

    box_w, box_h = 520, 430
    fig = svg.Figure(660, 540)
    ax = fig.add_axes((74, 46, box_w, box_h))

    xs_all, ys_all = [], []
    for branch in range(order):
        xs, ys = [], []
        for _, roots in results:
            if branch < len(roots):
                xs.append(roots[branch].real)
                ys.append(roots[branch].imag)
        ax.plot(xs, ys, color=_COLORS[branch % len(_COLORS)], width=1.7)
        xs_all.extend(xs)
        ys_all.extend(ys)

    poles = sys.poles
    zeros = sys.zeros
    for p in poles:
        ax.symbol(p.real, p.imag, "x", color="#d1242f", size=5.5)
        xs_all.append(p.real)
        ys_all.append(p.imag)
    for z in zeros:
        ax.symbol(z.real, z.imag, "o", color="#0969da", size=5.0)
        xs_all.append(z.real)
        ys_all.append(z.imag)

    breakaways = breakaway_points(sys)
    for point, _K in breakaways:
        # 只画标记点，坐标信息统一放进标题，避免与分支曲线、极点符号叠字
        ax.mark_point(point.real, point.imag, color="#8250df", r=3.6)
        xs_all.append(point.real)
        ys_all.append(point.imag)

    if not xs_all:
        xs_all, ys_all = [-1, 1], [-1, 1]

    # 复平面上下对称，纵轴以 0 为中心
    y_abs = max(abs(min(ys_all)), abs(max(ys_all)), 1e-3)
    ys_all = [-y_abs, y_abs]
    _equal_axes(ax, xs_all, ys_all, box_w, box_h)

    ax.axhline(0.0, color="#8b949e", dash="4 4", width=1.0)
    ax.axvline(0.0, color="#8b949e", dash="4 4", width=1.0)
    title = f"根轨迹 — {sys.name}(s) 开环，K: 0 → {results[-1][0]:.3g}"
    if breakaways:
        marks = "，".join(f"s={p.real:.3g} (K={K:.3g})" for p, K in breakaways)
        title += f"   分离点 {marks}"
    ax.set_title(title)
    ax.set_xlabel("实轴 σ")
    ax.set_ylabel("虚轴 jω")
    return fig.render()


def nyquist_plot(sys, w_min=None, w_max=None, n=1600, mag_limit=20.0):
    """Nyquist 图，返回 SVG 字符串。

    I 型及以上系统在 :math:`\\omega\\to 0^+` 时幅值发散，直接画会把画面撑到
    无穷远。这里只保留 :math:`|G(j\\omega)|\\le` ``mag_limit`` 的频段，
    与教材中"只画有限部分 + 说明趋于无穷"的画法一致。
    """
    lo, hi = auto_freq_range(sys)
    w_min = w_min or lo
    w_max = w_max or hi

    a, b = math.log10(w_min), math.log10(w_max)
    xs, ys = [], []
    for i in range(n):
        w = 10 ** (a + (b - a) * i / max(1, n - 1))
        g = sys.freqresp(w)
        if abs(g) > mag_limit:
            continue
        xs.append(g.real)
        ys.append(g.imag)
    if not xs:
        xs, ys = [0.0], [0.0]

    box_w, box_h = 520, 430
    fig = svg.Figure(660, 540)
    ax = fig.add_axes((74, 46, box_w, box_h))

    ax.plot(xs, ys, color=_COLORS[0], label="ω: 0⁺ → ∞")
    ax.plot(xs, [-v for v in ys], color=_COLORS[0], width=1.2, dash="4 3", label="负频率镜像")

    all_x = xs + [-1.0, 0.0]
    all_y = ys + [-v for v in ys] + [0.0]
    _equal_axes(ax, all_x, all_y, box_w, box_h)

    ax.axhline(0.0, color="#8b949e", dash="4 4", width=1.0)
    ax.axvline(0.0, color="#8b949e", dash="4 4", width=1.0)
    ax.mark_point(-1.0, 0.0, color="#d1242f", r=4.2, label="(-1, j0)", dx=-46, dy=-12)

    ax.set_title(f"Nyquist 图 — 开环 {sys.name}(s)")
    ax.set_xlabel("实部 Re")
    ax.set_ylabel("虚部 Im")
    return fig.render()


def step_plot(sys, t_end=None, n_points=1200):
    """单位阶跃响应图，返回 SVG 字符串。"""
    t, y = step_response(sys, t_end=t_end, n_points=n_points)
    specs = step_specs(t, y)
    yss = specs["steady_state"]

    fig = svg.Figure(760, 460)
    ax = fig.add_axes((78, 48, 640, 330))

    ax.plot(t, y, color=_COLORS[0], label="阶跃响应 y(t)")
    ax.axhline(yss, color="#1a7f37", dash="6 4", width=1.2)
    band = specs["tolerance"] * abs(yss) if abs(yss) > 1e-12 else specs["tolerance"]
    ax.axhline(yss + band, color="#8b949e", dash="3 4", width=0.9)
    ax.axhline(yss - band, color="#8b949e", dash="3 4", width=0.9)

    y_top = max(max(y), yss + band) * 1.08
    y_bot = min(min(y), 0.0) - abs(y_top) * 0.05
    ax.set_xlim(0.0, t[-1])
    ax.set_ylim(y_bot, y_top)

    if specs["settling_time"]:
        ax.axvline(specs["settling_time"], color="#8250df", dash="5 4", width=1.1)
        ax.text(
            specs["settling_time"],
            y_top * 0.92,
            f" ts={specs['settling_time']:.3g}s",
            color="#8250df",
            size=11,
        )
    if specs["peak_time"]:
        ax.mark_point(specs["peak_time"], specs["peak_value"], color="#d1242f", r=3.4,
                      label=f"σ%={specs['overshoot_pct']:.2f}%")

    ax.set_title(f"单位阶跃响应 — {sys.name}(s)")
    ax.set_xlabel("时间 t / s")
    ax.set_ylabel("输出 y(t)")
    return fig.render()
