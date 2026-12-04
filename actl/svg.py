"""极简 SVG 绘图后端。

不依赖 matplotlib，直接生成矢量图形，好处有三：

1. 任何人 ``git clone`` 后无需安装绘图库即可重新生成全部图形；
2. SVG 是矢量图，放大不失真，且能被 GitHub README 直接内联渲染；
3. 文件内嵌 ``prefers-color-scheme`` 媒体查询，在深色模式下自动换配色。

坐标系支持线性与对数两种刻度，后者用于 Bode 图。
"""

from __future__ import annotations

import math
from html import escape

__all__ = ["Figure", "Axes"]

_FONT = "'Segoe UI', -apple-system, 'Helvetica Neue', Arial, sans-serif"

# 曲线调色板，深浅两种模式下都保持足够对比度
_PALETTE = ["#0969da", "#d1242f", "#1a7f37", "#8250df", "#bc4c00", "#0a7ea4"]

_STYLE = """
.bg{fill:#ffffff}
.grid{stroke:#d8dee4;stroke-width:1}
.axis{stroke:#57606a;stroke-width:1.2}
.tick{stroke:#57606a;stroke-width:1}
.tlabel{fill:#57606a;font-size:11px}
.title{fill:#1f2328;font-size:14px;font-weight:600}
.alabel{fill:#1f2328;font-size:12px}
.legend{fill:#1f2328;font-size:11px}
.curve{fill:none;stroke-width:1.8;stroke-linejoin:round;stroke-linecap:round}
.marker{stroke-width:0}
@media (prefers-color-scheme: dark){
.bg{fill:#0d1117}
.grid{stroke:#30363d}
.axis{stroke:#8b949e}
.tick{stroke:#8b949e}
.tlabel{fill:#8b949e}
.title{fill:#e6edf3}
.alabel{fill:#e6edf3}
.legend{fill:#e6edf3}
}
"""


def _fmt_tick(v):
    """刻度标签的紧凑格式。"""
    if v == 0:
        return "0"
    av = abs(v)
    if 1e-4 <= av < 1e5:
        s = f"{v:.10g}"
        return s
    return f"{v:.1e}".replace("e-0", "e-").replace("e+0", "e")


def _nice_ticks(lo, hi, target=5):
    """线性轴的整刻度：步长取 1/2/2.5/5 x 10^k。"""
    if hi <= lo:
        return [lo]
    span = hi - lo
    raw = span / max(1, target)
    mag = 10 ** math.floor(math.log10(raw))
    step = mag
    for m in (1, 2, 2.5, 5, 10):
        step = m * mag
        if span / step <= target * 1.4:
            break
    start = math.ceil(lo / step) * step
    ticks = []
    v = start
    while v <= hi + 1e-9 * max(1, abs(hi)):
        ticks.append(round(v, 12))
        v += step
    return ticks


def _log_ticks(lo, hi):
    """对数轴刻度：每个数量级内的 1..9 与整十进位。"""
    if lo <= 0 or hi <= 0:
        return []
    ticks = []
    e0 = math.floor(math.log10(lo))
    e1 = math.ceil(math.log10(hi))
    for e in range(e0, e1 + 1):
        for m in (1, 2, 5):
            v = m * 10 ** e
            if lo * 0.999 <= v <= hi * 1.001:
                ticks.append(v)
    return ticks


class Axes:
    """一个绘图区域。"""

    def __init__(self, figure, box, xscale="linear", yscale="linear"):
        self.fig = figure
        self.x, self.y, self.w, self.h = box
        self.xscale = xscale
        self.yscale = yscale
        self._xlim = None
        self._ylim = None
        self._parts = []
        self._series = []
        self._title = ""
        self._xlabel = ""
        self._ylabel = ""
        self._legend = False
        self._equal = False

    # ---------- 坐标变换 ----------

    def _fwd(self, v, scale):
        if scale == "log":
            return math.log10(v) if v > 0 else -300.0
        return v

    def set_xlim(self, lo, hi):
        self._xlim = (self._fwd(lo, self.xscale), self._fwd(hi, self.xscale))
        return self

    def set_ylim(self, lo, hi):
        self._ylim = (self._fwd(lo, self.yscale), self._fwd(hi, self.yscale))
        return self

    def autoscale(self, pad=0.06):
        """按已添加的数据自动确定坐标范围。"""
        xs, ys = [], []
        for s in self._series:
            xs.extend(s["x"])
            ys.extend(s["y"])
        if not xs:
            return self
        xf = [self._fwd(v, self.xscale) for v in xs]
        yf = [self._fwd(v, self.yscale) for v in ys]
        self._xlim = self._expand(min(xf), max(xf), pad)
        self._ylim = self._expand(min(yf), max(yf), pad)
        return self

    @staticmethod
    def _expand(lo, hi, pad):
        if hi <= lo:
            pad = 0.5 if hi == lo else pad
            return lo - pad, hi + pad
        d = (hi - lo) * pad
        return lo - d, hi + d

    def _px(self, v):
        xf = self._fwd(v, self.xscale)
        lo, hi = self._xlim
        return self.x + (xf - lo) / (hi - lo) * self.w

    def _py(self, v):
        yf = self._fwd(v, self.yscale)
        lo, hi = self._ylim
        return self.y + self.h - (yf - lo) / (hi - lo) * self.h

    # ---------- 添加内容 ----------

    def plot(self, xs, ys, color=None, label=None, width=1.8, dash=None):
        idx = len(self._series)
        color = color or _PALETTE[idx % len(_PALETTE)]
        self._series.append({"x": list(xs), "y": list(ys), "color": color, "label": label})
        if label:
            self._legend = True
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        style = f'fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{dash_attr}'
        self._parts.append((ys[0] if ys else 0, "path", (xs, ys, style)))
        return self

    def scatter(self, xs, ys, color="#d1242f", r=3.2):
        self._parts.append((0, "scatter", (xs, ys, color, r)))
        return self

    def axhline(self, y, color=None, dash="5 4", width=1.2):
        color = color or "#8b949e"
        self._parts.append((y, "hlines", (y, color, dash, width)))
        return self

    def axvline(self, x, color=None, dash="5 4", width=1.2):
        color = color or "#8b949e"
        self._parts.append((0, "vlines", (x, color, dash, width)))
        return self

    def text(self, x, y, s, color="#57606a", size=11, anchor="start"):
        self._parts.append((y, "text", (x, y, s, color, size, anchor)))
        return self

    def mark_point(self, x, y, color="#d1242f", r=3.5, label=None, dx=7.0, dy=-6.0):
        self._parts.append((y, "point", (x, y, color, r, label, dx, dy)))
        return self

    def symbol(self, x, y, kind="x", color="#d1242f", size=5.0):
        """零极点专用符号：``x`` 表示极点，``o`` 表示零点（教材惯用画法）。"""
        self._parts.append((0, "symbol", (x, y, kind, color, size)))
        return self

    def set_title(self, s):
        self._title = s
        return self

    def set_xlabel(self, s):
        self._xlabel = s
        return self

    def set_ylabel(self, s):
        self._ylabel = s
        return self

    # ---------- 渲染 ----------

    def render(self):
        if self._xlim is None or self._ylim is None:
            self.autoscale()
        out = []

        # 外框
        out.append(
            f'<rect x="{self.x}" y="{self.y}" width="{self.w}" height="{self.h}" '
            f'fill="none" stroke="currentColor" class="axis" opacity="0.5"/>'
        )

        # 网格与刻度
        xt = _log_ticks(10 ** self._xlim[0], 10 ** self._xlim[1]) if self.xscale == "log" \
            else _nice_ticks(self._xlim[0], self._xlim[1])
        yt = _log_ticks(10 ** self._ylim[0], 10 ** self._ylim[1]) if self.yscale == "log" \
            else _nice_ticks(self._ylim[0], self._ylim[1])

        for tv in xt:
            px = self._px(tv)
            if not (self.x <= px <= self.x + self.w):
                continue
            out.append(f'<line x1="{px:.2f}" y1="{self.y}" x2="{px:.2f}" y2="{self.y + self.h}" class="grid"/>')
            out.append(f'<line x1="{px:.2f}" y1="{self.y + self.h}" x2="{px:.2f}" y2="{self.y + self.h + 4}" class="tick"/>')
            out.append(
                f'<text x="{px:.2f}" y="{self.y + self.h + 16}" class="tlabel" '
                f'text-anchor="middle">{escape(_fmt_tick(tv))}</text>'
            )

        for tv in yt:
            py = self._py(tv)
            if not (self.y <= py <= self.y + self.h):
                continue
            out.append(f'<line x1="{self.x}" y1="{py:.2f}" x2="{self.x + self.w}" y2="{py:.2f}" class="grid"/>')
            out.append(f'<line x1="{self.x - 4}" y1="{py:.2f}" x2="{self.x}" y2="{py:.2f}" class="tick"/>')
            out.append(
                f'<text x="{self.x - 7}" y="{py + 4:.2f}" class="tlabel" '
                f'text-anchor="end">{escape(_fmt_tick(tv))}</text>'
            )

        # 零轴加粗
        if self._xlim[0] < 0 < self._xlim[1]:
            zx = self._px(0)
            out.append(f'<line x1="{zx:.2f}" y1="{self.y}" x2="{zx:.2f}" y2="{self.y + self.h}" class="axis"/>')
        if self._ylim[0] < 0 < self._ylim[1]:
            zy = self._py(0)
            out.append(f'<line x1="{self.x}" y1="{zy:.2f}" x2="{self.x + self.w}" y2="{zy:.2f}" class="axis"/>')

        # 数据（按 y 值排序无意义，保持添加顺序更符合图层直觉）
        for _, kind, payload in self._parts:
            out.append(self._render_part(kind, payload))

        # 标题与轴标签
        if self._title:
            out.append(
                f'<text x="{self.x + self.w / 2:.1f}" y="{self.y - 12}" class="title" '
                f'text-anchor="middle">{escape(self._title)}</text>'
            )
        if self._xlabel:
            out.append(
                f'<text x="{self.x + self.w / 2:.1f}" y="{self.y + self.h + 34}" class="alabel" '
                f'text-anchor="middle">{escape(self._xlabel)}</text>'
            )
        if self._ylabel:
            cx, cy = self.x - 46, self.y + self.h / 2
            out.append(
                f'<text x="{cx:.1f}" y="{cy:.1f}" class="alabel" text-anchor="middle" '
                f'transform="rotate(-90 {cx:.1f} {cy:.1f})">{escape(self._ylabel)}</text>'
            )

        if self._legend:
            out.append(self._render_legend())
        return "".join(out)

    def _render_part(self, kind, payload):
        if kind == "path":
            xs, ys, style = payload
            if not xs:
                return ""
            pts = " ".join(f"{self._px(x):.2f},{self._py(y):.2f}" for x, y in zip(xs, ys))
            return f'<polyline points="{pts}" {style}/>'
        if kind == "scatter":
            xs, ys, color, r = payload
            return "".join(
                f'<circle cx="{self._px(x):.2f}" cy="{self._py(y):.2f}" r="{r}" fill="{color}"/>'
                for x, y in zip(xs, ys)
            )
        if kind == "hlines":
            y, color, dash, width = payload
            py = self._py(y)
            return (
                f'<line x1="{self.x}" y1="{py:.2f}" x2="{self.x + self.w}" y2="{py:.2f}" '
                f'stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>'
            )
        if kind == "vlines":
            x, color, dash, width = payload
            px = self._px(x)
            return (
                f'<line x1="{px:.2f}" y1="{self.y}" x2="{px:.2f}" y2="{self.y + self.h}" '
                f'stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>'
            )
        if kind == "text":
            x, y, s, color, size, anchor = payload
            return (
                f'<text x="{self._px(x):.2f}" y="{self._py(y):.2f}" fill="{color}" '
                f'font-size="{size}" text-anchor="{anchor}">{escape(s)}</text>'
            )
        if kind == "point":
            x, y, color, r, label, dx, dy = payload
            px, py = self._px(x), self._py(y)
            svg = f'<circle cx="{px:.2f}" cy="{py:.2f}" r="{r}" fill="{color}" stroke="none"/>'
            if label:
                svg += (
                    f'<text x="{px + dx:.2f}" y="{py + dy:.2f}" fill="{color}" '
                    f'font-size="10">{escape(label)}</text>'
                )
            return svg
        if kind == "symbol":
            x, y, k, color, s = payload
            px, py = self._px(x), self._py(y)
            if k == "x":
                return (
                    f'<line x1="{px - s:.2f}" y1="{py - s:.2f}" x2="{px + s:.2f}" y2="{py + s:.2f}" '
                    f'stroke="{color}" stroke-width="2"/>'
                    f'<line x1="{px - s:.2f}" y1="{py + s:.2f}" x2="{px + s:.2f}" y2="{py - s:.2f}" '
                    f'stroke="{color}" stroke-width="2"/>'
                )
            return (
                f'<circle cx="{px:.2f}" cy="{py:.2f}" r="{s}" fill="none" '
                f'stroke="{color}" stroke-width="1.8"/>'
            )
        return ""

    def _render_legend(self):
        items = [(s["color"], s["label"]) for s in self._series if s["label"]]
        if not items:
            return ""
        line_h = 17
        box_w = 150
        bx = self.x + self.w - box_w - 8
        by = self.y + 10
        out = [
            f'<rect x="{bx}" y="{by}" width="{box_w}" height="{line_h * len(items) + 8}" '
            f'rx="4" class="legend" fill-opacity="0.06" stroke="currentColor" stroke-opacity="0.15"/>'
        ]
        for i, (color, label) in enumerate(items):
            ly = by + 14 + i * line_h
            out.append(f'<line x1="{bx + 10}" y1="{ly - 4}" x2="{bx + 28}" y2="{ly - 4}" stroke="{color}" stroke-width="2.2"/>')
            out.append(f'<text x="{bx + 34}" y="{ly}" class="legend">{escape(label)}</text>')
        return "".join(out)


class Figure:
    """画布，可容纳多个 Axes。"""

    def __init__(self, width=760, height=440):
        self.width = width
        self.height = height
        self.axes = []

    def add_axes(self, box, xscale="linear", yscale="linear"):
        ax = Axes(self, box, xscale=xscale, yscale=yscale)
        self.axes.append(ax)
        return ax

    def render(self):
        body = "".join(ax.render() for ax in self.axes)
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.width} {self.height}" '
            f'width="{self.width}" height="{self.height}" font-family="{_FONT}" '
            f'color="#57606a">'
            f"<style>{_STYLE}</style>"
            f'<rect class="bg" x="0" y="0" width="{self.width}" height="{self.height}"/>'
            f"{body}</svg>"
        )

    def save(self, path):
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(self.render())
        return path
