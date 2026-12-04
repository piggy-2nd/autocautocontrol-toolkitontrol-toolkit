"""actl —— 自动控制原理工具箱（零第三方依赖）。

面向经典控制理论的纯 Python 实现，覆盖稳定性判据、时域响应、
频域分析与根轨迹绘制，输出矢量 SVG 图形。

快速上手::

    from actl import TransferFunction

    G = TransferFunction([1], [1, 2, 5], name="G")
    print(G.describe())
"""

from __future__ import annotations

from . import poly
from .roots import polynomial_roots
from .tf import TransferFunction, format_poly

__version__ = "0.1.0"
__all__ = [
    "TransferFunction",
    "format_poly",
    "polynomial_roots",
    "poly",
    "__version__",
]
