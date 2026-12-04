"""根轨迹计算。

根轨迹的数学本质：闭环特征方程

.. math:: 1 + K \\frac{N(s)}{D(s)} = 0 \\iff D(s) + K N(s) = 0

当 :math:`K` 从 0 连续增大到 :math:`+\\infty` 时，方程的 ``deg D`` 个根在复平面上
连续移动，其轨迹即根轨迹。因此只要对一系列 :math:`K` 反复求根即可得到精确曲线，
无需依赖相角条件的几何作图。

**实现要点**：每个增益点都用标准初值独立求根，再把得到的根按"与上一组根
距离最近"重新指派给各分支。早期版本曾用上一步的根作迭代初值以加速，但在
分离点附近两个根几乎重合，Durand-Kerner 的分母趋零会让迭代值被甩到远处、
后续全部收敛到错误的根上。独立求根牺牲少量速度，换来全增益范围的稳定。
"""

from __future__ import annotations

import math

from . import poly
from .roots import polynomial_roots

__all__ = ["root_locus", "breakaway_points", "K_MIN", "K_MAX_DEFAULT"]

K_MIN = 1e-4
K_MAX_DEFAULT = 1e5


def root_locus(sys, k_min=K_MIN, k_max=None, n_points=600):
    """计算根轨迹。

    Parameters
    ----------
    sys : TransferFunction
        开环传递函数 :math:`G(s)`（根轨迹增益 :math:`K` 单独提出）。
    k_min, k_max : float
        增益扫描范围。``k_max`` 为 None 时按极点/零点模长自动估计。
    n_points : int
        扫描点数，对数均匀分布。

    Returns
    -------
    list[tuple[float, list[complex]]]
        ``(K, 该 K 下全部闭环极点)`` 的序列，起点为 ``K=0`` 的开环极点。
        ``roots[j]`` 在所有元素中按分支对应，可直接连线。
    """
    if k_max is None:
        k_max = _auto_k_max(sys)

    den = sys.den
    num = sys.num

    results = []
    prev = None
    log_min, log_max = math.log10(k_min), math.log10(k_max)

    for i in range(n_points + 1):
        if i == 0:
            K = 0.0
        else:
            t = (i - 1) / max(1, n_points - 1)
            K = 10 ** (log_min + (log_max - log_min) * t)

        # 特征多项式 D(s) + K·N(s)
        char = poly.polyadd(den, [K * v for v in num])
        roots = polynomial_roots(char)

        # 每点独立求根后，按"距离最近"把根重新指派到各分支，
        # 保证同一条分支在复平面上是连续曲线而非乱跳的散点。
        if prev is not None:
            roots = _match_branches(prev, roots)
        results.append((K, roots))
        prev = roots

    return results


def _match_branches(prev, cur):
    """把 ``cur`` 中的根重新排列，使第 i 个根尽量接近 ``prev[i]``。

    采用全局最小距离优先的贪心配对：把所有 ``(距离, 旧序号, 新序号)``
    排序后依次占用，小规模（n <= 6）下等价于最优匹配。
    """
    n_prev, n_cur = len(prev), len(cur)
    if n_prev != n_cur:
        return cur

    pairs = []
    for i in range(n_prev):
        for j in range(n_cur):
            pairs.append((abs(cur[j] - prev[i]), i, j))
    pairs.sort(key=lambda t: t[0])

    ordered = [None] * n_prev
    used = set()
    for _, i, j in pairs:
        if ordered[i] is None and j not in used:
            ordered[i] = cur[j]
            used.add(j)

    # 兜底：极端情况下贪心可能留下空位，用剩余的根补上
    rest = [cur[j] for j in range(n_cur) if j not in used]
    for i in range(n_prev):
        if ordered[i] is None and rest:
            ordered[i] = rest.pop(0)
    return ordered


def _auto_k_max(sys):
    """按零极点模长比例估计合适的增益上限。

    目的是让轨迹"跑完"：无零点时根会趋于无穷远，取到根模长约为
    极点模长的 20 倍；有零点时根趋于零点，需要更大的增益。
    """
    pole_mods = [abs(p) for p in sys.poles if abs(p) > 1e-9]
    zero_mods = [abs(z) for z in sys.zeros if abs(z) > 1e-9]
    if not pole_mods:
        return K_MAX_DEFAULT
    if not zero_mods:
        # 无有限零点：根沿渐近线趋向无穷，K 与距离的 n 次方同阶
        scale = max(pole_mods) ** max(1, sys.order)
        return max(1.0, 50.0 * scale)
    # 有零点：需要足够大的增益才能看清根向零点收敛
    ratio = max(pole_mods) / min(zero_mods)
    return max(10.0, 20.0 * ratio * max(pole_mods) ** (sys.order - len(zero_mods) or 1))


def breakaway_points(sys, tol=1e-6):
    """分离点 / 会合点。

    根轨迹上重根满足 :math:`dK/ds = 0`。由 :math:`K = -D(s)/N(s)` 得

    .. math:: D'(s)N(s) - D(s)N'(s) = 0

    解出该方程的全部根，再筛出 :math:`K=-D/N \\ge 0` 的实根即为分离点。

    Returns
    -------
    list[tuple[complex, float]]
        ``(分离点, 对应增益 K)`` 列表，按 K 升序。
    """
    den, num = sys.den, sys.num
    d_den = poly.polyder(den)
    d_num = poly.polyder(num)

    eq = poly.polysub(poly.polymul(d_den, num), poly.polymul(den, d_num))
    if poly.degree(eq) == 0:
        return []

    out = []
    for r in polynomial_roots(eq):
        if abs(r.imag) > tol:
            continue
        n_val = poly.polyval(num, r)
        if abs(n_val) < 1e-12:
            continue
        K = -poly.polyval(den, r) / n_val
        K = complex(K).real
        if K >= -1e-12:
            out.append((complex(r.real, 0.0), max(K, 0.0)))
    out.sort(key=lambda pair: pair[1])
    return out
