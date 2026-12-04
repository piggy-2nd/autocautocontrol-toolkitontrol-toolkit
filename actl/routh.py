"""劳斯稳定判据（Routh-Hurwitz）。

不需要解方程就能判定特征多项式是否有右半平面根，是经典控制里
最常用的稳定性工具，也是考研 873 的固定考点。本模块完整处理教材
中提到的两种退化情形：

1. **某行首列为零**：用无穷小量 ``eps`` 替代，继续列表；
2. **某行全为零**：说明存在关于原点对称的根，用上一行构造辅助多项式，
   对其求导后用导函数系数替换该行。
"""

from __future__ import annotations

from . import poly

__all__ = ["routh_table", "routh_stability", "format_routh"]

_TOL = 1e-12
_EPS = 1e-9


def routh_table(den, eps=_EPS):
    """生成劳斯表。

    Parameters
    ----------
    den : sequence
        特征多项式系数，降幂。
    eps : float
        首列为零时使用的替代小量。

    Returns
    -------
    dict
        ``rows`` 二维表（第一行为最高次项所在行）、``n_rhp`` 右半平面根数、
        ``stable`` 是否稳定、``degenerate`` 退化情形标记列表。
    """
    c = poly.trim(den)
    # 严格来说劳斯判据要求首项为正，否则符号变化次数的解读会反过来
    if c[0] < 0:
        c = [-v for v in c]
    n = len(c) - 1
    if n == 0:
        return {"rows": [[c[0]]], "n_rhp": 0, "stable": True, "degenerate": []}

    width = (n + 2) // 2

    row0 = [complex(c[i]).real for i in range(0, len(c), 2)]
    row1 = [complex(c[i]).real for i in range(1, len(c), 2)]
    row0 += [0.0] * (width - len(row0))
    row1 += [0.0] * (width - len(row1))

    rows = [row0, row1]
    degenerate = []

    for i in range(2, n + 1):
        prev, prev2 = rows[i - 1], rows[i - 2]

        # 情形 2：整行为零（对称根，通常是虚轴上的共轭根或成对实根）
        if all(abs(v) < _TOL for v in prev):
            order = n - (i - 2)
            aux = _aux_poly(prev2, order)
            deriv = _derivative(aux)
            new_row = [0.0] * width
            # 导函数降幂排列，第 0 项正好落在该行对应的最高幂次上
            for k, v in enumerate(deriv[:width]):
                new_row[k] = v
            rows[i - 1] = new_row
            prev = new_row
            degenerate.append({"row": i - 1, "type": "zero_row", "aux": aux})

        # 情形 1：首列为零，用 eps 顶替
        if abs(prev[0]) < _TOL:
            prev[0] = eps
            degenerate.append({"row": i - 1, "type": "epsilon"})

        new_row = []
        for k in range(width - 1):
            a = prev[0]
            b = prev[k + 1] if k + 1 < len(prev) else 0.0
            cc = prev2[0]
            d = prev2[k + 1] if k + 1 < len(prev2) else 0.0
            new_row.append((a * d - cc * b) / a)
        new_row.append(0.0)

        # 整行为零时保留原样，交给下一轮按辅助方程处理；
        # 仅首列为零而该行非零时，才用 eps 顶替
        if new_row and not all(abs(v) < _TOL for v in new_row):
            if abs(new_row[0]) < _TOL:
                new_row[0] = eps
                degenerate.append({"row": i, "type": "epsilon"})
        rows.append(new_row)

    first_col = [r[0] for r in rows]
    changes = 0
    # 首列已被 eps 顶替，理论上不含零；仍跳过极端舍入导致的零值以防误判
    signs = [1 if v > 0 else -1 for v in first_col if abs(v) > _TOL]
    for a, b in zip(signs, signs[1:]):
        if a != b:
            changes += 1

    return {
        "rows": rows,
        "n_rhp": changes,
        "stable": changes == 0,
        "degenerate": degenerate,
        "first_column": first_col,
    }


def _aux_poly(row, order):
    """由全零行的上一行反推辅助多项式（只含与 order 同奇偶的幂次）。

    ``row`` 的列依次对应 ``s^order, s^(order-2), s^(order-4), ...``，
    因此按降幂展开后，缺失的幂次用 0 填充。
    """
    coeffs = [0.0] * (order + 1)
    for k, v in enumerate(row):
        power = order - 2 * k
        if power < 0:
            break
        coeffs[order - power] = v
    return poly.trim(coeffs)


def _derivative(coeffs):
    """多项式求导，降幂系数。"""
    n = len(coeffs) - 1
    return [coeffs[i] * (n - i) for i in range(n)]


def routh_stability(den, eps=_EPS):
    """稳定性判定结果摘要。

    Returns
    -------
    dict
        ``stable`` 是否渐近稳定、``n_rhp`` 右半平面根数、
        ``n_marginal`` 虚轴上根数（仅作提示）。
    """
    info = routh_table(den, eps=eps)
    has_zero_row = any(d["type"] == "zero_row" for d in info["degenerate"])
    n = poly.degree(den)
    n_marginal = 0
    if has_zero_row:
        # 出现全零行说明有对称根；渐进稳定要求首列同号且无全零行
        info["stable"] = False
        aux = next(d["aux"] for d in info["degenerate"] if d["type"] == "zero_row")
        n_marginal = poly.degree(aux)
    info["n_marginal"] = n_marginal
    info["order"] = n
    return info


def format_routh(den, digits=5):
    """把劳斯表渲染成对齐的文本表格，便于命令行查看与核对。"""
    info = routh_table(den)
    n = poly.degree(den)
    rows = info["rows"]
    width = max(len(r) for r in rows)

    label_w = 7
    col_w = 15
    header = " " * label_w + "".join(f"{'c' + str(k + 1):>{col_w}}" for k in range(width))
    lines = [header, "-" * len(header)]

    for i, row in enumerate(rows):
        power = n - i
        label = "s" if power == 1 else ("1" if power == 0 else f"s^{power}")
        line = f"{label:<{label_w}}"
        for k in range(width):
            v = row[k] if k < len(row) else 0.0
            line += f"{v:>{col_w}.{digits}g}"
        lines.append(line)

    lines.append("")
    lines.append(f"首列符号变化次数 = {info['n_rhp']}  ->  右半平面根数 = {info['n_rhp']}")
    lines.append(f"结论：{'系统渐近稳定' if info['stable'] else '系统不稳定 / 临界稳定'}")
    if info["degenerate"]:
        kinds = ", ".join(sorted({d["type"] for d in info["degenerate"]}))
        lines.append(f"退化情形：{kinds}（已按教材规则处理）")
    return "\n".join(lines)
