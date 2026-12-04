"""多项式基本运算 —— 纯 Python 标准库实现。

约定：系数按 **降幂** 排列，例如 ``s^3 + 2s^2 + 5`` 表示为 ``[1, 2, 0, 5]``。
系数允许为复数，因此本模块同时适用于特征多项式与频域计算。
"""

from __future__ import annotations

__all__ = [
    "trim",
    "degree",
    "polyval",
    "polymul",
    "polyadd",
    "polysub",
    "polydivmod",
    "polyder",
    "monic",
    "real_if_close_poly",
]

# 判定"数值零"的阈值。多项式首项在运算后会残留 1e-16 量级的浮点误差，
# 若不去除会导致阶数虚高，进而让劳斯表行数、状态空间维数全部错位。
_EPS = 1e-12


def trim(coeffs):
    """去除首部（高阶）的数值零，保证最高次项系数非零。

    至少保留一项，全零多项式退化为 ``[0.0]``。
    """
    c = [complex(v) if isinstance(v, complex) else float(v) for v in coeffs]
    if not c:
        return [0.0]
    while len(c) > 1 and abs(c[0]) < _EPS:
        c.pop(0)
    return c


def degree(coeffs):
    """多项式阶次。零多项式返回 0。"""
    return len(trim(coeffs)) - 1


def polyval(coeffs, x):
    """Horner 法求值 ``P(x)``，支持复数 ``x``。

    直接展开幂次在阶次较高时会累积较多舍入误差，Horner 只需 n 次乘加。
    """
    acc = 0
    for a in coeffs:
        acc = acc * x + a
    return acc


def polymul(a, b):
    """多项式乘法（卷积）。"""
    a = trim(a)
    b = trim(b)
    out = [0.0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return trim(out)


def polyadd(a, b):
    """多项式加法。"""
    a = trim(a)
    b = trim(b)
    n = max(len(a), len(b))
    a = [0.0] * (n - len(a)) + a
    b = [0.0] * (n - len(b)) + b
    return trim([x + y for x, y in zip(a, b)])


def polysub(a, b):
    """多项式减法。"""
    return polyadd(a, [-v for v in trim(b)])


def polydivmod(a, b):
    """多项式带余除法，返回 ``(商, 余式)``。

    用于把分子阶次 >= 分母阶次的传递函数化为
    ``真分式 + 常数/多项式直通项``，这是状态空间实现的前置步骤。
    """
    a = trim(a)
    b = trim(b)
    if degree(b) == 0 and abs(b[0]) < _EPS:
        raise ZeroDivisionError("除式为零多项式")

    if len(a) < len(b):
        return [0.0], a

    rem = list(a)
    qlen = len(a) - len(b) + 1
    quot = [0.0] * qlen
    lead = b[0]
    for i in range(qlen):
        factor = rem[i] / lead
        quot[i] = factor
        if factor != 0:
            for j in range(len(b)):
                rem[i + j] -= factor * b[j]
    # 做完 qlen 步后，rem 的前 qlen 项理论上已消为零，其余即余式
    return trim(quot), trim(rem[qlen:])


def polyder(coeffs):
    """多项式求导，降幂系数。常数项求导返回 ``[0.0]``。"""
    c = trim(coeffs)
    n = len(c) - 1
    if n <= 0:
        return [0.0]
    return trim([c[i] * (n - i) for i in range(n)])


def monic(coeffs):
    """首一化：整体除以最高次系数，并返回原首项系数。"""
    c = trim(coeffs)
    lead = c[0]
    if abs(lead) < _EPS:
        raise ZeroDivisionError("首项系数为零，无法首一化")
    return [v / lead for v in c], lead


def real_if_close_poly(coeffs, tol=1e-10):
    """把虚部极小的复系数还原为实系数，便于输出整洁。"""
    out = []
    for v in coeffs:
        v = complex(v)
        out.append(v.real if abs(v.imag) < tol else v)
    return out
