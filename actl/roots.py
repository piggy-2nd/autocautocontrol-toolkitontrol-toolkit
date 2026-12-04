"""多项式求根 —— Durand-Kerner（Weierstrass）迭代法。

选用理由：无需初值猜测、对所有根同时收敛、只依赖复数四则运算，
因此不需要任何第三方数值库。对控制系统的特征方程（阶次通常 <= 6）
精度完全可以满足工程与绘图需要。

迭代公式（设首一化多项式为 :math:`P(z)`）::

    z_i^{(k+1)} = z_i^{(k)} - P(z_i^{(k)}) / prod_{j != i}(z_i^{(k)} - z_j^{(k)})

其中分母是除自身外全部根的连乘积，因此能同时逼近所有根而不互相干扰。
"""

from __future__ import annotations

from .poly import polyval, trim

__all__ = ["polynomial_roots"]

# 根轨迹扫描时会对同一特征方程族反复求根。把上一组根作为初值传入，
# 迭代次数可下降一个数量级（根的连续性思想，即根轨迹的"连续"性质）。
_DEFAULT_TOL = 1e-12
_DEFAULT_MAX_ITER = 400


def polynomial_roots(coeffs, tol=_DEFAULT_TOL, max_iter=_DEFAULT_MAX_ITER, initial=None):
    """求多项式全部复根。

    Parameters
    ----------
    coeffs : sequence
        降幂系数，允许复数。
    tol : float
        相邻两次迭代的最大位移小于该值即判定收敛。
    max_iter : int
        最大迭代次数。重根处收敛为线性，可能需要更多轮。
    initial : sequence of complex, optional
        迭代初值。长度必须与根数一致，用于根轨迹扫描加速。

    Returns
    -------
    list[complex]
        按实部、虚部升序排列的根。
    """
    c = trim(coeffs)
    n = len(c) - 1
    if n <= 0:
        return []
    if n == 1:
        return [-c[1] / c[0]]

    lead = c[0]
    a = [v / lead for v in c]  # 首一化，避免每次迭代做除法

    if initial is not None and len(initial) == n:
        z = [complex(v) for v in initial]
        # 初值若含重复点，Durand-Kerner 分母为零会直接失效，需微扰
        for i in range(n):
            for j in range(i):
                if abs(z[i] - z[j]) < 1e-9:
                    z[i] += 1e-6 * (1 + 1j)
    else:
        # 经典初值：在复平面上沿螺旋分布，能天然避开正实轴上的对称陷阱
        z = [(0.4 + 0.9j) ** k for k in range(n)]

    for _ in range(max_iter):
        max_delta = 0.0
        updated = [0j] * n
        for i in range(n):
            zi = z[i]
            denom = 1 + 0j
            for j in range(n):
                if j != i:
                    denom *= zi - z[j]
            # 分母趋零说明两个根几乎重合，直接跳过本轮更新以保持稳定
            if abs(denom) < 1e-300:
                updated[i] = zi
                continue
            delta = polyval(a, zi) / denom
            updated[i] = zi - delta
            if abs(delta) > max_delta:
                max_delta = abs(delta)
        z = updated
        if max_delta < tol:
            break

    cleaned = []
    for zi in z:
        scale = max(1.0, abs(zi))
        if abs(zi.imag) < 1e-9 * scale:
            zi = complex(zi.real, 0.0)
        elif abs(zi.real) < 1e-9 * scale:
            zi = complex(0.0, zi.imag)
        cleaned.append(zi)

    cleaned.sort(key=lambda v: (round(v.real, 9), round(v.imag, 9)))
    return cleaned
