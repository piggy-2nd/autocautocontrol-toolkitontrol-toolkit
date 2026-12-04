"""时域响应仿真。

传递函数先转换为可控标准形状态空间，再用四阶龙格-库塔法积分。
选 RK4 而非欧拉法的原因：在同等步数下局部截断误差从 :math:`O(h^2)` 降到
:math:`O(h^5)`，2000 步即可把二阶系统的响应算到小数点后四位，
而纯 Python 实现仍在毫秒量级完成。
"""

from __future__ import annotations

__all__ = ["step_response", "auto_time_span"]


def auto_time_span(sys, extra_poles=None):
    """依据极点分布估计合适的仿真时长。

    取极点实部绝对值的最小值 ``sigma``（主导极点衰减率），仿真到
    ``12/sigma``，约合 12 个时间常数，足够响应进入稳态。
    """
    poles = list(sys.poles)
    if extra_poles:
        poles.extend(extra_poles)
    real_parts = [abs(complex(p).real) for p in poles]
    real_parts = [v for v in real_parts if v > 1e-9]
    sigma = min(real_parts) if real_parts else 0.0
    if sigma < 1e-9:
        # 存在积分环节或纯虚极点，响应不收敛，给固定观察窗口
        return 12.0
    return 12.0 / sigma


def _derivative(A, B, x, u):
    """状态导数 ``dx/dt = A x + B u``。"""
    n = len(x)
    out = [0.0] * n
    for i in range(n):
        row = A[i]
        s = B[i] * u
        for j in range(n):
            s += row[j] * x[j]
        out[i] = s
    return out


def _rk4_step(A, B, x, u, h):
    """单步 RK4 积分，输入在步内视为常数（零阶保持）。"""
    n = len(x)
    k1 = _derivative(A, B, x, u)
    k2 = _derivative(A, B, [x[i] + 0.5 * h * k1[i] for i in range(n)], u)
    k3 = _derivative(A, B, [x[i] + 0.5 * h * k2[i] for i in range(n)], u)
    k4 = _derivative(A, B, [x[i] + h * k3[i] for i in range(n)], u)
    return [
        x[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        for i in range(n)
    ]


def step_response(sys, t_end=None, n_points=2000):
    """单位阶跃响应。

    Returns
    -------
    (t, y) : tuple[list[float], list[float]]
        等间隔时间点与对应的输出值。
    """
    A, B, C, D = sys.to_state_space()
    n = len(A)
    if n == 0:
        # 纯比例环节：输出恒为 D
        return [0.0, 1.0], [D, D]

    if t_end is None:
        t_end = auto_time_span(sys)
    h = t_end / (n_points - 1)
    u = 1.0

    x = [0.0] * n
    t_list = [0.0]
    y_list = [sum(C[i] * x[i] for i in range(n)) + D * u]

    for k in range(n_points - 1):
        x = _rk4_step(A, B, x, u, h)
        t_list.append((k + 1) * h)
        y_list.append(sum(C[i] * x[i] for i in range(n)) + D * u)

    return t_list, y_list
