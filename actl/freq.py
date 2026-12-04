"""频域分析：Bode 图数据、Nyquist 轨迹、稳定裕度。

稳定裕度的判定依据（教材第四章）：

* **相位裕度** :math:`\\gamma = 180^\\circ + \\angle G(j\\omega_c)`，
  其中 :math:`\\omega_c` 是幅值穿越频率（:math:`|G|=1`）；
* **幅值裕度** :math:`K_g = -20\\lg|G(j\\omega_g)|` dB，
  其中 :math:`\\omega_g` 是相位穿越频率（:math:`\\angle G=-180^\\circ`）。

闭环稳定要求 :math:`\\gamma>0` 且 :math:`K_g>0\\,\\text{dB}`。
"""

from __future__ import annotations

import cmath
import math

__all__ = [
    "auto_freq_range",
    "freq_response",
    "stability_margins",
    "nyquist_data",
]

_MIN_DB = -400.0


def auto_freq_range(sys):
    """由零极点模长估计合适的频率扫描区间。

    取全部非零零极点的模，向两侧各扩展两个数量级。
    """
    modulus = []
    for r in list(sys.poles) + list(sys.zeros):
        m = abs(complex(r))
        if m > 1e-9:
            modulus.append(m)
    if not modulus:
        return 1e-2, 1e2
    lo = min(modulus) / 100.0
    hi = max(modulus) * 100.0
    return lo, hi


def _logspace(w_min, w_max, n):
    if n < 2:
        return [w_min]
    a, b = math.log10(w_min), math.log10(w_max)
    return [10 ** (a + (b - a) * i / (n - 1)) for i in range(n)]


def _unwrap(phases_deg):
    """把相位展开成连续曲线，避免 ±180° 处的跳变破坏穿越点判定。"""
    if not phases_deg:
        return []
    out = [phases_deg[0]]
    for p in phases_deg[1:]:
        d = p - out[-1]
        while d > 180.0:
            d -= 360.0
        while d < -180.0:
            d += 360.0
        out.append(out[-1] + d)
    return out


def freq_response(sys, w_min=None, w_max=None, n=800):
    """频率响应。

    Returns
    -------
    (ws, mag_db, phase_deg) : tuple[list, list, list]
        角频率序列、幅值（dB）、连续相位（度）。
    """
    if w_min is None or w_max is None:
        lo, hi = auto_freq_range(sys)
        w_min = w_min if w_min is not None else lo
        w_max = w_max if w_max is not None else hi

    ws = _logspace(w_min, w_max, n)
    mag_db = []
    phase = []
    for w in ws:
        g = sys.freqresp(w)
        m = abs(g)
        mag_db.append(20.0 * math.log10(m) if m > 1e-30 else _MIN_DB)
        phase.append(math.degrees(cmath.phase(g)))
    return ws, mag_db, _unwrap(phase)


def _interp(x, xs, ys):
    """在 ``xs`` 上线性插值，要求 ``xs`` 单调。"""
    for i in range(1, len(xs)):
        lo, hi = xs[i - 1], xs[i]
        if (lo - x) * (hi - x) <= 0 and hi != lo:
            t = (x - lo) / (hi - lo)
            return ys[i - 1] + t * (ys[i] - ys[i - 1])
    return None


def stability_margins(sys, w_min=None, w_max=None, n=4000):
    """计算相位裕度与幅值裕度。

    Returns
    -------
    dict
        ``phase_margin_deg``、``gain_margin_db``、``crossover_freq``（幅值穿越）、
        ``phase_crossover_freq``、``stable``（裕度均为正）。
        找不到穿越点（如幅值始终大于 1）时对应字段为 ``None``。
    """
    ws, mag_db, phase = freq_response(sys, w_min, w_max, n)
    log_ws = [math.log10(w) for w in ws]

    pm = None
    wc = None
    for i in range(1, len(ws)):
        if mag_db[i - 1] == 0.0:
            wc = ws[i - 1]
            ph_at = phase[i - 1]
            pm = 180.0 + ph_at
            break
        if (mag_db[i - 1] > 0) != (mag_db[i] > 0):
            # 在对数频率轴上插值，保证穿越频率的精度
            t = -mag_db[i - 1] / (mag_db[i] - mag_db[i - 1])
            lw = log_ws[i - 1] + t * (log_ws[i] - log_ws[i - 1])
            wc = 10 ** lw
            ph_at = phase[i - 1] + t * (phase[i] - phase[i - 1])
            pm = 180.0 + ph_at
            break

    gm = None
    wg = None
    for i in range(1, len(phase)):
        a, b = phase[i - 1] + 180.0, phase[i] + 180.0
        if (a > 0) != (b > 0):
            t = -a / (b - a)
            lw = log_ws[i - 1] + t * (log_ws[i] - log_ws[i - 1])
            wg = 10 ** lw
            mag_at = mag_db[i - 1] + t * (mag_db[i] - mag_db[i - 1])
            gm = -mag_at
            break

    stable = None
    if pm is not None:
        stable = pm > 0 and (gm is None or gm > 0)

    return {
        "phase_margin_deg": pm,
        "gain_margin_db": gm,
        "crossover_freq": wc,
        "phase_crossover_freq": wg,
        "stable": stable,
    }


def nyquist_data(sys, w_min=None, w_max=None, n=2000):
    """Nyquist 轨迹（仅正频率部分，负频率由绘图时镜像得到）。

    Returns
    -------
    tuple[list[float], list[float]]
        实部与虚部序列。
    """
    if w_min is None or w_max is None:
        lo, hi = auto_freq_range(sys)
        w_min = w_min if w_min is not None else lo
        w_max = w_max if w_max is not None else hi
    ws = _logspace(w_min, w_max, n)
    re = []
    im = []
    for w in ws:
        g = sys.freqresp(w)
        re.append(g.real)
        im.append(g.imag)
    return re, im
