"""传递函数模型。

核心约定：``TransferFunction(num, den)`` 按降幂存放分子分母系数，
单位负反馈、频率响应、状态空间实现均以此为基础。
"""

from __future__ import annotations

from . import poly
from .roots import polynomial_roots

__all__ = ["TransferFunction", "format_poly"]


def _fmt_num(v, digits=4):
    """把系数格式化为紧凑的十进制串。"""
    v = complex(v)
    if abs(v.imag) > 1e-12:
        return f"({v.real:.{digits}g}{v.imag:+.{digits}g}j)"
    v = v.real
    if v != v:
        return "NaN"
    if v == float("inf"):
        return "∞"
    if v == float("-inf"):
        return "-∞"
    if abs(v - round(v)) < 1e-12:
        return str(int(round(v)))
    return f"{v:.{digits}g}"


def format_poly(coeffs, var="s", digits=4):
    """把降幂系数渲染成人类可读的多项式字符串。

    例：``[1, 0, 3, 5]`` -> ``s^3 + 3s + 5``
    """
    coeffs = poly.trim(coeffs)
    n = len(coeffs) - 1
    parts = []
    for idx, c in enumerate(coeffs):
        c = complex(c)
        if abs(c) < 1e-12:
            continue
        power = n - idx
        mag = abs(c)
        sign = "-" if c.real < 0 else "+"
        body = _fmt_num(mag, digits)
        if power == 0:
            token = body
        elif power == 1:
            token = f"{var}" if body == "1" else f"{body}{var}"
        else:
            token = f"{var}^{power}" if body == "1" else f"{body}{var}^{power}"
        parts.append((sign, token))

    if not parts:
        return "0"

    out = ""
    for i, (sign, token) in enumerate(parts):
        if i == 0:
            out += f"-{token}" if sign == "-" else token
        else:
            out += f" {sign} {token}"
    return out


class TransferFunction:
    """连续时间传递函数 :math:`G(s) = N(s)/D(s)`。"""

    def __init__(self, num, den, name="G"):
        num = poly.trim(num)
        den = poly.trim(den)
        if all(abs(v) < 1e-12 for v in den):
            raise ValueError("分母不能为零多项式")
        self.num = num
        self.den = den
        self.name = name

    # ---------- 构造 ----------

    @classmethod
    def from_zeros_poles(cls, zeros, poles, gain=1.0, name="G"):
        """由零点、极点、根轨迹增益构造传递函数。"""
        num = [gain]
        for z in zeros:
            num = poly.polymul(num, [1, -z])
        den = [1.0]
        for p in poles:
            den = poly.polymul(den, [1, -p])
        return cls(num, den, name)

    # ---------- 基本属性 ----------

    @property
    def order(self):
        """分母阶次，即系统阶数。"""
        return poly.degree(self.den)

    @property
    def zeros(self):
        return polynomial_roots(self.num)

    @property
    def poles(self):
        return polynomial_roots(self.den)

    @property
    def dc_gain(self):
        """直流增益 G(0)。含积分环节（分母常数项为 0）时返回无穷大。"""
        den0 = self.den[-1]
        if abs(den0) < 1e-12:
            return float("inf")
        return self.num[-1] / den0

    @property
    def system_type(self):
        """系统型别：分母中 s=0 处的极点个数（0 型 / I 型 / II 型...）。"""
        count = 0
        for c in reversed(self.den):
            if abs(c) < 1e-12:
                count += 1
            else:
                break
        return count

    def is_proper(self):
        """是否为真分式或有理真分式（分子阶次 <= 分母阶次）。"""
        return poly.degree(self.num) <= poly.degree(self.den)

    # ---------- 运算 ----------

    def __call__(self, s):
        return poly.polyval(self.num, s) / poly.polyval(self.den, s)

    def freqresp(self, omega):
        """频率响应 :math:`G(j\\omega)`。"""
        return self(complex(0, omega))

    def series(self, other):
        """串联：G1 * G2。"""
        return TransferFunction(
            poly.polymul(self.num, other.num),
            poly.polymul(self.den, other.den),
            name=f"{self.name}*{other.name}",
        )

    def feedback(self, K=1.0, H=None):
        """闭环传递函数。

        标准负反馈结构：前向通道 ``K*G``，反馈通道 ``H``（默认单位反馈），

        .. math:: \\Phi(s) = \\frac{K G(s)}{1 + K G(s) H(s)}

        这是根轨迹与稳定性分析的基础。
        """
        if H is None:
            h_num, h_den = [1.0], [1.0]
        else:
            h_num, h_den = H.num, H.den

        num_cl = poly.polymul([K], poly.polymul(self.num, h_den))
        loop_num = poly.polymul(self.num, h_num)
        loop_den = poly.polymul(self.den, h_den)
        den_cl = poly.polyadd(loop_den, poly.polymul([K], loop_num))
        return TransferFunction(num_cl, den_cl, name=f"Phi_{self.name}")

    def char_poly(self, K=1.0, H=None):
        """闭环特征多项式 ``D(s) + K*N(s)*H(s)``（单位反馈时即 D + K*N）。"""
        if H is None:
            h_num, h_den = [1.0], [1.0]
        else:
            h_num, h_den = H.num, H.den
        loop_den = poly.polymul(self.den, h_den)
        loop_num = poly.polymul(self.num, h_num)
        return poly.polyadd(loop_den, poly.polymul([K], loop_num))

    def to_state_space(self):
        """可控标准形实现，返回 ``(A, B, C, D)``。

        对 :math:`G(s)=N(s)/D(s)` 先做带余除法得到真分式部分，再按

        .. math::
            A=\\begin{pmatrix}0&1&&\\\\ &\\ddots&\\ddots&\\\\ &&&1\\\\ -a_0&-a_1&\\cdots&-a_{n-1}\\end{pmatrix},
            B=\\begin{pmatrix}0\\\\\\vdots\\\\0\\\\1\\end{pmatrix}

        装配。控制理论教材中的标准形式，便于人工核对。
        """
        quot, rem = poly.polydivmod(self.num, self.den)
        d_lead = self.den[0]
        den_monic = [v / d_lead for v in self.den]
        rem = [v / d_lead for v in rem]

        n = len(den_monic) - 1
        A = [[0.0] * n for _ in range(n)]
        for i in range(n - 1):
            A[i][i + 1] = 1.0
        for j in range(n):
            A[n - 1][j] = -den_monic[n - j].real

        B = [0.0] * n
        B[-1] = 1.0

        # 余式按升幂对齐到 n 位，高位补零
        c = [0.0] * n
        asc = list(reversed(rem))
        for i, v in enumerate(asc[:n]):
            c[i] = complex(v).real
        C = c

        D = complex(quot[-1]).real if len(quot) >= 1 else 0.0
        return A, B, C, D

    # ---------- 展示 ----------

    def __str__(self):
        head = f"{self.name}(s) = " if self.name else ""
        return f"{head}({format_poly(self.num)}) / ({format_poly(self.den)})"

    def __repr__(self):
        return f"TransferFunction(num={self.num}, den={self.den}, name='{self.name}')"

    def describe(self, digits=4):
        """多行结构化描述，便于命令行查看。"""
        lines = [str(self)]
        lines.append(f"  阶次      : {self.order}")
        lines.append(f"  零点      : {_fmt_roots(self.zeros, digits)}")
        lines.append(f"  极点      : {_fmt_roots(self.poles, digits)}")
        lines.append(f"  直流增益  : {_fmt_num(self.dc_gain, digits)}")
        lines.append(f"  系统型别  : {self.system_type} 型")
        return "\n".join(lines)


def _fmt_roots(roots, digits=4):
    if not roots:
        return "无"
    return ", ".join(_fmt_num(r, digits) for r in roots)
