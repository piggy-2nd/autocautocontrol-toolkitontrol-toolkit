"""核心算法的单元测试。

所有断言都用**解析解**做基准，而不是用实现自身产生的数值互相比较，
这样测试才真正具备校验能力。运行方式::

    python -m unittest discover -s tests -v
"""

from __future__ import annotations

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from actl import TransferFunction
from actl.freq import stability_margins
from actl.locus import breakaway_points
from actl.poly import polyder, polydivmod, polymul, polyval
from actl.response import step_response
from actl.roots import polynomial_roots
from actl.routh import routh_stability
from actl.specs import step_specs


class TestPoly(unittest.TestCase):
    def test_horner(self):
        # 2s^3 - 6s + 5 在 s=2 处 = 16 - 12 + 5 = 9
        self.assertAlmostEqual(polyval([2, 0, -6, 5], 2), 9.0)

    def test_multiply(self):
        # (s+1)(s+2) = s^2 + 3s + 2
        self.assertEqual(polymul([1, 1], [1, 2]), [1.0, 3.0, 2.0])

    def test_divide(self):
        quot, rem = polydivmod([1, 0, 1], [1, 1])
        self.assertEqual(quot, [1.0, -1.0])   # s - 1
        self.assertEqual(rem, [2.0])          # 余 2

    def test_derivative(self):
        # d/ds (s^3 + 3s^2 + 2s) = 3s^2 + 6s + 2
        self.assertEqual(polyder([1, 3, 2, 0]), [3.0, 6.0, 2.0])


class TestRoots(unittest.TestCase):
    def test_real_roots(self):
        r = polynomial_roots([1, 6, 11, 6])
        for expected in (-1, -2, -3):
            self.assertTrue(any(abs(x - expected) < 1e-9 for x in r))

    def test_complex_roots(self):
        # s^2 + 2s + 5 = 0 -> -1 +- 2j
        r = polynomial_roots([1, 2, 5])
        self.assertAlmostEqual(r[0].real, -1.0, places=9)
        self.assertAlmostEqual(abs(r[0].imag), 2.0, places=9)

    def test_repeated_root(self):
        r = polynomial_roots([1, -2, 1])   # (s-1)^2
        self.assertTrue(all(abs(x - 1) < 1e-6 for x in r))

    def test_pure_imaginary(self):
        r = polynomial_roots([1, 0, 4])    # +-2j
        self.assertTrue(all(abs(abs(x.imag) - 2.0) < 1e-9 for x in r))


class TestRouth(unittest.TestCase):
    def test_stable(self):
        # (s+1)(s+2)(s+3) 全左半平面
        self.assertTrue(routh_stability([1, 6, 11, 6])["stable"])

    def test_unstable_two_rhp(self):
        self.assertEqual(routh_stability([1, 1, 2, 8])["n_rhp"], 2)

    def test_unstable_fourth_order(self):
        self.assertEqual(routh_stability([1, 2, 3, 4, 5])["n_rhp"], 2)

    def test_zero_row(self):
        # (s+2)(s^2+1)：虚轴上一对根，触发全零行
        info = routh_stability([1, 2, 1, 2])
        self.assertFalse(info["stable"])
        self.assertEqual(info["n_rhp"], 0)
        self.assertEqual(info["n_marginal"], 2)
        self.assertTrue(any(d["type"] == "zero_row" for d in info["degenerate"]))


class TestStepResponse(unittest.TestCase):
    def setUp(self):
        # 标准二阶：omega_n = 2, zeta = 0.5
        self.tf = TransferFunction([4], [1, 2, 4], name="G")
        self.t, self.y = step_response(self.tf)
        self.specs = step_specs(self.t, self.y)

    def test_steady_state(self):
        self.assertAlmostEqual(self.specs["steady_state"], 1.0, places=4)

    def test_overshoot_theory(self):
        # sigma = exp(-pi*zeta/sqrt(1-zeta^2)) = 16.303%
        expected = math.exp(-math.pi * 0.5 / math.sqrt(0.75)) * 100
        self.assertAlmostEqual(self.specs["overshoot_pct"], expected, places=2)

    def test_peak_time_theory(self):
        # tp = pi / (omega_n * sqrt(1-zeta^2)) = 1.8138 s
        expected = math.pi / (2 * math.sqrt(0.75))
        self.assertAlmostEqual(self.specs["peak_time"], expected, places=3)

    def test_settling_time_theory(self):
        # ts(2%) ~= 4 / (zeta*omega_n) = 4 s（工程近似）
        self.assertAlmostEqual(self.specs["settling_time"], 4.0, delta=0.2)

    def test_damping_recovery(self):
        # 由超调量反解阻尼比应回到 0.5
        self.assertAlmostEqual(self.specs["equivalent_damping"], 0.5, places=2)

    def test_first_order_rise_time(self):
        # 1/(s+1) 的 10%-90% 上升时间 = ln9
        t, y = step_response(TransferFunction([1], [1, 1]))
        self.assertAlmostEqual(step_specs(t, y)["rise_time"], math.log(9), places=2)


class TestFrequency(unittest.TestCase):
    def test_margins_type1(self):
        # G = 10/(s(s+1))：解析解 wc^4 + wc^2 - 100 = 0
        tf = TransferFunction([10], [1, 1, 0])
        wc = math.sqrt((-1 + math.sqrt(401)) / 2)
        gamma = 90 - math.degrees(math.atan(wc))
        m = stability_margins(tf)
        self.assertAlmostEqual(m["crossover_freq"], wc, places=3)
        self.assertAlmostEqual(m["phase_margin_deg"], gamma, places=1)
        # 一阶分母系统相位渐近 -180 但不穿越，幅值裕度为无穷
        self.assertIsNone(m["gain_margin_db"])

    def test_margins_third_order(self):
        # G = 1/(s(s+1)(s+2))：相位穿越在 wg=sqrt(2)，|G|=1/6 -> Kg=15.56 dB
        tf = TransferFunction([1], [1, 3, 2, 0])
        m = stability_margins(tf)
        self.assertAlmostEqual(m["phase_crossover_freq"], math.sqrt(2), places=2)
        self.assertAlmostEqual(m["gain_margin_db"], 20 * math.log10(6), places=1)

    def test_bode_magnitude_at_unity(self):
        # G = 10/(s(s+1)) 在 w=1 处 |G| = 10/sqrt(2) -> 16.99 dB, 相位 -135°
        tf = TransferFunction([10], [1, 1, 0])
        g = tf.freqresp(1.0)
        self.assertAlmostEqual(20 * math.log10(abs(g)), 20 * math.log10(10 / math.sqrt(2)), places=6)
        self.assertAlmostEqual(math.degrees(math.atan2(g.imag, g.real)), -135.0, places=6)


class TestLocus(unittest.TestCase):
    def test_breakaway(self):
        # G = 1/(s(s+1)(s+2))：dK/ds = 0 -> 3s^2+6s+2 = 0，有效解 s=-0.42265, K=0.3849
        tf = TransferFunction([1], [1, 3, 2, 0])
        pts = breakaway_points(tf)
        self.assertEqual(len(pts), 1)
        point, K = pts[0]
        self.assertAlmostEqual(point.real, -(3 - math.sqrt(3)) / 3, places=4)
        self.assertAlmostEqual(K, 0.3849, places=3)

    def test_imaginary_axis_crossing(self):
        # 同一系统的临界增益：令 s=jw 代入 s^3+3s^2+2s+K=0 -> w^2=2, K=6
        r = polynomial_roots([1, 3, 2, 6])
        imag_parts = sorted(abs(x.imag) for x in r if abs(x.imag) > 1e-6)
        self.assertAlmostEqual(imag_parts[0], math.sqrt(2), places=4)


class TestTransferFunction(unittest.TestCase):
    def test_feedback(self):
        # G = 1/(s^2+2s+5) 单位负反馈 -> 1/(s^2+2s+6)
        G = TransferFunction([1], [1, 2, 5])
        phi = G.feedback(1.0)
        self.assertEqual(phi.den, [1.0, 2.0, 6.0])

    def test_state_space(self):
        G = TransferFunction([1], [1, 2, 5])
        A, B, C, D = G.to_state_space()
        self.assertEqual(A[1], [-5.0, -2.0])
        self.assertEqual(C, [1.0, 0.0])
        self.assertEqual(D, 0.0)

    def test_system_type(self):
        self.assertEqual(TransferFunction([10], [1, 1, 0]).system_type, 1)
        self.assertEqual(TransferFunction([10], [1, 3, 2]).system_type, 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
