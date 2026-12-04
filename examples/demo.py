"""生成 README 中展示的全部图形。

运行::

    python examples/demo.py

会在 ``docs/img/`` 下重新生成四张 SVG。之所以把示例独立成脚本而不是
预先提交二进制图片，是为了让人能一条命令验证图形确实由代码算出。
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from actl import TransferFunction
from actl.freq import stability_margins
from actl.locus import breakaway_points
from actl.plots import bode_plot, nyquist_plot, root_locus_plot, step_plot
from actl.response import step_response
from actl.routh import routh_stability
from actl.specs import format_specs, step_specs

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "docs", "img")


def save(name, svg):
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, name)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(svg)
    print(f"  [图] {path}  ({len(svg)} bytes)")


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    # ---- 1. 二阶系统阶跃响应 ----
    print("\n[1] 二阶系统 G(s) = 4/(s^2+2s+4)，omega_n=2, zeta=0.5")
    g2 = TransferFunction([4], [1, 2, 4], name="G")
    t, y = step_response(g2)
    specs = step_specs(t, y)
    print(format_specs(specs))
    save("example_step.svg", step_plot(g2))

    # ---- 2. 一型系统的 Bode 图 ----
    print("\n[2] 一型系统 G(s) = 10/(s(s+1))")
    g1 = TransferFunction([10], [1, 1, 0], name="G")
    m = stability_margins(g1)
    print(f"  剪切频率 wc = {m['crossover_freq']:.4f} rad/s")
    print(f"  相位裕度 γ = {m['phase_margin_deg']:.2f}°")
    gm = m["gain_margin_db"]
    print(f"  幅值裕度 Kg = {'∞（相位不穿越 -180°）' if gm is None else f'{gm:.2f} dB'}")
    save("example_bode.svg", bode_plot(g1))

    # ---- 3. 三阶系统根轨迹 ----
    print("\n[3] 三阶系统 G(s) = 1/(s(s+1)(s+2)) 的根轨迹")
    g3 = TransferFunction([1], [1, 3, 2, 0], name="G")
    for p, K in breakaway_points(g3):
        print(f"  分离点 s = {p.real:.4f}, 对应增益 K = {K:.4f}")
    info = routh_stability([1, 3, 2, 6])
    print(f"  取 K=6 时劳斯判据：{info['n_rhp']} 个右半平面根（临界稳定，根在 +-j*sqrt(2)）")
    save("example_locus.svg", root_locus_plot(g3))

    # ---- 4. Nyquist 图 ----
    print("\n[4] 同一系统的 Nyquist 图")
    save("example_nyquist.svg", nyquist_plot(g1))

    print("\n完成。所有图形由纯 Python 计算并渲染，无第三方依赖。")


if __name__ == "__main__":
    main()
