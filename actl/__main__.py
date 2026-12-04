"""命令行入口：``python -m actl <子命令> ...``

示例::

    python -m actl routh --den 1,3,2,0
    python -m actl step  --num 4 --den 1,2,4
    python -m actl bode  --num 10 --den 1,1,0 -o bode.svg
"""

from __future__ import annotations

import argparse
import sys

from . import TransferFunction
from .freq import stability_margins
from .plots import bode_plot, nyquist_plot, root_locus_plot, step_plot
from .response import step_response
from .routh import format_routh
from .specs import format_specs, step_specs


def _vec(text):
    """解析 "1,2,3" 形式的系数串。"""
    parts = [t for t in text.replace(" ", "").split(",") if t]
    if not parts:
        raise argparse.ArgumentTypeError("系数不能为空")
    try:
        return [float(v) for v in parts]
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"无法解析系数：{text}") from exc


def _add_tf_args(p):
    p.add_argument("--num", required=True, type=_vec, help="分子系数，降幂，如 10 或 1,2")
    p.add_argument("--den", required=True, type=_vec, help="分母系数，降幂，如 1,3,2,0")
    p.add_argument("--name", default="G", help="传递函数名称，用于图标题")


def _build(args):
    return TransferFunction(args.num, args.den, name=args.name)


def _report_margins(sys):
    """打印稳定裕度摘要。"""
    m = stability_margins(sys)
    pm = m["phase_margin_deg"]
    gm = m["gain_margin_db"]
    wc = m["crossover_freq"]
    wg = m["phase_crossover_freq"]
    print(f"  相位裕度 γ   : {pm:.3f}°" if pm is not None else "  相位裕度 γ   : —（幅值曲线不穿越 0 dB）")
    if wc is not None:
        print(f"  剪切频率 ωc  : {wc:.4g} rad/s")
    print(f"  幅值裕度 Kg   : {gm:.3f} dB" if gm is not None else "  幅值裕度 Kg   : ∞（相位不穿越 -180°）")
    if wg is not None:
        print(f"  相位穿越 ωg  : {wg:.4g} rad/s")
    if m["stable"] is not None:
        print(f"  闭环稳定性   : {'稳定' if m['stable'] else '不稳定'}")


def main(argv=None):
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    parser = argparse.ArgumentParser(
        prog="actl",
        description="自动控制原理工具箱 —— 稳定性判据 / 时域 / 频域 / 根轨迹",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_routh = sub.add_parser("routh", help="劳斯稳定判据")
    p_routh.add_argument("--den", required=True, type=_vec, help="特征多项式系数，降幂")

    p_step = sub.add_parser("step", help="单位阶跃响应与性能指标")
    _add_tf_args(p_step)
    p_step.add_argument("-o", "--out", default=None, help="导出 SVG 路径")

    p_bode = sub.add_parser("bode", help="Bode 图与稳定裕度")
    _add_tf_args(p_bode)
    p_bode.add_argument("-o", "--out", default=None, help="导出 SVG 路径")

    p_locus = sub.add_parser("locus", help="根轨迹")
    _add_tf_args(p_locus)
    p_locus.add_argument("-o", "--out", default=None, help="导出 SVG 路径")

    p_nyq = sub.add_parser("nyquist", help="Nyquist 图")
    _add_tf_args(p_nyq)
    p_nyq.add_argument("-o", "--out", default=None, help="导出 SVG 路径")

    args = parser.parse_args(argv)

    if args.command == "routh":
        print(format_routh(args.den))
        return 0

    sys_tf = _build(args)
    print(sys_tf.describe())
    print()

    if args.command == "step":
        t, y = step_response(sys_tf)
        specs = step_specs(t, y)
        print("阶跃响应性能指标")
        print(format_specs(specs))
        svg_text = step_plot(sys_tf)

    elif args.command == "bode":
        print("频率特性与稳定裕度")
        _report_margins(sys_tf)
        svg_text = bode_plot(sys_tf)

    elif args.command == "locus":
        print("根轨迹")
        svg_text = root_locus_plot(sys_tf)

    else:  # nyquist
        print("Nyquist 曲线")
        svg_text = nyquist_plot(sys_tf)

    out = args.out or f"{sys_tf.name}_{args.command}.svg"
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(svg_text)
    print(f"\n图形已保存：{out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
