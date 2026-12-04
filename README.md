# actl — 自动控制原理工具箱

用**纯 Python 标准库**实现的经典控制理论分析工具：劳斯判据、时域仿真、Bode / Nyquist 分析、根轨迹绘制。零第三方依赖，图形输出为矢量 SVG。

**[在线预览展示页 →](https://piggy-2nd.github.io/autocontrol-toolkit/)**（含四张交互图表与实现说明）

```bash
git clone <this-repo>
cd autocontrol-toolkit
python examples/demo.py        # 一条命令生成 README 里的全部图形
```

不需要 `pip install` 任何东西。

---

## 图形预览

**二阶系统阶跃响应**（$\omega_n=2,\ \zeta=0.5$，σ%、$t_p$、$t_s$ 自动标注）

![单位阶跃响应](docs/img/example_step.svg)

**Bode 图**（$G(s)=\dfrac{10}{s(s+1)}$，自动标注剪切频率 $\omega_c$ 与稳定裕度）

![Bode 图](docs/img/example_bode.svg)

**根轨迹**（$G(s)=\dfrac{1}{s(s+1)(s+2)}$，自动计算分离点 $s=-0.423$，$K=0.385$）

![根轨迹](docs/img/example_locus.svg)

**Nyquist 图**（标注临界点 $(-1, j0)$ 与负频率镜像）

![Nyquist 图](docs/img/example_nyquist.svg)

图形内嵌 `prefers-color-scheme` 媒体查询，在 GitHub 深色模式下会自动切换配色。

---

## 快速开始

### 命令行

```bash
# 劳斯判据
python -m actl routh --den 1,3,2,0

# 阶跃响应 + 性能指标
python -m actl step --num 4 --den 1,2,4

# Bode 图与稳定裕度，导出 SVG
python -m actl bode --num 10 --den 1,1,0 -o bode.svg

# 根轨迹
python -m actl locus --num 1 --den 1,3,2,0 -o locus.svg

# Nyquist
python -m actl nyquist --num 10 --den 1,1,0 -o nyquist.svg
```

系数按**降幂**输入，逗号分隔。例如 $s^3+3s^2+2s$ 写作 `1,3,2,0`。

### Python API

```python
from actl import TransferFunction
from actl.routh import routh_stability
from actl.specs import step_specs
from actl.response import step_response
from actl.freq import stability_margins
from actl.plots import bode_plot

G = TransferFunction([4], [1, 2, 4], name="G")
print(G.describe())                 # 阶次 / 零极点 / 直流增益 / 型别

# 稳定性
routh_stability([1, 3, 2, 0])       # -> {'stable': False, 'n_rhp': 1, ...}

# 时域
t, y = step_response(G)
step_specs(t, y)                    # -> 超调量 / 峰值时间 / 调节时间 ...

# 频域
stability_margins(TransferFunction([10], [1, 1, 0]))
# -> phase_margin_deg=17.96, crossover_freq=3.084 ...

# 出图
open("bode.svg", "w", encoding="utf-8").write(bode_plot(G))
```

---

## 实现说明

不调用 `python-control` 或 `matplotlib`，每个算法都从数学定义写起。

| 功能 | 方法 | 关键处理 |
|---|---|---|
| 多项式求根 | Durand-Kerner 迭代 | 所有根同时收敛，无需初值猜测；重根处用微扰避免分母归零 |
| 劳斯判据 | 列表法 + 符号变化计数 | 完整处理两种退化：首列为零（`ε` 替代）、整行为零（辅助多项式求导替换） |
| 时域响应 | 可控标准形 + 四阶龙格-库塔 | 局部截断误差 $O(h^5)$，2000 步即可对齐解析解四位有效数字 |
| 性能指标 | 曲线特征点提取 | 峰值时间用三点抛物线插值，把精度从 $O(h)$ 提到 $O(h^2)$ |
| 稳定裕度 | 对数频率轴插值求穿越点 | 幅值穿越用 dB 符号变化定位，相位穿越用连续相位（unwrapped）判定 |
| 根轨迹 | 逐增益求根 + 最近距离分支配对 | 穷举 $K$ 而非按相角条件作图，得到的是精确轨迹 |
| SVG 渲染 | 自写坐标变换与刻度生成 | 线性/对数双刻度，支持零极点符号、图例、误差带 |

### 一个踩过的坑

根轨迹最初把上一步的根作为下一步迭代初值（continuation），速度很快，但在**分离点**附近两个根几乎重合，Durand-Kerner 的分母趋零会把迭代值甩到远处，之后所有增益都收敛到错误的根上——轨迹图上表现为复数分支整段消失。

改为每点独立求根、再用最近距离配对维持分支连续后，结果才与解析解一致。这个取舍记录在 `actl/locus.py` 的模块说明里。

---

## 与教材章节的对应

按胡寿松《自动控制原理》（第六版）的组织：

| 模块 | 对应内容 |
|---|---|
| `actl/routh.py` | 第 3 章 3.5 节 线性系统的稳定性分析 |
| `actl/response.py`、`actl/specs.py` | 第 3 章 3.3 节 二阶系统时域性能指标 |
| `actl/locus.py` | 第 4 章 根轨迹法（含分离点计算） |
| `actl/freq.py` | 第 5 章 5.3 频率域稳定判据、5.4 稳定裕度 |

---

## 目录结构

```
autocontrol-toolkit/
├── actl/
│   ├── poly.py       多项式运算（求值 / 卷积 / 带余除法 / 求导）
│   ├── roots.py      Durand-Kerner 求根
│   ├── tf.py         传递函数模型、闭环、状态空间实现
│   ├── routh.py      劳斯判据（含退化情形）
│   ├── response.py   阶跃响应（RK4）
│   ├── specs.py      性能指标提取
│   ├── freq.py       Bode / Nyquist 数据、稳定裕度
│   ├── locus.py      根轨迹、分离点
│   ├── svg.py        SVG 绘图后端
│   ├── plots.py      四种图的组装
│   └── __main__.py   命令行入口
├── examples/demo.py  生成全部示例图
├── tests/test_core.py 单元测试（以解析解为基准）
└── docs/img/         示例图形
```

---

## 测试

```bash
python -m unittest discover -s tests -v
```

26 项测试，断言值全部来自**解析解**而非实现自身的输出，例如：

- 二阶系统超调量 $\sigma\% = e^{-\pi\zeta/\sqrt{1-\zeta^2}}$，$\zeta=0.5$ 时 16.303%
- 峰值时间 $t_p = \pi/(\omega_n\sqrt{1-\zeta^2}) = 1.8138$ s
- 一阶系统 10%–90% 上升时间 $= \ln 9 = 2.1972$ s
- $G=\frac{10}{s(s+1)}$ 的剪切频率满足 $\omega_c^4+\omega_c^2-100=0$，即 $\omega_c=3.0842$
- $G=\frac{1}{s(s+1)(s+2)}$ 的分离点满足 $3s^2+6s+2=0$，有效解 $s=-0.4226$，$K=0.3849$

```
Ran 26 tests in 0.084s
OK
```

---

## 环境要求

- Python 3.8 及以上（开发环境为 3.13）
- 无第三方依赖
- 图形为标准 SVG 1.1，浏览器、Inkscape、GitHub README 均可直接显示

## 许可证

MIT License，见 [LICENSE](LICENSE)。
