"""曲线弧长重参数化（仅标准库）。

曲线模型：通过给定控制点的均匀 Catmull-Rom 样条（端点重复），
参数 t ∈ [0, 1]，相邻控制点之间为一段。

弧长通过对速度 |r'(t)| 做数值积分得到：每段样条内部被划分为若干
积分区间，区间边界与样条段对齐（被积函数在区间内解析），每个区间
上使用 Simpson 求积。积分步数由 ``steps`` 配置，步数越多误差越小
（误差 ~ O(h^4)，在浮点噪声之上随步数单调下降）。

错误约定（可区分）：
- TypeError：参数类型错误（如 points 不是序列、t 不是实数）。
- ValueError：参数取值非法（如点太少、坐标非有限、相邻点重复、
  t 越界或 NaN、steps 太小）。
"""

import math
from bisect import bisect_right

__all__ = ["CurveReparam"]

_REAL = (int, float)


def _check_real(value, name):
    """返回 float(value)；类型错误抛 TypeError。"""
    if isinstance(value, bool) or not isinstance(value, _REAL):
        raise TypeError("%s 必须为实数，得到 %r" % (name, type(value).__name__))
    return float(value)


class CurveReparam:
    """对二维控制点折线构造光滑曲线并做弧长重参数化。

    points: 至少 2 个二维点（可迭代的 (x, y)），坐标须为有限实数，
            相邻点不得重合。
    steps:  数值积分区间数（>=2 的整数），越大弧长越精确。
    """

    def __init__(self, points, steps=512):
        if isinstance(steps, bool) or not isinstance(steps, int):
            raise TypeError("steps 必须为整数，得到 %r" % type(steps).__name__)
        if steps < 2:
            raise ValueError("steps 必须 >= 2，得到 %r" % steps)
        self.steps = steps

        pts = self._validate_points(points)
        self._pts = pts
        n_seg = len(pts) - 1
        self._n_seg = n_seg

        # 每段的导数系数：dr/dt = A + B*u + C*u^2，u ∈ [0, 1]
        self._deriv = []
        # 每段的位置系数：r(u) = P1 + PA*u + PB*u^2 + PC*u^3
        self._pos = []
        m = len(pts)
        for i in range(n_seg):
            p0 = pts[i - 1] if i > 0 else pts[0]
            p1 = pts[i]
            p2 = pts[i + 1]
            p3 = pts[i + 2] if i + 2 < m else pts[m - 1]
            ax = 0.5 * (p2[0] - p0[0])
            ay = 0.5 * (p2[1] - p0[1])
            bx = 0.5 * (2.0 * p0[0] - 5.0 * p1[0] + 4.0 * p2[0] - p3[0])
            by = 0.5 * (2.0 * p0[1] - 5.0 * p1[1] + 4.0 * p2[1] - p3[1])
            cx = 0.5 * (-p0[0] + 3.0 * p1[0] - 3.0 * p2[0] + p3[0])
            cy = 0.5 * (-p0[1] + 3.0 * p1[1] - 3.0 * p2[1] + p3[1])
            # r(u) = p1 + a u + b u^2 + c u^3
            self._pos.append((p1[0], p1[1], ax, ay, bx, by, cx, cy))
            # dr/dt = n_seg * (a + 2b u + 3c u^2)
            self._deriv.append(
                (n_seg * ax, n_seg * ay,
                 2.0 * n_seg * bx, 2.0 * n_seg * by,
                 3.0 * n_seg * cx, 3.0 * n_seg * cy)
            )

        # 每段样条的积分区间数：区间边界与样条段对齐，保证被积函数
        # 在每个积分区间内解析，从而误差随步数稳定（单调）下降。
        m = max(1, int(round(steps / n_seg)))
        self._panels_per_seg = m
        panels = n_seg * m
        self._panels = panels
        # 区间边界处的速度采样（相邻区间共享）
        bounds = [self._speed(k / panels) for k in range(panels + 1)]
        self._speed_at_bounds = bounds
        # 累积弧长表：table[k] = [0, k/panels] 上的弧长（逐区间 Simpson）
        table = [0.0] * (panels + 1)
        acc = 0.0
        for k in range(panels):
            a = k / panels
            b = (k + 1) / panels
            acc += (b - a) / 6.0 * (
                bounds[k] + 4.0 * self._speed(0.5 * (a + b)) + bounds[k + 1]
            )
            table[k + 1] = acc
        self._table = table
        self._total = acc
        if not (acc > 0.0) or not math.isfinite(acc):
            raise ValueError("曲线总长为零或非有限，曲线退化")

    # ------------------------------------------------------------------
    # 校验
    # ------------------------------------------------------------------
    @staticmethod
    def _validate_points(points):
        if isinstance(points, (str, bytes)) or not hasattr(points, "__iter__"):
            raise TypeError("points 必须为二维点序列")
        pts = []
        for p in points:
            if isinstance(p, (str, bytes)) or not hasattr(p, "__iter__"):
                raise TypeError("每个点必须为 (x, y) 序列，得到 %r" % (p,))
            coords = list(p)
            if len(coords) != 2:
                raise ValueError("每个点必须恰好有 2 个坐标，得到 %d 个" % len(coords))
            x = _check_real(coords[0], "点坐标")
            y = _check_real(coords[1], "点坐标")
            if not (math.isfinite(x) and math.isfinite(y)):
                raise ValueError("点坐标必须为有限实数，得到 (%r, %r)" % (x, y))
            pts.append((x, y))
        if len(pts) < 2:
            raise ValueError("至少需要 2 个点，得到 %d 个" % len(pts))
        for i in range(len(pts) - 1):
            if pts[i] == pts[i + 1]:
                raise ValueError("相邻控制点重复（第 %d 与 %d 个），曲线退化" % (i, i + 1))
        return pts

    def _check_t(self, t):
        t = _check_real(t, "参数 t")
        if math.isnan(t) or math.isinf(t):
            raise ValueError("参数 t 必须为有限实数，得到 %r" % t)
        if t < 0.0 or t > 1.0:
            raise ValueError("参数 t 必须在 [0, 1] 内，得到 %r" % t)
        return t

    # ------------------------------------------------------------------
    # 样条求值
    # ------------------------------------------------------------------
    def _locate(self, t):
        """返回 (段号, 段内参数 u)。"""
        n_seg = self._n_seg
        x = t * n_seg
        seg = int(x)
        if seg >= n_seg:
            seg = n_seg - 1
            return seg, 1.0
        return seg, x - seg

    def _speed(self, t):
        seg, u = self._locate(t)
        ax, ay, bx, by, cx, cy = self._deriv[seg]
        dx = ax + u * (bx + u * cx)
        dy = ay + u * (by + u * cy)
        return math.hypot(dx, dy)

    def _simpson(self, a, b, fa=None):
        """速度在 [a, b] 上的 Simpson 积分；fa 为 speed(a)（可选）。"""
        if fa is None:
            fa = self._speed(a)
        return (b - a) / 6.0 * (
            fa + 4.0 * self._speed(0.5 * (a + b)) + self._speed(b)
        )

    # ------------------------------------------------------------------
    # 公共 API
    # ------------------------------------------------------------------
    def total_length(self):
        """曲线总弧长（float）。"""
        return self._total

    def arc_length(self, t):
        """参数 t ∈ [0, 1] 处对应的累计弧长（float）。"""
        t = self._check_t(t)
        return self._arc_length_unchecked(t)

    def _arc_length_unchecked(self, t):
        if t <= 0.0:
            return 0.0
        if t >= 1.0:
            return self._total
        panels = self._panels
        x = t * panels
        k = int(x)
        if k >= panels:
            k = panels - 1
        t0 = k / panels
        return self._table[k] + self._simpson(t0, t, fa=self._speed_at_bounds[k])

    def param(self, s):
        """弧长 s 对应的参数 t ∈ [0, 1]（float），为 arc_length 的逆映射。"""
        s = _check_real(s, "弧长 s")
        total = self._total
        if math.isnan(s) or math.isinf(s):
            raise ValueError("弧长 s 必须为有限实数，得到 %r" % s)
        if s < 0.0 or s > total:
            raise ValueError("弧长 s 必须在 [0, %r] 内，得到 %r" % (total, s))
        if s <= 0.0:
            return 0.0
        if s >= total:
            return 1.0

        table = self._table
        panels = self._panels
        k = bisect_right(table, s) - 1
        if k < 0:
            k = 0
        elif k >= panels:
            k = panels - 1
        lo = k / panels
        hi = (k + 1) / panels

        # safeguarded Newton：在 [lo, hi] 内解 arc_length(t) = s
        sp0 = self._speed(0.5 * (lo + hi))
        t = lo + (s - table[k]) / max(sp0, 1e-300)
        if t <= lo or t >= hi:
            t = 0.5 * (lo + hi)
        for _ in range(60):
            ft = self._arc_length_unchecked(t) - s
            if ft <= 0.0:
                lo = t if lo < t else lo
            else:
                hi = t if hi > t else hi
            sp = self._speed(t)
            if sp > 1e-300:
                tn = t - ft / sp
            else:
                tn = 0.5 * (lo + hi)
            if tn <= lo or tn >= hi:
                tn = 0.5 * (lo + hi)
            t = tn
            if hi - lo <= 1e-15:
                break
        return t

    def point(self, t):
        """参数 t ∈ [0, 1] 处的曲线点，返回 (x, y) 元组。"""
        t = self._check_t(t)
        seg, u = self._locate(t)
        px, py, ax, ay, bx, by, cx, cy = self._pos[seg]
        x = px + u * (ax + u * (bx + u * cx))
        y = py + u * (ay + u * (by + u * cy))
        return (x, y)
