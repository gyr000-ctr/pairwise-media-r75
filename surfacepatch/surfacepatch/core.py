"""有理 Bezier 曲面片（NURBS 权重支持，仅标准库）。

支持任意 ``n x m`` 张量积控制网（次数分别为 ``n-1`` / ``m-1``），
控制点为 3D；也接受 4D 齐次控制点 ``(x, y, z, w)``。
权重可由构造参数 ``weights`` 显式给出；所有权重为 1 时退化为
普通（非有理）Bezier 曲面，按多项式路径求值。

所有数值方法只使用 Python 标准库（``math``）。
"""

import math

__all__ = [
    "SurfacePatch",
    "SurfacePatchError",
    "ControlNetError",
    "WeightError",
]

_EPS = 1.0e-15
_MISSING = object()


class SurfacePatchError(ValueError):
    """曲面片相关错误的基类（本身是 ValueError）。"""


class ControlNetError(SurfacePatchError):
    """非法控制网：形状/维度/数值不合法。"""


class WeightError(SurfacePatchError):
    """非法权重：非有限值、非正数或形状不匹配。"""


def _is_real(x):
    # bool 是 int 的子类：允许 True/False 作为数值（会转为 1.0/0.0）
    return isinstance(x, (int, float))


def _finite(x):
    return not (math.isnan(x) or math.isinf(x))


def _dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross3(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _sub3(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _scale3(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def _norm3(a):
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def _normalize(a):
    n = _norm3(a)
    return (a[0] / n, a[1] / n, a[2] / n)


def _bernstein(t, p):
    """Bernstein 基函数的值、一阶、二阶导（p 次）。"""
    u = 1.0 - t
    b = [0.0] * (p + 1)
    d = [0.0] * (p + 1)
    dd = [0.0] * (p + 1)
    b[0] = 1.0
    for k in range(1, p + 1):
        prev = 0.0
        prev_d = 0.0
        prev_dd = 0.0
        for j in range(k):
            bj = b[j]
            dj = d[j]
            d2j = dd[j]
            b[j] = u * bj + t * prev
            d[j] = u * dj + t * prev_d + prev - bj
            dd[j] = u * d2j + t * prev_dd + 2.0 * (prev_d - dj)
            prev = bj
            prev_d = dj
            prev_dd = d2j
        b[k] = t * prev
        d[k] = t * prev_d + prev
        dd[k] = t * prev_dd + 2.0 * prev_d
    return b, d, dd


class SurfacePatch:
    """有理 Bezier 曲面片。

    参数
    ----
    ctrl: 二维序列（行沿 u、列沿 v），元素为长度 3 的点 ``(x, y, z)``
        或长度 4 的齐次点 ``(x, y, z, w)``（``w > 0``）。
    weights: 可选，与控制网同形的二维权重序列（或长度为 ``n*m`` 的
        一维序列）。所有权重必须为正有限数。不能与 4D 控制点同时给出。
    """

    def __init__(self, ctrl, weights=None):
        self._init_ctrl(ctrl)
        self._init_weights(weights)
        self._uniform = all(w == 1.0 for row in self._w for w in row)

    # ------------------------------------------------------------------ 构造
    def _init_ctrl(self, ctrl):
        if not isinstance(ctrl, (list, tuple)) or len(ctrl) < 2:
            raise ControlNetError(
                "控制网必须是至少 2 行的二维序列（u、v 方向次数 >= 1）"
            )
        m = None
        for row in ctrl:
            if not isinstance(row, (list, tuple)) or len(row) < 2:
                raise ControlNetError("控制网的每一行必须是至少 2 个控制点的序列")
            if m is None:
                m = len(row)
            elif len(row) != m:
                raise ControlNetError("控制网各行长度必须一致（矩形张量积网格）")

        n = len(ctrl)
        dim = None
        points = []
        for i, row in enumerate(ctrl):
            prow = []
            for j, pt in enumerate(row):
                if not isinstance(pt, (list, tuple)):
                    raise ControlNetError(
                        "控制点必须是长度 3（或 4）的序列，位置 (%d, %d)" % (i, j)
                    )
                if dim is None:
                    if len(pt) not in (3, 4):
                        raise ControlNetError("控制点必须是 3D 点或 4D 齐次点")
                    dim = len(pt)
                elif len(pt) != dim:
                    raise ControlNetError("所有控制点的维度必须一致")
                vals = []
                for k, x in enumerate(pt):
                    if not _is_real(x):
                        raise ControlNetError(
                            "控制点坐标必须为数值，位置 (%d, %d, %d)" % (i, j, k)
                        )
                    xf = float(x)
                    if not _finite(xf):
                        raise ControlNetError(
                            "控制点坐标必须有限，位置 (%d, %d, %d)" % (i, j, k)
                        )
                    vals.append(xf)
                if dim == 4 and vals[3] <= 0.0:
                    raise WeightError(
                        "齐次控制点的权重必须为正数，位置 (%d, %d)" % (i, j)
                    )
                prow.append(vals)
            points.append(prow)

        self._n = n
        self._m = m
        self._dim = dim
        self._P = [[(p[0], p[1], p[2]) for p in row] for row in points]
        self._hw = (
            [[p[3] for p in row] for row in points] if dim == 4 else None
        )

    def _init_weights(self, weights):
        n, m = self._n, self._m
        if weights is None:
            if self._hw is not None:
                self._w = [row[:] for row in self._hw]
            else:
                self._w = [[1.0] * m for _ in range(n)]
            return

        if self._hw is not None:
            raise WeightError("不能同时给出 4D 齐次控制点与显式权重")

        if isinstance(weights, (list, tuple)) and len(weights) == n * m and not (
            weights and isinstance(weights[0], (list, tuple))
        ):
            flat = list(weights)
            weights = [flat[i * m:(i + 1) * m] for i in range(n)]

        if not isinstance(weights, (list, tuple)) or len(weights) != n:
            raise WeightError("权重必须与控制网同形（%d 行）" % n)
        wmat = []
        for i, row in enumerate(weights):
            if not isinstance(row, (list, tuple)) or len(row) != m:
                raise WeightError("权重各行长度必须与控制网一致（%d 列）" % m)
            wrow = []
            for j, x in enumerate(row):
                if not _is_real(x):
                    raise WeightError(
                        "权重必须为数值，位置 (%d, %d)" % (i, j)
                    )
                wf = float(x)
                if math.isnan(wf) or math.isinf(wf) or wf <= 0.0:
                    raise WeightError(
                        "权重必须为正有限数，位置 (%d, %d)" % (i, j)
                    )
                wrow.append(wf)
            wmat.append(wrow)
        self._w = wmat

    # ------------------------------------------------------------- 参数处理
    @staticmethod
    def _uv(u, v):
        if not _is_real(u) or not _is_real(v):
            raise TypeError("u、v 必须为数值")
        if math.isnan(u) or math.isnan(v) or math.isinf(u) or math.isinf(v):
            raise ValueError("u、v 必须为有限数（NaN/Inf 不合法）")
        if u < 0.0:
            u = 0.0
        elif u > 1.0:
            u = 1.0
        if v < 0.0:
            v = 0.0
        elif v > 1.0:
            v = 1.0
        return u, v

    # ------------------------------------------------------------- 内部求值
    def _point(self, u, v):
        """仅点（热路径，紧凑循环）。"""
        n, m = self._n, self._m
        P, W = self._P, self._w
        bu, _, _ = _bernstein(u, n - 1)
        bv, _, _ = _bernstein(v, m - 1)
        if self._uniform:
            sx = sy = sz = 0.0
            for i in range(n):
                bi = bu[i]
                row = P[i]
                for j in range(m):
                    c = bi * bv[j]
                    p = row[j]
                    sx += c * p[0]
                    sy += c * p[1]
                    sz += c * p[2]
            return (sx, sy, sz)
        sx = sy = sz = sw = 0.0
        for i in range(n):
            bi = bu[i]
            row = P[i]
            wrow = W[i]
            for j in range(m):
                c = bi * bv[j]
                p = row[j]
                w = wrow[j]
                cw = c * w
                sw += cw
                sx += cw * p[0]
                sy += cw * p[1]
                sz += cw * p[2]
        inv = 1.0 / sw
        return (sx * inv, sy * inv, sz * inv)

    def _frame(self, u, v):
        """点 + 一/二阶偏导（齐次坐标张量积）。"""
        n, m = self._n, self._m
        bu, du, ddu = _bernstein(u, n - 1)
        bv, dv, ddv = _bernstein(v, m - 1)

        if self._uniform:
            # 多项式路径：w(u,v) = 1，其导数全为 0
            S = self._accumulate(bu, du, ddu, bv, dv, ddv, weighted=False)
            r = (S[0][0], S[0][1], S[0][2])
            ru = (S[1][0], S[1][1], S[1][2])
            ruu = (S[2][0], S[2][1], S[2][2])
            rv = (S[3][0], S[3][1], S[3][2])
            rvv = (S[4][0], S[4][1], S[4][2])
            ruv = (S[5][0], S[5][1], S[5][2])
            return r, ru, ruu, rv, rvv, ruv

        # 权重函数 w(u,v) 的值与导数
        w = wu = wv = wuu = wuv = wvv = 0.0
        for i in range(n):
            b0, b1, b2 = bu[i], du[i], ddu[i]
            for j in range(m):
                c0, c1, c2 = bv[j], dv[j], ddv[j]
                k = self._w[i][j]
                w += b0 * c0 * k
                wu += b1 * c0 * k
                wuu += b2 * c0 * k
                wv += b0 * c1 * k
                wvv += b0 * c2 * k
                wuv += b1 * c1 * k

        S = self._accumulate(bu, du, ddu, bv, dv, ddv, weighted=True)
        return self._reconstruct(S, w, wu, wv, wuu, wuv, wvv)

    def _accumulate(self, bu, du, ddu, bv, dv, ddv, weighted):
        """齐次（或普通）加权求和，按 9 种导数组合 × 3 分量。"""
        n, m = self._n, self._m
        P, W = self._P, self._w
        # 索引: 0 S    1 Su   2 Suu   3 Sv   4 Svv   5 Suv
        S = [[0.0] * 3 for _ in range(6)]
        for i in range(n):
            b0, b1, b2 = bu[i], du[i], ddu[i]
            prow = P[i]
            wrow = W[i]
            for j in range(m):
                c0, c1, c2 = bv[j], dv[j], ddv[j]
                p = prow[j]
                k = wrow[j] if weighted else 1.0
                f00 = b0 * c0 * k
                f10 = b1 * c0 * k
                f20 = b2 * c0 * k
                f01 = b0 * c1 * k
                f02 = b0 * c2 * k
                f11 = b1 * c1 * k
                for c in range(3):
                    x = p[c]
                    S[0][c] += f00 * x
                    S[1][c] += f10 * x
                    S[2][c] += f20 * x
                    S[3][c] += f01 * x
                    S[4][c] += f02 * x
                    S[5][c] += f11 * x
        return S

    @staticmethod
    def _reconstruct(S, w, wu, wv, wuu, wuv, wvv):
        """由齐次映射 H(u,v)=w*r 还原有理曲面点与偏导。"""
        inv = 1.0 / w

        def vec(idx):
            return (S[idx][0], S[idx][1], S[idx][2])

        r = _scale3(vec(0), inv)

        # r_u = (H_u - w_u r) / w
        ru = _scale3(_sub3(vec(1), _scale3(r, wu)), inv)
        rv = _scale3(_sub3(vec(3), _scale3(r, wv)), inv)

        # r_uu = (H_uu - 2 w_u r_u - w_uu r) / w
        ruu = _scale3(
            _sub3(
                _sub3(vec(2), _scale3(ru, 2.0 * wu)),
                _scale3(r, wuu),
            ),
            inv,
        )
        rvv = _scale3(
            _sub3(
                _sub3(vec(4), _scale3(rv, 2.0 * wv)),
                _scale3(r, wvv),
            ),
            inv,
        )
        # r_uv = (H_uv - w_u r_v - w_v r_u - w_uv r) / w
        ruv = _scale3(
            _sub3(
                _sub3(
                    _sub3(vec(5), _scale3(rv, wu)),
                    _scale3(ru, wv),
                ),
                _scale3(r, wuv),
            ),
            inv,
        )
        return r, ru, ruu, rv, rvv, ruv

    # ------------------------------------------------------------- 极限法线
    def _sample_normal(self, uu, vv):
        """在 (uu,vv) 处取解析法线；退化则返回 None。"""
        _r, ru, _ruu, rv, _rvv, _ruv = self._frame(uu, vv)
        cr = _cross3(ru, rv)
        nl = _norm3(cr)
        scale = _norm3(ru) * _norm3(rv)
        if nl > 0.0 and scale > 0.0 and nl / scale > 1.0e-10:
            return _scale3(cr, 1.0 / nl)
        return None

    @staticmethod
    def _step(u, v, du, dv, h):
        """沿方向走 h：域外只钳制（不反射，避免落到退化轨迹上）。"""
        uu = u + du * h
        vv = v + dv * h
        return min(max(uu, 0.0), 1.0), min(max(vv, 0.0), 1.0)

    def _limit_normal(self, u, v):
        """退化点（偏导平行/为零）的极限曲面法线。

        对 8 个参数方向分别做两点 Richardson（法线在正则点处光滑，
        截断误差 O(h²)），再对方向取平均；边界/角点的朝外方向经
        钳制后会落到退化轨迹上，此时保留较小 h 的内侧采样。
        """
        dirs = [
            (math.cos(math.pi * (k + 0.5) / 4.0),
             math.sin(math.pi * (k + 0.5) / 4.0))
            for k in range(8)
        ]
        for h0 in (1.0e-3, 1.0e-2, 2.5e-2):
            acc = [0.0, 0.0, 0.0]
            cnt = 0
            for du, dv in dirs:
                uc, vc = self._step(u, v, du, dv, h0)
                uf, vf = self._step(u, v, du, dv, h0 * 0.5)
                nc = self._sample_normal(uc, vc)
                nf = self._sample_normal(uf, vf)
                n = None
                if nc is not None and nf is not None:
                    # 同向 Richardson：(4 n_fine - n_coarse) / 3
                    est = (
                        (4.0 * nf[0] - nc[0]) / 3.0,
                        (4.0 * nf[1] - nc[1]) / 3.0,
                        (4.0 * nf[2] - nc[2]) / 3.0,
                    )
                    if _norm3(est) > _EPS:
                        n = est
                if n is None:
                    n = nf if nf is not None else nc
                if n is not None and _norm3(n) > _EPS:
                    nl = _norm3(n)
                    acc[0] += n[0] / nl
                    acc[1] += n[1] / nl
                    acc[2] += n[2] / nl
                    cnt += 1
            if cnt:
                return _normalize((acc[0] / cnt, acc[1] / cnt, acc[2] / cnt))
        # 完全退化（整张面片退化为点/线）：不报错，返回约定法线
        return (0.0, 0.0, 1.0)

    def _limit_curvature(self, u, v):
        """参数化退化处的极限 Gauss/平均曲率。

        沿 8 个参数方向分别两点 Richardson（截断误差 O(h²)），
        再对方向取平均；域外方向钳制到边界，落到退化轨迹的采样
        会被自动跳过。
        """
        dirs = [
            (math.cos(math.pi * (k + 0.5) / 4.0),
             math.sin(math.pi * (k + 0.5) / 4.0))
            for k in range(8)
        ]
        for h0 in (1.0e-3, 1.0e-2, 2.5e-2):
            kg_acc = kh_acc = 0.0
            cnt = 0
            for du, dv in dirs:
                uc, vc = self._step(u, v, du, dv, h0)
                uf, vf = self._step(u, v, du, dv, h0 * 0.5)
                kc, hc = self._curvature_at(uc, vc)
                kf, hf = self._curvature_at(uf, vf)
                if math.isnan(kf) or math.isnan(hf):
                    continue
                if not (math.isnan(kc) or math.isnan(hc)):
                    kg_acc += (4.0 * kf - kc) / 3.0
                    kh_acc += (4.0 * hf - hc) / 3.0
                else:
                    kg_acc += kf
                    kh_acc += hf
                cnt += 1
            if cnt:
                return kg_acc / cnt, kh_acc / cnt
        return 0.0, 0.0

    def _curvature_at(self, u, v):
        r, ru, ruu, rv, rvv, ruv = self._frame(u, v)
        ncr = _cross3(ru, rv)
        E = _dot3(ru, ru)
        F = _dot3(ru, rv)
        G = _dot3(rv, rv)
        g = E * G - F * F
        nl = _norm3(ncr)
        if g <= _EPS * max(E * G, 1.0) or nl <= _EPS:
            return float("nan"), float("nan")
        n = _scale3(ncr, 1.0 / nl)
        e = _dot3(ruu, n)
        f = _dot3(ruv, n)
        gp = _dot3(rvv, n)
        kg = (e * gp - f * f) / g
        kh = 0.5 * (e * G - 2.0 * f * F + gp * E) / g
        return kg, kh

    # ----------------------------------------------------------------- 公开 API
    def eval(self, u, v=_MISSING):
        """曲面上的点，返回 3 元组；域外参数钳制到 [0, 1]。"""
        if v is _MISSING:
            raise ValueError("eval 需要两个参数 u、v")
        u, v = self._uv(u, v)
        return self._point(u, v)

    def normal(self, u, v=_MISSING):
        """单位法线（r_u × r_v 归一化）；退化点返回极限法线。"""
        if v is _MISSING:
            raise ValueError("normal 需要两个参数 u、v")
        u, v = self._uv(u, v)
        r, ru, _ruu, rv, _rvv, _ruv = self._frame(u, v)
        cr = _cross3(ru, rv)
        nl = _norm3(cr)
        scale = _norm3(ru) * _norm3(rv)
        if nl > 0.0 and scale > 0.0 and nl / scale > 1.0e-12:
            return (cr[0] / nl, cr[1] / nl, cr[2] / nl)
        return self._limit_normal(u, v)

    def derivatives(self, u, v=_MISSING):
        """返回点与一/二阶偏导的字典。"""
        if v is _MISSING:
            raise ValueError("derivatives 需要两个参数 u、v")
        u, v = self._uv(u, v)
        r, ru, ruu, rv, rvv, ruv = self._frame(u, v)
        return {
            "point": r,
            "ru": ru,
            "rv": rv,
            "ruu": ruu,
            "ruv": ruv,
            "rvv": rvv,
        }

    # 简短别名
    def frame(self, u, v):
        """``derivatives`` 的别名。"""
        return self.derivatives(u, v)

    def curvature(self, u, v=_MISSING):
        """返回 ``(Gauss 曲率 K, 平均曲率 H)``。

        约定：法线取 r_u × r_v，H = (eG - 2fF + gE) / (2(EG - F²))。
        """
        if v is _MISSING:
            raise ValueError("curvature 需要两个参数 u、v")
        u, v = self._uv(u, v)
        kg, kh = self._curvature_at(u, v)
        if math.isnan(kg) or math.isnan(kh):
            kg, kh = self._limit_curvature(u, v)
        return kg, kh

    def gauss_curvature(self, u, v):
        """Gauss（高斯）曲率 K。"""
        return self.curvature(u, v)[0]

    def mean_curvature(self, u, v):
        """平均曲率 H。"""
        return self.curvature(u, v)[1]

    @staticmethod
    def _edge_index(edge):
        alias = {
            0: 0,
            1: 1,
            2: 2,
            3: 3,
            "u0": 0,
            "u1": 1,
            "v0": 2,
            "v1": 3,
            "umin": 0,
            "umax": 1,
            "vmin": 2,
            "vmax": 3,
        }
        if edge not in alias:
            raise ValueError("edge 必须为 0..3 或 'u0'/'u1'/'v0'/'v1'")
        return alias[edge]

    def boundary(self, edge):
        """四条边界曲线之一的控制多边形（投影 3D 控制点）。

        edge: 0='u0'、1='u1'、2='v0'、3='v1'，也接受字符串别名。
        有理曲面的配套权重见 :meth:`boundary_weights`，
        边界点求值见 :meth:`boundary_curve`。
        """
        e = self._edge_index(edge)
        n, m = self._n, self._m
        if e == 0:
            return [self._P[0][j] for j in range(m)]
        if e == 1:
            return [self._P[n - 1][j] for j in range(m)]
        if e == 2:
            return [self._P[i][0] for i in range(n)]
        return [self._P[i][m - 1] for i in range(n)]

    def boundary_weights(self, edge):
        """返回指定边界控制点对应的权重列表。"""
        e = self._edge_index(edge)
        n, m = self._n, self._m
        if e == 0:
            return [self._w[0][j] for j in range(m)]
        if e == 1:
            return [self._w[n - 1][j] for j in range(m)]
        if e == 2:
            return [self._w[i][0] for i in range(n)]
        return [self._w[i][m - 1] for i in range(n)]

    def boundary_curve(self, edge, t):
        """边界曲线在参数 ``t`` 处的点（有理 de Casteljau，独立求值路径）。"""
        e = self._edge_index(edge)
        pts = self.boundary(e)
        wts = self.boundary_weights(e)
        t, _ = self._uv(t, 0.0)
        hp = [(p[0] * w, p[1] * w, p[2] * w, w) for p, w in zip(pts, wts)]
        while len(hp) > 1:
            hp = [
                (
                    (1.0 - t) * a[0] + t * b[0],
                    (1.0 - t) * a[1] + t * b[1],
                    (1.0 - t) * a[2] + t * b[2],
                    (1.0 - t) * a[3] + t * b[3],
                )
                for a, b in zip(hp, hp[1:])
            ]
        x, y, z, w = hp[0]
        return (x / w, y / w, z / w)
