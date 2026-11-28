"""shadowmapcache 核心实现（仅标准库）。

阴影贴图缓存 + 脏区重渲染：

- 脏区并集覆盖所有变化光源的影响区域（漏渲染为 0）。
- 缓存命中时不重复渲染（渲染次数单调不减，命中只增加命中数）。
- 脏区合并带面积预算：合并后总面积不超过逐光源面积和的 1.2 倍。
- clear() 之后下一次 render 为全量重渲染。
- 非法尺寸 / 脏区 / 光源分别抛出可区分的异常（均为 ValueError 子类）。
"""

import math

__all__ = [
    "ShadowCache",
    "ShadowCacheError",
    "InvalidSizeError",
    "InvalidRectError",
    "InvalidLightsError",
]

# 脏区合并面积预算：合并后总面积 <= 预算 * 逐块面积和
MERGE_BUDGET = 1.2


class ShadowCacheError(ValueError):
    """shadowmapcache 所有非法输入异常的基类（可区分于普通 ValueError）。"""


class InvalidSizeError(ShadowCacheError):
    """贴图尺寸非法。"""


class InvalidRectError(ShadowCacheError):
    """脏区矩形非法。"""


class InvalidLightsError(ShadowCacheError):
    """光源列表非法。"""


def _is_num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _validate_size(size):
    if not _is_num(size) or size <= 0:
        raise InvalidSizeError("size 必须为正的有限数值, 得到 %r" % (size,))
    return float(size)


def _validate_rect(rect):
    """校验并规范化脏区矩形为 (x, y, w, h) 浮点四元组。"""
    try:
        x, y, w, h = rect
    except (TypeError, ValueError):
        raise InvalidRectError("脏区必须为 (x, y, w, h) 四元组, 得到 %r" % (rect,))
    if not all(_is_num(v) for v in (x, y, w, h)):
        raise InvalidRectError("脏区坐标必须为有限数值, 得到 %r" % (rect,))
    if w <= 0 or h <= 0:
        raise InvalidRectError("脏区宽高必须为正, 得到 %r" % (rect,))
    return (float(x), float(y), float(w), float(h))


def _validate_lights(lights):
    """校验并规范化光源列表为 ((x, y), r) 元组列表。"""
    if isinstance(lights, (str, bytes)) or not hasattr(lights, "__iter__"):
        raise InvalidLightsError("lights 必须为光源序列, 得到 %r" % (lights,))
    lights = list(lights)
    if not lights:
        raise InvalidLightsError("lights 不能为空")
    out = []
    for light in lights:
        try:
            pos, r = light
            x, y = pos
        except (TypeError, ValueError):
            raise InvalidLightsError("光源必须为 ((x, y), r) 形式, 得到 %r" % (light,))
        if not (_is_num(x) and _is_num(y) and _is_num(r)):
            raise InvalidLightsError("光源坐标/半径必须为有限数值, 得到 %r" % (light,))
        if r <= 0:
            raise InvalidLightsError("光源半径必须为正, 得到 %r" % (light,))
        out.append(((float(x), float(y)), float(r)))
    return out


def _area(rect):
    return rect[2] * rect[3]


def _bbox(a, b):
    x0 = min(a[0], b[0])
    y0 = min(a[1], b[1])
    x1 = max(a[0] + a[2], b[0] + b[2])
    y1 = max(a[1] + a[3], b[1] + b[3])
    return (x0, y0, x1 - x0, y1 - y0)


def _clip(rect, size):
    """把矩形裁剪到 [0, size]^2, 完全在外则返回 None。"""
    x, y, w, h = rect
    x0 = max(0.0, x)
    y0 = max(0.0, y)
    x1 = min(size, x + w)
    y1 = min(size, y + h)
    if x1 <= x0 or y1 <= y0:
        return None
    return (x0, y0, x1 - x0, y1 - y0)


def _union_area(rects):
    """矩形并集面积（x 向扫描线）。"""
    rects = [r for r in rects if r is not None]
    if not rects:
        return 0.0
    xs = sorted({r[0] for r in rects} | {r[0] + r[2] for r in rects})
    total = 0.0
    for i in range(len(xs) - 1):
        x0, x1 = xs[i], xs[i + 1]
        if x1 <= x0:
            continue
        ivs = sorted(
            (r[1], r[1] + r[3]) for r in rects if r[0] <= x0 and r[0] + r[2] >= x1
        )
        covered = 0.0
        cy0 = cy1 = None
        for y0, y1 in ivs:
            if cy0 is None:
                cy0, cy1 = y0, y1
            elif y0 <= cy1:
                cy1 = max(cy1, y1)
            else:
                covered += cy1 - cy0
                cy0, cy1 = y0, y1
        if cy0 is not None:
            covered += cy1 - cy0
        total += (x1 - x0) * covered
    return total


def _merge_budget(rects, budget=MERGE_BUDGET):
    """在面积预算内贪心合并矩形。

    仅当两块的外接矩形面积 <= budget * (两块各自分量面积和) 时合并，
    保证结果总面积 <= budget * 逐块面积和。返回 (矩形, 分量面积和) 列表。
    """
    groups = [[r, _area(r)] for r in rects if r is not None]
    merged = True
    while merged:
        merged = False
        for i in range(len(groups)):
            if merged:
                break
            for j in range(i + 1, len(groups)):
                bi, si = groups[i]
                bj, sj = groups[j]
                bb = _bbox(bi, bj)
                if _area(bb) <= budget * (si + sj) + 1e-9:
                    groups[i] = [bb, si + sj]
                    del groups[j]
                    merged = True
                    break
    return groups


class ShadowCache:
    """阴影贴图缓存：跟踪光源与脏区，命中时跳过重渲染。"""

    def __init__(self, size):
        self._size = _validate_size(size)
        self._lights = None        # 上一次成功渲染的光源状态
        self._dirty = []           # 待渲染脏区（未合并）
        self._hits = 0             # 缓存命中次数
        self._render_count = 0     # 实际重渲染次数（单调不减，clear 后重新计）

    # ---- 内部 ----

    def _influence(self, light):
        """光源影响区域（圆的外接正方形，裁剪到贴图内）。"""
        (x, y), r = light
        return _clip((x - r, y - r, 2.0 * r, 2.0 * r), self._size)

    # ---- API ----

    def invalidate(self, rect):
        """标脏一块区域。返回是否新增了脏区面积。非法矩形抛 InvalidRectError。"""
        rect = _validate_rect(rect)
        clipped = _clip(rect, self._size)
        if clipped is None:
            return False
        before = _union_area(self._dirty)
        after = _union_area(self._dirty + [clipped])
        if after > before + 1e-12:
            self._dirty.append(clipped)
            return True
        return False

    def render(self, lights):
        """渲染：返回本次实际重渲染的脏区数量（命中时返回 0）。

        脏区并集 = 手动标脏区域 ∪ 变化光源（新增/移除/移动）的影响区域，
        保证不漏渲染；合并后面积不超过逐块面积和的 MERGE_BUDGET 倍。
        """
        lights = _validate_lights(lights)
        if self._lights is not None and lights == self._lights and not self._dirty:
            self._hits += 1
            return 0

        regions = list(self._dirty)
        if self._lights is None:
            # 首次 / clear 后：全量重渲染
            for light in lights:
                regions.append(self._influence(light))
        else:
            old = set(self._lights)
            new = set(lights)
            for light in new - old:      # 新增或变化后的光源
                regions.append(self._influence(light))
            for light in old - new:      # 移除或变化前的光源（原影响区需重绘）
                regions.append(self._influence(light))

        regions = [r for r in regions if r is not None]
        groups = _merge_budget(regions)

        self._dirty = []
        self._lights = lights
        if groups:
            self._render_count += 1
        return len(groups)

    def clear(self):
        """清空缓存：下一次 render 为全量重渲染。"""
        self._lights = None
        self._dirty = []
        self._hits = 0
        self._render_count = 0

    def hits(self):
        """缓存命中次数。"""
        return self._hits

    def render_count(self):
        """实际重渲染次数（命中不增加，单调不减）。"""
        return self._render_count

    def dirty_area(self):
        """当前待渲染脏区合并后的总面积。"""
        return float(sum(_area(g[0]) for g in _merge_budget(self._dirty)))

    def merged_area(self, rects):
        """给定一组矩形，返回预算内合并后的总面积。"""
        if isinstance(rects, (str, bytes)) or not hasattr(rects, "__iter__"):
            raise InvalidRectError("rects 必须为矩形序列, 得到 %r" % (rects,))
        norm = [_validate_rect(r) for r in rects]
        return float(sum(_area(g[0]) for g in _merge_budget(norm)))
