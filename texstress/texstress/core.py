"""texstress 核心 API（仅标准库）。

模型
----
**mip 级联**：基础纹理边长为 ``texture_size``，第 ``l`` 级边长为
``max(1, texture_size >> l)``，直至只剩 1 个纹素，共 ``levels`` 级。
各级纹素数为 ``s_l**2``，整个级联的纹素总数为
``W = sum_l s_l**2``（工作集）。

**LRU 缓存**：缓存以字节给出，容量换成纹素数为 ``C = floor(cache / bpp)``。
模拟器把一次采样映射为级联中的一个全局纹素地址，键即该地址；使用真正的
LRU（``dict`` 保持插入顺序，命中后移到队尾，缺失时插入并淘汰队首）。

**解析命中率模型**：一次采样以概率 ``r`` 复用上一次访问的纹素（必然命中，
因为上一次访问后它一定在缓存中），以概率 ``1-r`` 在 ``W`` 个纹素中均匀
取一个。对均匀 IID 引用，LRU 稳态下每个纹素被缓存的边际概率相同、缓存
恒满，故一次均匀取值的命中概率恰好为 ``C / W``。于是

    hit(r) = r + (1 - r) * min(1, C / W)          (C >= 1)

``r`` 越大命中率单调不减；``C >= W`` 时恒为 1；``C == 0`` 时（缓存装不下
一个纹素）为 0。模拟器以**热启动**（预填 ``min(C, W)`` 个不同纹素）开始，
抑制冷启动瞬态，使有限采样下的实测值收敛到同一稳态期望，两者之差通常
远小于 1%。

**带宽**：``bandwidth = samples * bpp * anisotropy``，其中 ``anisotropy``
是各向异性长/短轴比（``>= 1``），即沿长轴的线性放大因子。解析式与实现
逐位一致（浮点误差 < 1e-9）。

所有随机性来自固定种子的 ``random.Random``，统计结果完全确定。
"""

from __future__ import annotations

import bisect
import math
import numbers
import random
from typing import Dict, List, Optional, Sequence, Tuple

__all__ = [
    "TexStress",
    "TexStressError",
    "InvalidSampleCountError",
    "InvalidParameterError",
    "TexStressTypeError",
]


# ---------------------------------------------------------------------------
# 异常：非法采样数使用独立子类，便于与其他参数错误区分
# ---------------------------------------------------------------------------
class TexStressError(ValueError):
    """texstress 参数错误基类（同时是 ``ValueError``）。"""


class InvalidSampleCountError(TexStressError):
    """非法采样数（负数、非整数、非有限值等），消息含具体取值。"""


class InvalidParameterError(TexStressError):
    """其他参数非法（bpp、cache、levels、lod、anisotropy 等）。"""


class TexStressTypeError(TypeError, ValueError):
    """参数类型错误；同时是 ``TypeError`` 与 ``ValueError``，便于区分。"""


# ---------------------------------------------------------------------------
# 参数规范化
# ---------------------------------------------------------------------------
def _as_finite_float(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise TexStressTypeError(f"{name} 必须是实数，收到 {value!r}")
    try:
        result = float(value)
    except (OverflowError, ValueError, TypeError) as exc:  # pragma: no cover
        raise TexStressTypeError(f"{name} 无法转换为浮点数：{value!r}") from exc
    if not math.isfinite(result):
        raise InvalidParameterError(f"{name} 必须是有限值，收到 {value!r}")
    return result


def _as_nonneg_int(value: object, name: str, *, error=InvalidSampleCountError) -> int:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise TexStressTypeError(f"{name} 必须是非负整数，收到 {value!r}")
    if isinstance(value, numbers.Integral):
        number = int(value)
    else:
        number = float(value)
        if not math.isfinite(number):
            raise error(f"{name} 必须是有限值，收到 {value!r}")
        if not number.is_integer():
            raise error(f"{name} 必须是整数，收到 {value!r}")
        number = int(number)
    if number < 0:
        raise error(f"{name} 不能为负，收到 {value!r}")
    return number


# ---------------------------------------------------------------------------
# 核心
# ---------------------------------------------------------------------------
class TexStress:
    """mip 级联 LRU 缓存模拟 + 各向异性带宽模型。"""

    DEFAULT_TEXTURE_SIZE = 256
    DEFAULT_SIM_SAMPLES = 10000
    DEFAULT_SEED = 0x7E45

    def __init__(
        self,
        bpp: float,
        cache: float,
        levels: Optional[int] = None,
        *,
        texture_size: int = DEFAULT_TEXTURE_SIZE,
        seed: int = DEFAULT_SEED,
    ) -> None:
        """构造。

        bpp          每纹素字节数，必须为正的有限实数。
        cache        缓存容量（字节），必须为正的有限实数。
        levels       mip 级数；默认由 ``texture_size`` 推出
                     ``floor(log2(texture_size)) + 1``。
        texture_size 基础纹理边长（纹素），正整数。
        seed         模拟器随机种子（整数），保证确定性。
        """
        self.bpp = _as_finite_float(bpp, "bpp")
        if self.bpp <= 0.0:
            raise InvalidParameterError(f"bpp 必须为正，收到 {bpp!r}")

        self.cache = _as_finite_float(cache, "cache")
        if self.cache <= 0.0:
            raise InvalidParameterError(f"cache 必须为正，收到 {cache!r}")

        size = _as_nonneg_int(
            texture_size, "texture_size", error=InvalidParameterError
        )
        if size <= 0:
            raise InvalidParameterError(
                f"texture_size 必须为正整数，收到 {texture_size!r}"
            )
        self.texture_size = size

        if levels is None:
            levels = int(math.floor(math.log2(size))) + 1
        else:
            if isinstance(levels, bool) or not isinstance(levels, numbers.Integral):
                raise TexStressTypeError(f"levels 必须是整数，收到 {levels!r}")
            levels = int(levels)
            if levels <= 0:
                raise InvalidParameterError(f"levels 必须为正，收到 {levels!r}")
        self.levels = levels

        if isinstance(seed, bool) or not isinstance(seed, numbers.Integral):
            raise TexStressTypeError(f"seed 必须是整数，收到 {seed!r}")
        self.seed = int(seed)

        # 每个 mip 级的边长 / 纹素数。
        self._level_sizes: List[int] = [
            max(1, size >> level) for level in range(levels)
        ]
        self._level_texels: List[int] = [side * side for side in self._level_sizes]
        # 前缀和，用于把全局地址映射回 mip 级。
        prefix: List[int] = []
        total = 0
        for count in self._level_texels:
            total += count
            prefix.append(total)
        self._prefix = prefix
        self.working_set = total

        # 缓存可容纳的纹素数（向下取整）。
        self.capacity_texels = int(math.floor(self.cache / self.bpp))

    # -- 展示 -------------------------------------------------------------
    def __repr__(self) -> str:  # pragma: no cover - 仅调试
        return (
            f"TexStress(bpp={self.bpp!r}, cache={self.cache!r}, "
            f"levels={self.levels!r}, texture_size={self.texture_size!r})"
        )

    @property
    def mip_levels(self) -> int:
        """mip 级数。"""
        return self.levels

    @property
    def level_texels(self) -> Tuple[int, ...]:
        """每级纹素数（只读）。"""
        return tuple(self._level_texels)

    # -- 带宽 -------------------------------------------------------------
    @staticmethod
    def anisotropic_factor(anisotropy: float) -> float:
        """各向异性放大因子：长/短轴比，必须 ``>= 1``。"""
        factor = _as_finite_float(anisotropy, "anisotropy")
        if factor < 1.0:
            raise InvalidParameterError(
                f"anisotropy 必须 >= 1，收到 {anisotropy!r}"
            )
        return factor

    def bandwidth(self, samples: float, anisotropy: float = 1.0) -> float:
        """带宽估算（字节）: ``samples * bpp * anisotropic_factor``。

        ``samples`` 为非负整数（整值浮点亦可）；``anisotropy`` 为长/短轴比。
        """
        count = _as_nonneg_int(samples, "samples")
        factor = self.anisotropic_factor(anisotropy)
        return float(count * self.bpp * factor)

    # 与解析式同一实现，显式命名便于对照。
    analytic_bandwidth = bandwidth

    # -- mip 命中 / 访问分布 ---------------------------------------------
    def mip_histogram(self, lod: float) -> List[float]:
        """给定 LOD 的三线性过滤访问分布，长度 = mip 级数，和为 1。

        LOD 落在相邻两级之间时按 ``1-frac`` / ``frac`` 分配；越界时夹到
        首 / 末级；单级纹理全部权重给第 0 级。
        """
        level = _as_finite_float(lod, "lod")
        weights = [0.0] * self.levels
        if self.levels == 1 or level <= 0.0:
            weights[0] = 1.0
        elif level >= self.levels - 1:
            weights[-1] = 1.0
        else:
            low = int(math.floor(level))
            frac = level - low
            weights[low] = 1.0 - frac
            weights[low + 1] = frac
        total = math.fsum(weights)
        return [w / total for w in weights]

    histogram = mip_histogram

    # -- 解析命中率 -------------------------------------------------------
    def _clamp_repetition(self, repetition: float) -> float:
        value = _as_finite_float(repetition, "repetition")
        if value < 0.0:
            raise InvalidParameterError(
                f"repetition 不能为负，收到 {repetition!r}"
            )
        return min(1.0, value)

    def analytic_hit_rate(self, repetition: float) -> float:
        """解析命中率 ``r + (1-r) * min(1, C/W)``（见模块文档）。"""
        r = self._clamp_repetition(repetition)
        if self.capacity_texels <= 0:
            return 0.0
        fresh_hit = min(1.0, self.capacity_texels / float(self.working_set))
        return float(r + (1.0 - r) * fresh_hit)

    hit_rate_model = analytic_hit_rate

    def hit_rate(self, repetition: float) -> float:
        """缓存命中率（解析模型），位于 ``[0,1]`` 且随重复率单调不减。"""
        return self.analytic_hit_rate(repetition)

    def miss_rate(self, repetition: float) -> float:
        """缺失率 = ``1 - hit_rate``（解析模型）。"""
        return float(1.0 - self.hit_rate(repetition))

    # -- LRU 模拟 ---------------------------------------------------------
    def _level_of(self, address: int) -> int:
        return bisect.bisect_right(self._prefix, address)

    def _warm_keys(self, count: int, rng: random.Random) -> Sequence[int]:
        """确定性选取 ``count`` 个互不相同的全局纹素地址（热启动）。"""
        if count <= 0:
            return ()
        if count >= self.working_set:
            return range(self.working_set)
        return rng.sample(range(self.working_set), count)

    def _references(
        self, repetition: float, count: int, rng: random.Random
    ) -> List[int]:
        """确定性生成 ``count`` 个全局纹素地址的访问序列。

        ``repetition`` 比例的位置改为复用上一次访问的地址（必然命中）。
        """
        addresses = [rng.randrange(self.working_set) for _ in range(count)]
        order = list(range(count))
        rng.shuffle(order)
        repeat_count = int(round(repetition * count))
        if repeat_count > count:
            repeat_count = count
        repeat_positions = set(order[:repeat_count])

        trace: List[int] = []
        previous: Optional[int] = None
        for index, address in enumerate(addresses):
            if index != 0 and index in repeat_positions and previous is not None:
                trace.append(previous)
            else:
                trace.append(address)
            previous = trace[-1]
        return trace

    def simulate(
        self,
        repetition: float = 0.0,
        samples: Optional[int] = None,
        seed: Optional[int] = None,
        *,
        warm_start: bool = True,
    ) -> Dict[str, object]:
        """运行真实的 mip 级联 LRU 模拟并返回统计字典。

        repetition   复用上一次访问的比例（``>= 0``，超过 1 按 1 处理）。
        samples      采样次数；默认 ``DEFAULT_SIM_SAMPLES``（10000）。
        seed         随机种子；默认使用构造时的种子。
        warm_start   预填 ``min(C, W)`` 个纹素到稳态；设为 ``False`` 则从空
                     缓存开始（此时含冷启动瞬态）。

        返回字段：

        ``samples`` / ``hits`` / ``misses``
            采样数、命中数、缺失数。
        ``hit_rate`` / ``miss_rate``
            实测命中率 / 缺失率（``hits/ samples``、``misses/ samples``）。
        ``per_level_hits`` / ``per_level_misses``
            每级命中 / 缺失次数，长度 = mip 级数。
        ``per_level_hit_fraction``
            每级命中占比，和恒为 1（无命中时退化为访问分布）。
        ``per_level_miss_fraction``
            每级缺失占比，和恒为 1（无缺失时退化为访问分布）。
        ``analytic_hit_rate`` / ``difference``
            同一重复率下的解析命中率，以及 ``|实测 - 解析|``。
        """
        r = self._clamp_repetition(repetition)
        count = (
            self.DEFAULT_SIM_SAMPLES
            if samples is None
            else _as_nonneg_int(samples, "samples")
        )
        if count <= 0:
            raise InvalidSampleCountError(f"samples 必须为正整数，收到 {samples!r}")
        if seed is None:
            seed = self.seed
        elif isinstance(seed, bool) or not isinstance(seed, numbers.Integral):
            raise TexStressTypeError(f"seed 必须是整数，收到 {seed!r}")

        rng = random.Random(int(seed))

        # 热启动：把缓存预填到稳态（预填过程也消耗确定性随机流）。
        capacity = self.capacity_texels
        cache: Dict[int, None] = {}
        if warm_start and capacity > 0:
            for key in self._warm_keys(min(capacity, self.working_set), rng):
                cache[key] = None

        trace = self._references(r, count, rng)

        hits = 0
        misses = 0
        per_level_hits = [0] * self.levels
        per_level_misses = [0] * self.levels
        level_of = self._level_of

        for address in trace:
            level = level_of(address)
            if address in cache:
                hits += 1
                per_level_hits[level] += 1
                # 命中后移到 LRU 末尾（最近使用）。
                cache.pop(address)
                cache[address] = None
            else:
                misses += 1
                per_level_misses[level] += 1
                if capacity > 0:
                    cache[address] = None
                    if len(cache) > capacity:
                        # dict 保持插入顺序，删除最久未用项。
                        del cache[next(iter(cache))]

        measured_hit = hits / float(count)
        measured_miss = misses / float(count)

        def _normalise(counts: List[int]) -> List[float]:
            total = sum(counts)
            if total <= 0:
                return self.mip_histogram(0.0)
            return [c / float(total) for c in counts]

        analytic = self.analytic_hit_rate(r)
        return {
            "samples": count,
            "hits": hits,
            "misses": misses,
            "hit_rate": float(measured_hit),
            "miss_rate": float(measured_miss),
            "per_level_hits": per_level_hits,
            "per_level_misses": per_level_misses,
            "per_level_hit_fraction": _normalise(per_level_hits),
            "per_level_miss_fraction": _normalise(per_level_misses),
            "analytic_hit_rate": float(analytic),
            "difference": float(abs(measured_hit - analytic)),
        }

    def simulate_hit_rate(
        self,
        repetition: float = 0.0,
        samples: Optional[int] = None,
        seed: Optional[int] = None,
        *,
        warm_start: bool = True,
    ) -> float:
        """LRU 模拟得到的实测命中率（确定性）。"""
        return float(
            self.simulate(
                repetition, samples=samples, seed=seed, warm_start=warm_start
            )["hit_rate"]
        )

    def simulate_miss_rate(
        self,
        repetition: float = 0.0,
        samples: Optional[int] = None,
        seed: Optional[int] = None,
        *,
        warm_start: bool = True,
    ) -> float:
        """LRU 模拟得到的实测缺失率（确定性）。"""
        return float(
            self.simulate(
                repetition, samples=samples, seed=seed, warm_start=warm_start
            )["miss_rate"]
        )

    # 语义化别名
    measure_hit_rate = simulate_hit_rate
    measure_miss_rate = simulate_miss_rate
    lru_hit_rate = simulate_hit_rate
    lru_miss_rate = simulate_miss_rate
