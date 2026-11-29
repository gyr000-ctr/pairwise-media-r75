"""meshsmooth 核心 API：拉普拉斯网格平滑 + 体积保持（仅标准库）。

约定
----
* 网格由顶点列表 ``verts``（每个为长度 3 的坐标序列）和三角形面片列表
  ``faces``（每个为 3 个顶点下标）描述。
* 平滑使用均匀（伞形）拉普拉斯权重：
  ``v' = v + weight * (neighbour_average(v) - v)``。
* 边界顶点（位于只被一个面使用的边上的顶点）在平滑过程中保持原位。
* ``preserve_volume=True`` 时，平滑结束后按体积补偿因子整体缩放可变顶点，
  使体积回到原始值（误差为浮点级别）。
"""

import math

_EPS = 1e-15


# ---------------------------------------------------------------------------
# 参数校验
# ---------------------------------------------------------------------------
def _check_iters(iters):
    """校验迭代次数：必须是正整数；类型错误与范围错误使用不同异常。"""
    if isinstance(iters, bool) or not isinstance(iters, int):
        raise TypeError(
            "iters 必须是整数（int），得到 %r" % (type(iters).__name__,)
        )
    if iters < 1:
        raise ValueError("iters 必须为正整数（>=1），得到 %d" % (iters,))
    return iters


def _check_weight(weight):
    """校验平滑权重：有限数值且位于 [0, 1]。"""
    if isinstance(weight, bool) or not isinstance(weight, (int, float)):
        raise TypeError(
            "weight 必须是数值（int/float），得到 %r" % (type(weight).__name__,)
        )
    weight = float(weight)
    if not math.isfinite(weight):
        raise ValueError("weight 必须是有限数值，得到 %r" % (weight,))
    if weight < 0.0 or weight > 1.0:
        raise ValueError(
            "weight 必须位于 [0, 1] 区间，得到 %r" % (weight,)
        )
    return weight


def _check_preserve_volume(flag):
    if isinstance(flag, bool):
        return flag
    if isinstance(flag, int) and flag in (0, 1):
        return bool(flag)
    raise TypeError(
        "preserve_volume 必须是 bool，得到 %r" % (type(flag).__name__,)
    )


# ---------------------------------------------------------------------------
# 网格校验 / 拓扑构建
# ---------------------------------------------------------------------------
def _validate_verts(verts):
    if not isinstance(verts, (list, tuple)):
        raise TypeError("verts 必须是序列")
    if len(verts) == 0:
        raise ValueError("verts 不能为空")
    out = []
    for i, v in enumerate(verts):
        if not isinstance(v, (list, tuple)) or len(v) != 3:
            raise ValueError(
                "顶点 %d 必须是长度为 3 的坐标，得到 %r" % (i, v)
            )
        x, y, z = float(v[0]), float(v[1]), float(v[2])
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            raise ValueError("顶点 %d 含非有限坐标（NaN/Inf）" % (i,))
        out.append((x, y, z))
    return out


def _validate_faces(faces, nverts):
    if not isinstance(faces, (list, tuple)):
        raise TypeError("faces 必须是序列")
    if len(faces) == 0:
        raise ValueError("faces 不能为空")
    out = []
    used = set()
    for fi, f in enumerate(faces):
        if not isinstance(f, (list, tuple)) or len(f) != 3:
            raise ValueError("面 %d 必须是三角形（3 个下标）" % (fi,))
        idx = []
        for k in f:
            if isinstance(k, bool) or not isinstance(k, int):
                raise ValueError("面 %d 含非整数顶点下标 %r" % (fi, k))
            if k < 0 or k >= nverts:
                raise ValueError(
                    "面 %d 的顶点下标 %d 越界（顶点数 %d）" % (fi, k, nverts)
                )
            idx.append(k)
        if len(set(idx)) != 3:
            raise ValueError("面 %d 含重复顶点下标" % (fi,))
        used.add(idx[0]); used.add(idx[1]); used.add(idx[2])
        out.append((idx[0], idx[1], idx[2]))
    if len(used) != nverts:
        raise ValueError(
            "存在未被任何面引用的顶点（引用 %d / 总数 %d）"
            % (len(used), nverts)
        )
    return out


def _build_topology(faces):
    """返回 (邻接表, 边界顶点集合, 边界边数)。

    邻接表按顶点下标稳定排序，保证结果可复现。
    """
    edge_counts = {}
    adjacency_sets = {}
    for f in faces:
        for a, b in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
            key = (a, b) if a < b else (b, a)
            edge_counts[key] = edge_counts.get(key, 0) + 1
            adjacency_sets.setdefault(a, set()).add(b)
            adjacency_sets.setdefault(b, set()).add(a)

    boundary = set()
    boundary_edges = 0
    for (a, b), count in edge_counts.items():
        if count == 1:
            boundary.add(a)
            boundary.add(b)
            boundary_edges += 1

    adjacency = {
        v: tuple(sorted(nbrs)) for v, nbrs in adjacency_sets.items()
    }
    return adjacency, boundary, boundary_edges


def _volume_raw(verts, faces):
    """散度定理计算有向体积：sum(dot(a, cross(b, c))) / 6。"""
    total = 0.0
    for a, b, c in faces:
        ax, ay, az = verts[a]
        bx, by, bz = verts[b]
        cx, cy, cz = verts[c]
        # dot(a, cross(b, c))
        total += (
            ax * (by * cz - bz * cy)
            - ay * (bx * cz - bz * cx)
            + az * (bx * cy - by * cx)
        )
    return total / 6.0


class MeshSmooth:
    """拉普拉斯平滑器（可选体积保持）。"""

    def __init__(self, iters, weight, preserve_volume):
        self.iters = _check_iters(iters)
        self.weight = _check_weight(weight)
        self.preserve_volume = _check_preserve_volume(preserve_volume)

    # -- 内部工具 ---------------------------------------------------------
    def _prepare(self, verts, faces):
        verts = _validate_verts(verts)
        faces = _validate_faces(faces, len(verts))
        adjacency, boundary, boundary_edges = _build_topology(faces)
        return verts, faces, adjacency, boundary, boundary_edges

    @staticmethod
    def _smooth_once(verts, adjacency, boundary, weight):
        out = []
        for i, v in enumerate(verts):
            if i in boundary or i not in adjacency:
                # 边界 / 孤立顶点固定。
                out.append(v)
                continue
            nbrs = adjacency[i]
            n = len(nbrs)
            ax = ay = az = 0.0
            for j in nbrs:
                nx, ny, nz = verts[j]
                ax += nx
                ay += ny
                az += nz
            ax /= n
            ay /= n
            az /= n
            vx, vy, vz = v
            out.append((
                vx + weight * (ax - vx),
                vy + weight * (ay - vy),
                vz + weight * (az - vz),
            ))
        return out

    @staticmethod
    def _apply_volume_compensation(verts, faces, target_volume, boundary,
                                   adjacency):
        """按体积补偿因子缩放可变顶点，使体积回到目标值。"""
        movable = [i for i in adjacency if i not in boundary]
        if not movable:
            return verts

        current = _volume_raw(verts, faces)
        if current == 0.0 or target_volume == 0.0:
            return verts
        if (current > 0.0) != (target_volume > 0.0):
            # 朝向相反或退化，不做补偿，避免把网格翻转。
            return verts

        # 缩放中心取可变顶点的质心（闭合网格即整体质心）。
        cx = cy = cz = 0.0
        for i in movable:
            x, y, z = verts[i]
            cx += x; cy += y; cz += z
        m = len(movable)
        cx /= m; cy /= m; cz /= m

        moved = list(verts)
        # 对闭合网格，绕质心缩放 s 倍使体积按 s^3 变化；对开网格该关系
        # 只是近似，因此用不动点迭代把相对体积误差压到浮点级别。
        for _ in range(16):
            after = _volume_raw(moved, faces)
            if after == 0.0 or (after > 0.0) != (target_volume > 0.0):
                break
            ratio = target_volume / after
            if abs(ratio - 1.0) <= _EPS:
                break
            factor = ratio ** (1.0 / 3.0)
            for i in movable:
                x, y, z = moved[i]
                moved[i] = (
                    cx + factor * (x - cx),
                    cy + factor * (y - cy),
                    cz + factor * (z - cz),
                )
        return moved

    # -- 公开 API ---------------------------------------------------------
    def smooth(self, verts, faces):
        """返回平滑后的新顶点列表（不修改输入）。"""
        verts, faces, adjacency, boundary, _ = self._prepare(verts, faces)
        original_volume = None
        if self.preserve_volume:
            original_volume = _volume_raw(verts, faces)

        current = verts
        for _ in range(self.iters):
            current = self._smooth_once(
                current, adjacency, boundary, self.weight
            )

        if self.preserve_volume and original_volume is not None:
            current = self._apply_volume_compensation(
                current, faces, original_volume, boundary, adjacency
            )
        return current

    def volume(self, verts, faces):
        """返回网格的有向体积（float）。"""
        verts, faces, _, _, _ = self._prepare(verts, faces)
        return float(_volume_raw(verts, faces))

    def laplace(self, verts, faces):
        """返回逐顶点的拉普拉斯向量 ``neighbour_average - vertex``。"""
        verts, faces, adjacency, _, _ = self._prepare(verts, faces)
        result = []
        for i, v in enumerate(verts):
            nbrs = adjacency.get(i)
            if not nbrs:
                result.append((0.0, 0.0, 0.0))
                continue
            n = len(nbrs)
            ax = ay = az = 0.0
            for j in nbrs:
                nx, ny, nz = verts[j]
                ax += nx; ay += ny; az += nz
            ax /= n; ay /= n; az /= n
            vx, vy, vz = v
            result.append((ax - vx, ay - vy, az - vz))
        return result

    def roughness(self, verts, faces):
        """返回表面粗糙度：拉普拉斯向量模长的均方根（float）。"""
        verts, faces, adjacency, _, _ = self._prepare(verts, faces)
        total = 0.0
        count = 0
        for i, v in enumerate(verts):
            nbrs = adjacency.get(i)
            if not nbrs:
                continue
            n = len(nbrs)
            ax = ay = az = 0.0
            for j in nbrs:
                nx, ny, nz = verts[j]
                ax += nx; ay += ny; az += nz
            ax /= n; ay /= n; az /= n
            dx = ax - v[0]
            dy = ay - v[1]
            dz = az - v[2]
            total += dx * dx + dy * dy + dz * dz
            count += 1
        if count == 0:
            return 0.0
        return float(math.sqrt(total / count))
