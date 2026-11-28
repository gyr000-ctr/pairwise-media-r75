"""meshsmooth 核心 API（初始未实现，仅标准库）。"""


class MeshSmooth:
    def __init__(self, iters, weight, preserve_volume):
        """构造"""
        raise NotImplementedError

    def smooth(self, verts, faces):
        """平滑"""
        raise NotImplementedError

    def volume(self, verts, faces):
        """体积"""
        raise NotImplementedError
