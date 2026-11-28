"""surfacepatch 核心 API（初始未实现，仅标准库）。"""


class SurfacePatch:
    def __init__(self, ctrl):
        """构造"""
        raise NotImplementedError

    def eval(self, u, v):
        """求值"""
        raise NotImplementedError

    def normal(self, u, v):
        """法线"""
        raise NotImplementedError
