"""curvereparam 核心 API（初始未实现，仅标准库）。"""


class CurveReparam:
    def __init__(self, points):
        """构造"""
        raise NotImplementedError

    def arc_length(self, t):
        """弧长"""
        raise NotImplementedError

    def param(self, s):
        """弧长参数"""
        raise NotImplementedError

    def point(self, t):
        """取点"""
        raise NotImplementedError
