"""shadowmapcache 核心 API（初始未实现，仅标准库）。"""


class ShadowCache:
    def __init__(self, size):
        """构造"""
        raise NotImplementedError

    def invalidate(self, rect):
        """标脏"""
        raise NotImplementedError

    def render(self, lights):
        """渲染"""
        raise NotImplementedError

    def hits(self):
        """命中数"""
        raise NotImplementedError
