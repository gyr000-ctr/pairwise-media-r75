"""texstress 核心 API（初始未实现，仅标准库）。"""


class TexStress:
    def __init__(self, bpp, cache):
        """构造"""
        raise NotImplementedError

    def bandwidth(self, samples):
        """带宽"""
        raise NotImplementedError

    def mip_histogram(self, lod):
        """mip 分布"""
        raise NotImplementedError
