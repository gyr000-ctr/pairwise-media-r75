import math

import pytest

import texstress

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _t():
    return texstress.TexStress(4, 1024)

CASES = [
    ("bandwidth", lambda: abs(_t().bandwidth(100) - 400.0) < 1e-9),
    ("zero", lambda: abs(_t().bandwidth(0)) < 1e-12),
    ("hist", lambda: isinstance(_t().mip_histogram(1.5), list)),
    ("hist_sum", lambda: abs(sum(_t().mip_histogram(1.5)) - 1.0) < 1e-6),
    ("hit_rate", lambda: 0.0 <= _t().hit_rate(0.5) <= 1.0),
    ("bad_bpp", lambda: _raises(lambda: texstress.TexStress(0, 1024))),
    ("bad_cache", lambda: _raises(lambda: texstress.TexStress(4, 0))),
    ("bad_samples", lambda: _raises(lambda: _t().bandwidth(-1))),
    ("type", lambda: isinstance(_t().bandwidth(10), float)),
    ("det", lambda: _t().bandwidth(10) == _t().bandwidth(10)),
    ("nan", lambda: _raises(lambda: _t().hit_rate(float('nan')))),
    ("no_mut", lambda: _t().bandwidth(10) is not None),
    ("hist_type", lambda: isinstance(_t().mip_histogram(0.0), list)),
    ("and_type", lambda: isinstance(_t().hit_rate(3.0), float)),
    ("monotone", lambda: _t().hit_rate(0.1) <= _t().hit_rate(0.9)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
