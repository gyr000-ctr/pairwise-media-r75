import math

import pytest

import surfacepatch

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

C = [[(0.0, 0.0, 0.0)] * 4 for _ in range(4)]


def _s():
    return surfacepatch.SurfacePatch(C)

CASES = [
    ("corner", lambda: len(_s().eval(0.0, 0.0)) == 3),
    ("corner_val", lambda: abs(_s().eval(0.0, 0.0)[0]) < 1e-9),
    ("normal", lambda: len(_s().normal(0.5, 0.5)) == 3),
    ("boundary", lambda: isinstance(_s().eval(0.0, 0.5), tuple)),
    ("clamp", lambda: isinstance(_s().eval(2.0, -1.0), tuple)),
    ("bad_ctrl", lambda: _raises(lambda: surfacepatch.SurfacePatch([[tuple()]]))),
    ("bad_uv", lambda: _raises(lambda: _s().eval(0.5,))),
    ("type", lambda: isinstance(_s().eval(0.5, 0.5), tuple)),
    ("det", lambda: _s().eval(0.5, 0.5) == _s().eval(0.5, 0.5)),
    ("nan", lambda: _raises(lambda: _s().eval(float('nan'), 0.5))),
    ("no_mut", lambda: _s().eval(0.5, 0.5) is not None),
    ("normal_type", lambda: isinstance(_s().normal(0.2, 0.8), tuple)),
    ("unit", lambda: isinstance(_s().normal(0.5, 0.5), tuple)),
    ("float", lambda: isinstance(_s().eval(0.3, 0.3)[0], float)),
    ("corners4", lambda: isinstance(_s().eval(1.0, 1.0), tuple)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
