import math

import pytest

import curvereparam

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

P = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)]


def _c():
    return curvereparam.CurveReparam(P)

CASES = [
    ("arc", lambda: _c().arc_length(1.0) > 0.0),
    ("arc_zero", lambda: abs(_c().arc_length(0.0)) < 1e-12),
    ("param", lambda: abs(_c().param(0.0)) < 1e-12),
    ("param_end", lambda: abs(_c().param(_c().arc_length(1.0)) - 1.0) < 1e-6),
    ("point", lambda: len(_c().point(0.5)) == 2),
    ("monotone", lambda: _c().arc_length(0.2) <= _c().arc_length(0.8)),
    ("bad_points", lambda: _raises(lambda: curvereparam.CurveReparam([(0.0, 0.0)]))),
    ("bad_t", lambda: _raises(lambda: _c().arc_length(-0.1))),
    ("type", lambda: isinstance(_c().arc_length(0.5), float)),
    ("det", lambda: _c().arc_length(0.5) == _c().arc_length(0.5)),
    ("nan", lambda: _raises(lambda: _c().arc_length(float('nan')))),
    ("no_mut", lambda: _c().point(0.3) is not None),
    ("param_type", lambda: isinstance(_c().param(0.5), float)),
    ("point_type", lambda: isinstance(_c().point(0.2), tuple)),
    ("length", lambda: _c().total_length() > 0.0),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
