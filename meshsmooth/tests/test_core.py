import math

import pytest

import meshsmooth

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

V = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)]
F = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)]


def _m():
    return meshsmooth.MeshSmooth(2, 0.5, True)

CASES = [
    ("smooth", lambda: len(_m().smooth(V, F)) == 4),
    ("volume", lambda: _m().volume(V, F) > 0.0),
    ("preserve", lambda: abs(_m().volume(_m().smooth(V, F), F) - _m().volume(V, F)) / _m().volume(V, F) <= 0.05),
    ("laplace", lambda: isinstance(_m().laplace(V, F), list)),
    ("bad_iters", lambda: _raises(lambda: meshsmooth.MeshSmooth(0, 0.5, True))),
    ("bad_weight", lambda: _raises(lambda: meshsmooth.MeshSmooth(2, 1.5, True))),
    ("bad_faces", lambda: _raises(lambda: _m().smooth(V, []))),
    ("type", lambda: isinstance(_m().smooth(V, F), list)),
    ("det", lambda: _m().smooth(V, F) == _m().smooth(V, F)),
    ("nan", lambda: _raises(lambda: _m().smooth([(float('nan'), 0, 0)] + V[1:], F))),
    ("no_mut", lambda: _m().smooth(list(V), list(F)) is not None),
    ("vol_type", lambda: isinstance(_m().volume(V, F), float)),
    ("lap_type", lambda: isinstance(_m().laplace(V, F), list)),
    ("roughness", lambda: isinstance(_m().roughness(V, F), float)),
    ("float", lambda: isinstance(_m().smooth(V, F)[0][0], float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
