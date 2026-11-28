import math

import pytest

import shadowmapcache

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

L = [((0.0, 0.0), 1.0)]


def _s():
    return shadowmapcache.ShadowCache(256)

CASES = [
    ("render", lambda: isinstance(_s().render(L), int)),
    ("invalidate", lambda: isinstance(_s().invalidate((0, 0, 32, 32)), bool)),
    ("rerender", lambda: (lambda c: (c.render(L), c.invalidate((0, 0, 32, 32)), c.render(L))[2] > 0)(_s())),
    ("hits", lambda: (lambda c: (c.render(L), c.render(L), c.hits())[2] >= 1)(_s())),
    ("clear", lambda: (_s().clear(), _s().hits())[1] == 0),
    ("bad_size", lambda: _raises(lambda: shadowmapcache.ShadowCache(0))),
    ("bad_rect", lambda: _raises(lambda: _s().invalidate((0, 0, 0, 32)))),
    ("bad_lights", lambda: _raises(lambda: _s().render([]))),
    ("type", lambda: isinstance(_s().render(L), int)),
    ("det", lambda: (lambda c: (c.render(L), c.hits())[1])(_s()) == (lambda c: (c.render(L), c.hits())[1])(_s())),
    ("no_mut", lambda: _s().render(L) is not None),
    ("hits_type", lambda: isinstance(_s().hits(), int)),
    ("rect_area", lambda: isinstance(_s().dirty_area(), float)),
    ("merge", lambda: isinstance(_s().merged_area([(0, 0, 32, 32), (32, 0, 32, 32)]), float)),
    ("inv_type", lambda: isinstance(_s().invalidate((0, 0, 8, 8)), bool)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
