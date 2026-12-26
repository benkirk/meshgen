"""Coarse meshes at the 30 degree compression corner for a figure: one field, the split field, and straight columns
above a match 3 wall spacings up. Layers at equal arc length. The far surface is the walls moved out by 100 spacings."""
import numpy as np

import split_corner as S


def meshes(match=3, top=24):
    s = np.concatenate([[0.0], np.arange(1, top + 1)])
    return [("One field", _mesh(0, "offset", s)), ("Split field, match at 3", _mesh(match, "offset", s)),
            ("Straight above a match at 3", _mesh(match, "straight", s))]


def _mesh(match, far, s, side=14):
    point = S.columns(far, 100, match, points=True)
    half = np.array([[point(k, h) for h in s] for k in range(side + 1)])
    whole = np.concatenate([(S.UP ** 2 * np.conj(half))[:0:-1], half])     # the other half is the mirror image
    return whole * 1j / S.UP                                              # the bisector upright
