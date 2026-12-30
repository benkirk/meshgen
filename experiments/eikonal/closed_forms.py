#!/usr/bin/env python3
"""What the linear form of the smoothed eikonal, e^2 lap(w) = w and d = -e ln w, makes of a distance where its solution is known in closed form: no mesh.

    conda-env-c9294c14e294/bin/python experiments/eikonal/closed_forms.py > experiments/eikonal/data/closed_forms.txt

The wall is flat, a circle or a sphere of radius 1; beyond it nothing, or a side with no flux at a height of 1. d less the true height y, as a part of y.
"""

import numpy as np
from scipy.special import i0e, i1e, k0e, k1e


def smoothed(dim, e, y, top=None):
    """d at heights y over the wall. Bessel's functions are scipy's scaled ones, so that no e is too small."""
    r, R = 1 + y, None if top is None else 1 + top
    if dim == 2:
        if top is None:
            return y - e * np.log(k0e(r / e) / k0e(1 / e))

        def u(r):  # over exp(-r/e)
            return k0e(r / e) * i1e(R / e) + i0e(r / e) * k1e(R / e) * np.exp(-2 * (R - r) / e)
        return y - e * np.log(u(r) / u(1.0))
    power = 1 if dim == 3 else 0
    c = 0 if dim == 1 or top is None else e / R

    def u(r):
        return (1 + 0 * r if top is None else (1 - c) + (1 + c) * np.exp(-2 * (R - r) / e)) / r**power
    return y - e * np.log(u(r) / u(1.0))


if __name__ == "__main__":
    lengths = [0.1, 0.03, 0.01, 0.003]
    for top in (None, 1.0):
        print("\nnothing beyond" if top is None else "\nno flux through a side at height 1")
        for dim, name in ((1, "flat"), (2, "circle"), (3, "sphere")):
            for y in (1e-3, 0.1, 0.5, 1.0) + ((5.0,) if top is None else ()):
                off = [smoothed(dim, e, np.float64(y), top) / y - 1 for e in lengths]
                print(f"  {name:7s} y = {y:<6g}" + "".join(f"   e {e:g}: {100 * o:+7.3f}%" for e, o in zip(lengths, off)))
