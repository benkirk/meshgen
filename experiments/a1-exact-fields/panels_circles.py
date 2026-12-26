"""Source panels on the off-centre circles: the direction near the wall, constant against linear, solved and with the
exact density handed over.

    python panels_circles.py
"""
import numpy as np

from common import CIRCLES as C, angle, orders, table
from meshgen import panels

HEIGHTS = (1e-4, 1e-3, 1e-2, 0.1, 0.3, 1.0)
rows, worst = [], {}
for half in (32, 64, 128, 256):                          # panels on the half circle
    ds = np.pi / half
    ring = np.exp(1j * (np.pi - ds * np.arange(2 * half)))
    m = 2 * int(round(np.pi * C.rho / ds))
    far = C.e + C.rho * np.exp(2j * np.pi * np.arange(m) / m)
    k = int(round(0.956 / ds))                           # the node where the wall strength changes fastest
    z = C.at_length(ring[k], np.array(HEIGHTS) * ds)
    for order in (0, 1):
        p = panels.Panels([ring, far], [0, 1], order)
        solved = angle(p.grad(z), C.grad(z))
        if order:
            q = np.abs(C.grad(p.a))
        else:
            mid = 0.5 * (p.a + p.b)
            on_wall = np.arange(len(mid)) < len(ring)
            q = np.abs(C.grad(np.where(on_wall, mid / np.abs(mid), C.e + C.rho * (mid - C.e) / np.abs(mid - C.e))))
        p.q = np.where(np.arange(len(q)) < len(ring), q, -q) / (2 * np.pi)
        given = angle(p.grad(z), C.grad(z))
        for how, e in (("solved", solved), ("exact density", given)):
            worst.setdefault((order, how), []).append(e)
for (order, how), e in worst.items():
    e = np.array(e)
    o = np.log2(e[:-1] / e[1:])
    for i, half in enumerate((32, 64, 128, 256)):
        rows.append(("linear" if order else "constant", how, half, *e[i], "" if i == 0 else o[i - 1, 0], "" if i == 0 else o[i - 1, -1]))
table("panels_direction", ("panels", "density", "on the half circle", *("h/ds=%g" % h for h in HEIGHTS),
                           "order at 1e-4", "order at 1"), rows, 3)
