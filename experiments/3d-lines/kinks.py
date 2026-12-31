#!/usr/bin/env python3
"""How sharply the mesh's lines bend where they cross a seam between two patches, on the wall and on the outer surface.

  source etc/config_env.sh && python experiments/3d-lines/kinks.py out/3d      # data/kinks.txt

At a node of four quads two lines go straight on through it. The bend is the angle, seen along the layer's normal, between a line's piece before the node and the one after. A smooth
line's bend halves with each level; a kink's does not.
"""
import sys
from pathlib import Path

import numpy as np

from figures import quads_of_wall, read


def bends(x, quads):
    """By node of four quads: the larger bend of its two lines, in degrees"""
    around = {}
    for q in quads:
        for k in range(4):
            around.setdefault(q[k], {})[q[(k + 1) % 4]] = q[(k + 3) % 4]  # counter-clockwise, from one edge to the next
    found = {}
    for i, turn in around.items():
        if len(turn) != 4:
            continue
        ring = [next(iter(turn))]
        while len(ring) < 4:
            ring.append(turn[ring[-1]])
        way = x[ring] - x[i]
        normal = np.cross(way[0] - way[2], way[1] - way[3])
        normal /= np.linalg.norm(normal)
        way = way - np.outer(way @ normal, normal)
        found[i] = max(np.degrees(np.arctan2(np.linalg.norm(np.cross(way[k], -way[k + 2])), way[k] @ -way[k + 2])) for k in (0, 1))
    return found


if __name__ == "__main__":
    print("bend of the lines at nodes, degrees: on the seams, most and r.m.s.; elsewhere, most and r.m.s.")
    for name in ("spheres-lines", "ellipsoids-lines", "ellipsoids-straight"):
        for level in (0, 1):
            file = Path(sys.argv[1]) / f"{name}-{level}.e"
            x, cells = read(file)
            n = quads_of_wall(file)
            wall, outer = cells[:n, :4], cells[-n:, 4:]
            unit = x[wall] / (1 if name.startswith("spheres") else np.array([2, 1, 0.7]))
            size = np.sort(np.abs(unit), axis=2)
            seam = set(wall[np.abs(size[:, :, 2] - size[:, :, 1]) < 1e-9])
            up = outer[0, 0] - wall[0, 0]
            for what, quads, shift in (("wall", wall, 0), ("outside", outer, up)):
                b = bends(x, quads)
                on = np.array([v for i, v in b.items() if i - shift in seam])
                off = np.array([v for i, v in b.items() if i - shift not in seam])
                print(f"{name:20} level {level} {what:8} | {on.max():6.2f} {np.sqrt((on**2).mean()):6.2f} | {off.max():6.2f} {np.sqrt((off**2).mean()):6.2f}")
