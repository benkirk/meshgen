# The wall distance: the search's time

Sprint B4 (`docs/SPRINT-b4-wall-distance.md`), step W3. Only the search's time is here so far; W4 adds the program and the shapes.

**What was run,** 2026-12-29, alone on a machine of 12 cores, on one of them, in the image `etc/image` names, about 50 s:

```sh
bin/dev build/experiments/time_search
```

It takes a quarter of an annulus (QUAD4, QUAD9) or a sixth of a spherical shell (HEX8) between radii 1 and 2, columns turned by 0.3 radians on the way out, the
first cell 1e-5 tall, on three sizes with twice the cells each way. The time is the least of three, and holds all of the work.

**Bar X7: the time grows no faster than N^1.2 with the nodes N.** Met. [measured, `data/time-search.txt`]

| cells | nodes | wall sides | time, s | grows as |
|:--|--:|--:|--:|:--|
| QUAD4 | 131,841 | 512 | 0.046 | |
| | 525,825 | 1,024 | 0.188 | N^1.02 |
| | 2,100,225 | 2,048 | 0.788 | N^1.04 |
| QUAD9 | 131,841 | 256 | 0.076 | |
| | 525,825 | 512 | 0.329 | N^1.06 |
| | 2,100,225 | 1,024 | 1.353 | N^1.02 |
| HEX8 | 35,937 | 1,024 | 0.110 | |
| | 274,625 | 4,096 | 0.932 | N^1.05 |
| | 2,146,689 | 16,384 | 8.283 | N^1.06 |

On the smallest of each the plain search takes 1.96, 0.79 and 5.73 s and gives the same distances and directions to the bit.

**A first tree missed the bar:** N^1.25 on QUAD4 and N^1.29 on HEX8, and 23.5 s on two million nodes. [measured, `data/time-search-boxes-along-axes.txt`] Its boxes
were along the axes. Such a box about a slanted piece of wall is as thick as the piece is long, so on a finer mesh more and more boxes are nearer than the
nearest wall point and must be opened: for sides of length h, those within an angle of about sqrt(h), which is a number that grows as N^(1/4) in the plane and
N^(1/3) in space. [inferred, and it agrees with the two orders] The boxes are now turned to face as their piece of wall does, and are as thick as it bulges.
