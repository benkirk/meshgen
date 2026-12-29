# The HEG cylinder: a mesh for a flow solver to run, and what making it taught

A planar cylinder of radius 45 mm in dissociated air at Mach 9, at two published conditions, I and III (Karl et al., AIAA 2003-4252; Dhib et
al., arXiv:2611.19410). The companion solver's side asked for the meshes. 2026-12-28. **This report is about the
meshes; no flow solution is reported here.**

**To repeat it:** build as the README says, then

```sh
mkdir -p build/heg
bin/dev build/experiments/heg build/heg              # data/eased.txt, and heg.L0.exo to heg.L2.exo
bin/dev build/experiments/heg build/heg table        # data/table.txt
bin/dev build/experiments/heg build/heg relaxed      # data/relaxed.txt
bin/dev build/experiments/earlier test/data/cylinder.txt   # data/earlier.txt, 8 s
```

**Terms.** *L0* is the coarsest of three nested meshes. A *layer's turn* is the angle between its two segments at a node; what is given is its
largest change from one node to the next. *Stations* are the places on the wall where a first cell's height is given.

## What was asked and what was made

| asked | made |
|:--|:--|
| half a circle and a flat of half a radius, both sides; about 80 cells round the half circle on L0 | 80, and 13 on each flat |
| first cell from a cell Reynolds number of 1 on L2, by a table of seven stations, 0.068 um at the nose to 0.935 at 88 degrees | within 1.4% to 60 degrees, 3.7% over at 75, 8.5% under at 88: eased, see below |
| 200 um across both shocks on L0 near the nose, 400 allowed by 90 degrees; growth 1.15 at most | 177 um at the nose, 200 at most all the way round; 1.150; 120 layers |
| the outer boundary 16 mm ahead of the nose | the same, 101 mm above the axis at x = 0 |
| side sets 1 wall, 2 upper exit, 3 inflow, 4 lower exit | the same |

No faults at any level; least scaled Jacobian 0.985; layers square to the axis at the nose within 0.004 degrees on L0.

**Rests on:** the shocks' places, read by the solver's side off a published figure to about 0.2 mm. Parabolas fit them to 0.13 (I) and 0.06 mm (III) rms.
Past x = 0 the parabolas are carried on, which is a guess. The first cells come from published wall pressures.

## What was found

**1. Every bend in the first cells' curve is a bend in every layer above it.** This is most of what B2 left open, why its cylinder's layers turn more
sharply than the existing meshes'. The curve through stations has a continuous slope and no more, and here the table stops growing at once at 88 degrees.
`eased` takes the mean of the curve's logarithm over a reach to each side.

| largest change of a layer's turn, degrees | L0 | L1 | L2 |
|:--|--:|--:|--:|
| table as given | 6.33 | 3.29 | 1.88 |
| eased over 15 degrees of arc | 1.35 | 0.60 | 0.32 |
| table as given, within 80 degrees of the nose | 2.16 | 1.49 | 0.76 |
| eased, within 80 degrees of the nose | 0.60 | 0.18 | 0.05 |

On B2's cylinder (`data/earlier.txt`), with the existing meshes' values first:

| | level -1 | 0 | 1 | 2 |
|:--|--:|--:|--:|--:|
| existing | 2.25 | 1.53 | 0.61 | 0.28 |
| as in B2 | 4.11 | 2.83 | 1.39 | 0.45 |
| eased over 15 degrees | 2.43 | 1.27 | 0.71 | 0.44 |
| one first cell everywhere | 2.35 | 1.21 | 0.65 | 0.36 |

So it is not the whole of it on the finest level, where easing gains nothing and 1.6 times remains. That is at the shoulder, where the
wall's own curvature jumps. The cost of easing is that the curve no longer passes exactly through its stations: at a reach of 15 degrees, 2.2%
at most here, 8.5% at the HEG table's sudden stop.

**2. The exit leans less:** 0 at the wall to 39 degrees at the top, where B2's cylinder has up to 49.

## What got in the way, and what was done

| friction | now |
|:--|:--|
| layers bent by the first cells' stations | `eased` |
| cells at the shock could have one size only, though round the side larger ones would do | `ToShock::times`; with it 100 layers are enough (`data/relaxed.txt`): 200 um to 45 degrees and 396 at 90. Its layers turn by 1.44 degrees on L0 |
| too few layers: the refusal gave the first short column's need, not the most any column needs | it gives the most, and where; `fewest_layers` |
| the solver's side set numbers had to be put in afterwards | `Grid::fill` takes them |
| the sharpest turn was measured and not placed | `GridMeasures::turn_column`, `turn_layer` |
| the files were netCDF-4, which the solver's other machine cannot open | netCDF-3 with 64-bit offsets |
| the exit's lean cannot be capped | not done: the solver's side accepts it for its first run, which is to give the Mach number across the exit |

## An earlier L0

The first L0 handed over, the same day, reached the table's last value at 100 degrees' worth of arc instead of 88 and was not eased. Its layers turned by up to
2.13 degrees. The family here is better by that measure and takes its place.
