# Demo: build an obstacle map from scattered points

*Script `DemoScripts/script_demo_MapGen_buildMap.m`; it shows `fcn_MapGen_generatePolysFromVoronoiAABB` and `fcn_MapGen_polytopesShrinkEvenly`. Demo 1 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_buildMap
```
To open it at panel 4:
```
demoStartPanel = 4; script_demo_MapGen_buildMap
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | Fill this box with obstacles, to test a path planner on. | Nothing is in the box yet. |
| 2 of 6 | Scatter 40 seed points in the box. Each will become one obstacle. | The points look random, but they are spread out evenly: they come from the Halton set. |
| 3 of 6 | Draw the Voronoi cells. Every place in a cell is closer to its own seed than to any other. Cells at the edge of the map run on outside the box. | Each line runs midway between two seed points. |
| 4 of 6 | Crop the cells to the box. They now fill it exactly, so nothing can drive through. | Neighbors share their edges. |
| 5 of 6 (8 steps) | Move every edge inward by the same amount. Gaps open between the obstacles. | Press the step buttons to open the gaps one step at a time. |
| 6 of 6 | 40 seed points became 40 obstacles that cover 54% of the box. | Obstacles at the edge of the box have a flat side there. The gaps between obstacles all have the same width, because every edge moved by the same amount. |

## The idea

A path planner needs maps to be tested on, and many of them. Drawing them by hand takes long, and a person tends to draw the same kind of map again. Here, a map comes from a list of points: every point claims the space nearest to it (its Voronoi cell), and shrinking the cells leaves room to drive. The same points always give the same map, so a test can be repeated.

```matlab
haltonPoints = scramble(haltonset(2),'RR2');
seedPoints = haltonPoints(1:40,:);
[V,C] = voronoin(seedPoints);
tiledPolytopes = fcn_MapGen_generatePolysFromVoronoiAABB(seedPoints, V, C, [0 0 1 1], [1 1]);
obstacles = fcn_MapGen_polytopesShrinkEvenly(tiledPolytopes, 0.02);
```

## The last panel

![The last panel of the demo: build an obstacle map from scattered points](../Images/DemoExplanation_buildMap_lastPanel.png)

## Try this

- Change `finalGap = 0.04` to `finalGap = 0.10`: the small cells shrink to almost nothing, and a large vehicle can pass.
- Change `Nseeds = 40` to `Nseeds = 100`: more and smaller obstacles in the same box. (Some numbers of points stop with an error: MapGen's bug B012).

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_generatePolysFromVoronoiAABB.m`, `script_test_fcn_MapGen_polytopesShrinkEvenly.m`.
