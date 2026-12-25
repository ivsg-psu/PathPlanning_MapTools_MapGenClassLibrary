# Demo: shrink cells into obstacles, in three ways

*Script `DemoScripts/script_demo_MapGen_shrinkObstacles.m`; it shows `fcn_MapGen_polytopesShrinkToRadius` and `fcn_MapGen_polytopesShrinkEvenly`. Demo 5 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_shrinkObstacles
```
To open it at panel 3:
```
demoStartPanel = 3; script_demo_MapGen_shrinkObstacles
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | Make obstacles with room to drive between them. | The result of way 3, to show what is wanted. |
| 2 of 7 | Start from 40 cells that fill the map. Next, they are shrunk in three ways. | There is no room between the cells. |
| 3 of 7 | Way 1, the same radius (0.06) for all. The obstacles are alike in size; the gaps are not: the nearest neighbor is 0.054 to 0.098 away. | Obstacles alike in size, gaps of all widths. |
| 4 of 7 | Way 2, radii that vary around 0.06, as real obstacles do. The nearest neighbor is 0.050 to 0.114 away. | Small and large obstacles are mixed. |
| 5 of 7 | Way 3, every edge moves inward by 0.025. Large cells stay large, and no obstacle is farther than 0.050 from its nearest neighbor. | The gaps look like roads of one width. |
| 6 of 7 | The distance from each obstacle to its nearest neighbor (one dot per obstacle), for each way. | The dots of way 3 are all at one height. |
| 7 of 7 | The ways cover 20%, 21% and 45% of the box; only way 3 keeps one gap. | The three ways cover different parts of the box, so their maps are not equally hard. Use way 3 to test if a vehicle of a given width fits, and ways 1 and 2 to control obstacle size. |

## The idea

Shrinking can keep either the obstacles alike or the gaps alike, but not both. `fcn_MapGen_polytopesShrinkToRadius` scales each cell about its center until its farthest corner is at the wanted radius; a standard deviation makes the radii vary. `fcn_MapGen_polytopesShrinkEvenly` moves every edge inward by the same distance.

```matlab
sameRadius   = fcn_MapGen_polytopesShrinkToRadius(tiledPolytopes, 0.06, 0, 0.001);
variedRadius = fcn_MapGen_polytopesShrinkToRadius(tiledPolytopes, 0.06, 0.012, 0.001);
sameGap      = fcn_MapGen_polytopesShrinkEvenly(tiledPolytopes, 0.025);
```

## The last panel

![The last panel of the demo: shrink cells into obstacles, in three ways](../Images/DemoExplanation_shrinkObstacles_lastPanel.png)

## Try this

- Change `gapSize = 0.05` to `gapSize = 0.08`: way 3 leaves wider roads, and some cells almost vanish.
- Change `targetRadius = 0.06` to `targetRadius = 0.04`: ways 1 and 2 leave small obstacles, far apart.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_polytopesShrinkToRadius.m`, `script_test_fcn_MapGen_polytopesShrinkEvenly.m`.
