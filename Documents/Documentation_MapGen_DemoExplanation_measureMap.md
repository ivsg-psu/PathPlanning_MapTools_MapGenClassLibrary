# Demo: measure how crowded a map is

*Script `DemoScripts/script_demo_MapGen_measureMap.m`; it shows `fcn_MapGen_statsPolytopes`. Demo 7 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_measureMap
```
To open it at panel 3:
```
demoStartPanel = 3; script_demo_MapGen_measureMap
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | Say how crowded this map is with one number, to compare it with other maps. | Guess first: how many obstacles would a straight path meet? |
| 2 of 6 | Drive straight across the map along 10 lines, evenly spaced. | The lines keep away from the top and bottom of the map, where there are fewer obstacles to meet. |
| 3 of 6 (10 steps) | Count the obstacles each line meets (orange). | One of the lines finds a way through without meeting anything. |
| 4 of 6 | The average count is 2.3 obstacles per line. This is the map's linear density. 1 of the 10 lines met nothing, and counted as 0. | The gap in the bars is the line that met nothing. |
| 5 of 6 | Move a path sideways. How many of the same obstacles does it still meet? Beyond about 0.12 to either side, none: the two paths then test different parts of the map. | The curve is 100% in the middle, where the path is compared with itself. |
| 6 of 6 | A straight path across this map meets 2.3 obstacles on average. | The number depends on the lines, so more lines give a steadier answer. Count the misses too. Without them, a sparse map looks more crowded than it is. |

## The idea

Two maps can have the same number of obstacles and still differ in how often a path is blocked. The linear density says it directly: the average number of obstacles that a straight path across the map meets. The same function also tells how far apart two paths must be before they no longer meet the same obstacles, so that one map can be used for several tests.

```matlab
mapStats = fcn_MapGen_statsPolytopes(obstacles);
mapStats.experimental_linear_density_mean
mapStats.maxSimilarPathWidth
```

## The last panel

![The last panel of the demo: measure how crowded a map is](../Images/DemoExplanation_measureMap_lastPanel.png)

## Try this

- Change `obstacleRadius = 0.07` to `obstacleRadius = 0.04`: smaller obstacles: more lines meet nothing, and the average drops.
- Change `Nseeds = 18` to `Nseeds = 60`: a more crowded map.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_statsPolytopes.m`.
