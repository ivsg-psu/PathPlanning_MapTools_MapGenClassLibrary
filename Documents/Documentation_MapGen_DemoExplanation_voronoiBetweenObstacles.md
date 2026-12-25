# Demo: find the paths midway between obstacles

*Script `DemoScripts/script_demo_MapGen_voronoiBetweenObstacles.m`; it shows `fcn_MapGen_generateVoronoiDiagramBetweenPolytopes`. Demo 11 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_voronoiBetweenObstacles
```
To open it at panel 4:
```
demoStartPanel = 4; script_demo_MapGen_voronoiBetweenObstacles
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | Find where to drive to stay as far as possible from every obstacle. | One obstacle, on the left, has a corner that points inward. |
| 2 of 6 | 7 obstacles. A Voronoi diagram draws lines midway between points, so the obstacles must first be turned into points. | No points yet, only shapes. |
| 3 of 6 | With only the corners as points, the lines ignore the edges between them, and many run straight through obstacles. | Lines cross the obstacles, because a corner does not know about the edge next to it. |
| 4 of 6 | With many points along every edge, the lines between obstacles run midway between them. Inside and near the obstacles there are many short lines, between points of the same obstacle. | The lines between obstacles are now smooth curves. |
| 5 of 6 | Leave out the lines between points of the same obstacle. What is left is a network of roads, each one between two different obstacles. | Every obstacle has roads around it. |
| 6 of 6 | Along these roads, a vehicle is about equally far from the obstacles on either side. | Between two straight edges the road is straight; near a corner it bends. Where three roads meet, the vehicle is about equally far from three obstacles. |

## The idea

The Voronoi diagram of a set of points draws the lines that are equally far from the two nearest points. An obstacle is not a point, but many points close together along its edges describe it well. With the second input set to 1, the function adds such points itself. The demo places them itself instead, so that it knows which obstacle each point belongs to. Every line runs midway between two points. If these belong to different obstacles, the line is part of a road that keeps the largest distance to both. If they belong to the same obstacle, the line is left out: it may even cut through a sharp corner of that obstacle.

```matlab
[vx, vy] = fcn_MapGen_generateVoronoiDiagramBetweenPolytopes(obstacles, 1);
```

## The last panel

![The last panel of the demo: find the paths midway between obstacles](../Images/DemoExplanation_voronoiBetweenObstacles_lastPanel.png)

## Try this

- Change `mapBox = [0 0 10 8]` to `mapBox = [-3 -3 13 11]`: zoom out: the roads run on outward between the outer obstacles.
- Change `obstacles(5).vertices = [4.6 4; 6.2 3.8; 6.6 5.2; 5.2 5.8; 4.6 4]` to `obstacles(5).vertices = [4.4 3.6; 6.8 3.6; 6.8 5.8; 4.4 5.8; 4.4 3.6]`: a larger obstacle in the middle pushes the roads aside.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_generateVoronoiDiagramBetweenPolytopes.m`.
