# Demo: grow obstacles by the size of the vehicle

*Script `DemoScripts/script_demo_MapGen_expandObstacles.m`; it shows `fcn_MapGen_polytopesExpandEvenly` and `fcn_MapGen_polytopesExpandEvenlyForConcave`. Demo 6 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_expandObstacles
```
To open it at panel 4:
```
demoStartPanel = 4; script_demo_MapGen_expandObstacles
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | Keep a vehicle clear of an obstacle, while planning a path for its center only. | The vehicle is a circle, so its heading does not matter. |
| 2 of 7 | A bar, and a vehicle of radius 0.4. If the bar is grown by 0.4 on every side, the vehicle's center may go anywhere outside the grown bar. | The black line is the vehicle's radius. |
| 3 of 7 | Way 1 moves every corner away from the center, which scales the bar. Its ends move by 0.39, but its long sides by only 0.08. | Compare the orange border at the ends with that along the long sides. |
| 4 of 7 | So a vehicle whose center is just outside the scaled bar hits the real one. | The red vehicle overlaps the bar by most of its radius. |
| 5 of 7 | Way 2 moves every edge outward by 0.4. Now the vehicle only just touches the bar. | The blue border has the same width on every side. |
| 6 of 7 | Way 2 also works for an obstacle with a corner that points inward. | The vehicle touches both edges of the inward corner at once. |
| 7 of 7 | To grow obstacles for a vehicle, move their edges: fcn_MapGen_polytopesExpandEvenly. | Way 1's shape lies inside way 2's. With corners that point inward, use fcn_MapGen_polytopesExpandEvenlyForConcave instead. |

## The idea

Planning a path for a point is much easier than for a vehicle with a size. If every obstacle is first grown by the vehicle's radius, a path for the vehicle's center that stays outside the grown obstacles keeps the whole vehicle clear. That only holds if every edge moves outward by the full radius. Scaling an obstacle about its center moves far edges a lot and near edges only a little.

```matlab
grown = fcn_MapGen_polytopesExpandEvenly(obstacles, vehicleRadius);            % no inward corners
grown = fcn_MapGen_polytopesExpandEvenlyForConcave(obstacles, vehicleRadius);  % any shape
```

## The last panel

![The last panel of the demo: grow obstacles by the size of the vehicle](../Images/DemoExplanation_expandObstacles_lastPanel.png)

## Try this

- Change `barWidth = 0.8` to `barWidth = 4`: a square: now the two ways are much closer, but way 1 still falls short.
- Change `vehicleRadius = 0.4` to `vehicleRadius = 0.7`: a larger vehicle, and a larger difference.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_polytopesExpandEvenly.m`, `script_test_fcn_MapGen_polytopesExpandEvenlyForConcave.m`.
