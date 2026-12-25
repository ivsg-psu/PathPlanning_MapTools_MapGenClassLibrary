# Demo: grow obstacles by the size of the vehicle

*Script `DemoScripts/script_demo_MapGen_expandObstacles.m`; it shows `fcn_MapGen_polytopesExpandEvenly` and `fcn_MapGen_polytopesExpandEvenlyForConcave`. Demo 6 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_expandObstacles
```
To open it at panel 3:
```
demoStartPanel = 3; script_demo_MapGen_expandObstacles
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 7 | Plan a path that keeps a whole vehicle clear of an obstacle. A planner has a much simpler job if the vehicle is only a point. | The vehicle has a length and a width, and stands clear of the obstacle. |
| 2 of 7 (6 steps) | The vehicle can spin in place. Then its corners reach 0.89 m from its center. Growing every obstacle by that same distance is safe at any heading. | The black line, from the center to a corner, keeps its length as the vehicle turns. |
| 3 of 7 (5 steps) | A simpler problem. Shrink the vehicle to a point, and grow the obstacle, both together. | The left plot stays as it is. In the right plot, the vehicle loses exactly what the obstacle gains. |
| 4 of 7 (3 steps) | Check it. Move the vehicle toward the obstacle, with one corner in front. | The two plots give the same answer at all three places: clear, just touching, and hitting. |
| 5 of 7 (2 steps) | The price. The obstacle is grown for the worst heading, so at other headings, and at its corners, some free room is lost. The point is on the edge of the grown obstacle in both steps. | In the left plot there is still room between the vehicle and the obstacle. |
| 6 of 7 (5 steps) | The same works for an obstacle with a corner that points inward. | The inward corner of the grown obstacle stays sharp, too. |
| 7 of 7 | Grow the obstacles by the vehicle's size, then plan for a point: fcn_MapGen_polytopesExpandEvenly moves every edge by the same distance. | Left is what really happens; right is all the planner needs. With corners that point inward, use fcn_MapGen_polytopesExpandEvenlyForConcave instead. |

## The idea

Planning a path for a point is much easier than for a vehicle with a size. If every obstacle is first grown by the size of the vehicle, a path for the vehicle's center that stays outside the grown obstacles keeps the whole vehicle clear. How far to grow depends on how the vehicle can turn. A robot that can spin in place may have any heading, and the parts farthest from its center are its corners, so half its diagonal is the smallest distance that is always safe. Half of its length is not enough: a corner sticks out farther than that. The price is some lost room, since the vehicle is not always turned the worst way, and since the grown obstacle keeps sharp corners where rounded ones would do.

```matlab
growthDistance = hypot(vehicleLength, vehicleWidth)/2; % center to corner
grown = fcn_MapGen_polytopesExpandEvenly(obstacles, growthDistance);            % no inward corners
grown = fcn_MapGen_polytopesExpandEvenlyForConcave(obstacles, growthDistance);  % any shape
```

## The last panel

![The last panel of the demo: grow obstacles by the size of the vehicle](../Images/DemoExplanation_expandObstacles_lastPanel.png)

## Try this

- Change `growthDistance = hypot(vehicleLength, vehicleWidth)/2` to `growthDistance = max(vehicleLength, vehicleWidth)/2`: half the longer side: in panel 4, step 2, the vehicle hits although the point is not inside.
- Change `vehicleWidth = 0.8` to `vehicleWidth = 1.6`: a square vehicle: its corners reach farther, so the obstacle grows more.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_polytopesExpandEvenly.m`, `script_test_fcn_MapGen_polytopesExpandEvenlyForConcave.m`.
