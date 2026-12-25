# Demo: let the obstacles of a map move

*Script `DemoScripts/script_demo_MapGen_movingMap.m`; it shows `fcn_MapGen_generatePolysFromVoronoiAABBWithTiling` and `fcn_MapGen_polytopesShrinkEvenly`. Demo 4 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_movingMap
```
To open it at panel 3:
```
demoStartPanel = 3; script_demo_MapGen_movingMap
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | Make a map whose obstacles move, to test a planner that must react. | The orange obstacle is the one to follow. |
| 2 of 5 | Each of the 20 seed points gets its own velocity (the arrows show 2 s of motion). A point that leaves the box on one side comes back in on the other. | Fast and slow points are mixed, in all directions. |
| 3 of 5 (80 steps) | At each moment, a new map is made from where the seed points are. Watch the orange obstacle. | The obstacle's corners come and go as its neighbors change; when its seed point leaves the box, it comes back on the other side. |
| 4 of 5 | The orange obstacle's area over time. It ranges from 0.001 to 0.053 of the box. | The area changes without jumps, also when the obstacle moves to the other side of the box. |
| 5 of 5 | Moving the seed points moves the obstacles, with a gap between them at every moment. | Some obstacles have become thin slivers between their neighbors. The obstacles also change shape, because each one fills the space its neighbors leave. |

## The idea

The obstacles are not moved themselves. The seed points move, and at each moment a new map is made from them. So the obstacles can never run into each other, and there is always a gap between them.

```matlab
seedsNow = mod(startSeeds + velocities*t, 1);
tilePolytopes = fcn_MapGen_generatePolysFromVoronoiAABBWithTiling(seedsNow, [0 0 1 1], [1 1]);
obstacles = fcn_MapGen_polytopesShrinkEvenly(tilePolytopes, 0.025);
```

## The last panel

![The last panel of the demo: let the obstacles of a map move](../Images/DemoExplanation_movingMap_lastPanel.png)

## Try this

- Change `typicalSpeed = 0.06` to `typicalSpeed = 0.02`: a slow map, easier to follow.
- Change `followedSeed = 9` to `followedSeed = 3`: another obstacle to watch.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_generatePolysFromVoronoiAABBWithTiling.m`, `script_test_fcn_MapGen_polytopesShrinkEvenly.m`.
