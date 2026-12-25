# Demo: repair an outline that crosses itself

*Script `DemoScripts/script_demo_MapGen_repairSelfIntersection.m`; it shows `fcn_MapGen_polytopeFindSelfIntersections`, `fcn_MapGen_polytopeProjectVerticesOntoWalls` and `fcn_MapGen_polytopeRemoveColinearVertices`. Demo 10 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_repairSelfIntersection
```
To open it at panel 3:
```
demoStartPanel = 3; script_demo_MapGen_repairSelfIntersection
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | Turn this outline into a proper obstacle. It crosses itself, so its inside is unclear. | Is the small triangle at the top part of the obstacle? |
| 2 of 6 | The outline goes through its 5 corners in order. The green dot is inside the part to keep. | The line from corner 2 to corner 3 crosses the line from corner 4 to corner 5. |
| 3 of 6 | Find where the outline crosses itself. Here, that is 1 place. | The crossing is not one of the outline's own corners. |
| 4 of 6 | Look from the green dot toward every point. Keep the first place where each line of sight meets the outline. What lies behind it is cut off. | Two lines of sight end before they reach their corner, at the first wall they meet. |
| 5 of 6 | Of the 8 points kept, remove repeats and points in the middle of an edge. 4 corners are left. | Four of the eight points are not circled: two repeats, and two in the middle of an edge. |
| 6 of 6 | The repaired obstacle has 4 corners and an area of 0.833. | The repaired outline uses the crossing as a corner. The part above the crossing is gone. A green dot placed there would keep that part instead. |

## The idea

Many planners and geometry tools give wrong answers for an outline that crosses itself, because "inside" is not defined for it. Looking from one point that is surely inside settles the question: everything up to the first wall belongs to the obstacle, and everything behind it does not.

```matlab
withCrossings = fcn_MapGen_polytopeFindSelfIntersections(outline);
seenPoints = fcn_MapGen_polytopeProjectVerticesOntoWalls(insidePoint, withCrossings, ...
    withCrossings(1:end-1,:), withCrossings(2:end,:));
repairedCorners = fcn_MapGen_polytopeRemoveColinearVertices(seenPoints);
```

## The last panel

![The last panel of the demo: repair an outline that crosses itself](../Images/DemoExplanation_repairSelfIntersection_lastPanel.png)

## Try this

- Change `insidePoint = [0.5 0.5]` to `insidePoint = [0.2 0.8]`: another point in the same part gives the same result.
- Change `outline = [0 0; 1 0; 0.5 1.5; 1 1; 0 1; 0 0]` to `outline = [0 0; 1 0; 0.3 1.5; 1 1; 0 1; 0 0]`: the crossing moves to the left, and the repaired obstacle gets smaller.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_polytopeFindSelfIntersections.m`, `script_test_fcn_MapGen_polytopeProjectVerticesOntoWalls.m`, `script_test_fcn_MapGen_polytopeRemoveColinearVertices.m`.
