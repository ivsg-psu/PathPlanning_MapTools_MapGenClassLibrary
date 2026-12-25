# Demo: cut overlapping obstacles into separate pieces

*Script `DemoScripts/script_demo_MapGen_flattenOverlaps.m`; it shows `fcn_MapGen_polytopesFlattenMap`. Demo 12 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_flattenOverlaps
```
To open it at panel 4:
```
demoStartPanel = 4; script_demo_MapGen_flattenOverlaps
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | Let a planner look up what it costs to drive through any place on this map. | Three areas, none of which blocks the way completely. |
| 2 of 5 | Three areas that overlap, with costs 0.2, 0.3 and 0.4. Where they overlap, a place belongs to two or three areas at once, so its cost is not clear. | In the middle, all three areas overlap. |
| 3 of 5 | Cut the areas where they overlap, and add up the costs there. Darker costs more. | The darkest part costs 0.2 + 0.3 + 0.4 = 0.9. |
| 4 of 5 | Split every part into triangles, 24 in all. Triangles have no inward corners, and many planners need that. | No triangle crosses a colored outline, so each has one cost. |
| 5 of 5 | 3 overlapping areas became 24 separate pieces. | The two sums agree. Area times cost adds up to 13.624 before and 13.624 after, so nothing was lost or counted twice. |

## The idea

A map can hold areas that cost something to cross without blocking the way: mud, grass, a slope. Where they overlap, a planner must not have to work out which areas a place belongs to. After flattening, every place is in one piece only, with the right cost, and every piece is a triangle.

```matlab
pieces = fcn_MapGen_polytopesFlattenMap(areas);
```

## The last panel

![The last panel of the demo: cut overlapping obstacles into separate pieces](../Images/DemoExplanation_flattenOverlaps_lastPanel.png)

## Try this

- Change `costs = [0.2 0.3 0.4]` to `costs = [0.1 0.1 0.8]`: the triangle now stands out in every part it covers.
- Change `secondsPerStep = 4` to `secondsPerStep = 8`: more time for each panel.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_polytopesFlattenMap.m`.
