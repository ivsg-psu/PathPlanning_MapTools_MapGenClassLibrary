# Demo: load a stored test map

*Script `DemoScripts/script_demo_MapGen_loadStoredMaps.m`; it shows `fcn_MapGen_loadTestMap`. Demo 8 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_loadStoredMaps
```
To open it at panel 3:
```
demoStartPanel = 3; script_demo_MapGen_loadStoredMaps
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 5 | Get a map to test on, without making one first. | This is map 9. |
| 2 of 5 | One call loads a map by its number. This is map 1: polytopes = fcn_MapGen_loadTestMap(1); | The two long obstacles leave a canyon between them. |
| 3 of 5 (9 steps) | The 9 stored maps, in order. | Maps 2 to 6 come from flood plains, and their obstacles have inward corners. |
| 4 of 5 (5 steps) | A second input of 1 puts a boundary around maps 5 to 9 (black): polytopes = fcn_MapGen_loadTestMap(5, 1); | The boundary goes around all the obstacles. |
| 5 of 5 | 9 maps are ready to load, from 3 to 51 obstacles each. | Map 2 has only 3 obstacles, but large ones. The boundary is the first polytope, and it lies around all the others: do not treat it as an obstacle. |

## The idea

To compare two planners, both must be run on the same maps. These nine are stored with MapGen, or made in the same way each time, and load from any folder. The function also gives places to start and finish. For maps 4 and 5, and one pair of map 6, those are not yet in the map's own coordinates (MapGen's bug B014).

```matlab
polytopes = fcn_MapGen_loadTestMap(5);        % map 5
polytopes = fcn_MapGen_loadTestMap(5, 1);     % map 5, with its boundary first in the list
```

## The last panel

![The last panel of the demo: load a stored test map](../Images/DemoExplanation_loadStoredMaps_lastPanel.png)

## Try this

- Change `secondsPerMap = 2.5` to `secondsPerMap = 5`: more time for each map.
- Change `mapsWithBoundary = 5:9` to `mapsWithBoundary = 8`: only map 8's boundary.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_loadTestMap.m`.
