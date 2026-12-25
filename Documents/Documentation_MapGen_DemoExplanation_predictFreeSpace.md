# Demo: predict how much of a map is free

*Script `DemoScripts/script_demo_MapGen_predictFreeSpace.m`; it shows `fcn_MapGen_polytopesPredictUnoccupancyRatio`. Demo 13 in the menu of `script_demo_MapGen`.*

## How to run it

After `script_demo_MapGen` has run once (it sets the path), type:
```
script_demo_MapGen_predictFreeSpace
```
To open it at panel 4:
```
demoStartPanel = 4; script_demo_MapGen_predictFreeSpace
```

## Panel by panel

| Panel | What it shows | What to notice |
|---|---|---|
| 1 of 6 | Know how much of a map is free to drive in before making it. | The gap here is 0.08. |
| 2 of 6 (5 steps) | The same obstacles, with a wider gap each time. | The free space grows quickly at first, then more slowly. |
| 3 of 6 | Around each obstacle, the free space is a strip half a gap wide (green). So the first prediction is: half the gap, times the length of all the edges. | The strips of two neighbors together fill the gap between them. |
| 4 of 6 | That leaves out a small piece at every corner (orange). The second prediction adds those. | The orange pieces are where the strips of one obstacle do not meet. |
| 5 of 6 | The free space, measured and predicted, for each gap. | Both predictions start out right, and fall behind as the gap grows. |
| 6 of 6 | At the narrowest gap, the predictions are off by 0.7% and 0.2% of the box (without and with corners); at the widest, by 40% and 17%. | Look at the last map of panel 2: some obstacles have almost vanished. Trust them for narrow gaps only. As obstacles shrink, their short edges vanish, and the predictions come out too low. |

## The idea

Making and measuring a map takes time. If the free space can be told from the edges alone, many maps can be compared quickly. The prediction starts from the obstacles after shrinking: half the gap times the length of their edges, plus a small piece at every corner. When obstacles shrink so far that edges disappear, the space those edges left behind is no longer counted.

```matlab
estimates = fcn_MapGen_polytopesPredictUnoccupancyRatio(tiledPolytopes, obstacles, gapSize);
estimates.A_unocc_meas                           % measured
estimates.A_unocc_est_perim                      % from the edges
estimates.A_unocc_est_parallelograms_and_kites   % from the edges and corners
```

## The last panel

![The last panel of the demo: predict how much of a map is free](../Images/DemoExplanation_predictFreeSpace_lastPanel.png)

## Try this

- Change `gapSizes = [0.02 0.05 0.08 0.11 0.14]` to `gapSizes = [0.01 0.02 0.03 0.04 0.05]`: narrow gaps only: the predictions follow the measured values closely.
- Change `secondsPerGap = 1.2` to `secondsPerGap = 3`: more time for each map.

## Where it is tested

In `Functions/`: `script_test_fcn_MapGen_polytopesPredictUnoccupancyRatio.m`.
