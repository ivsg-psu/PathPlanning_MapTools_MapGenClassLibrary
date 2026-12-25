# Design: the 13 MapGen demos

*What each demo shows, all its panels in one picture, what happened to the older demos, and what Claude found on the way. Written 2026-12-25 for Sean's review (W008; decisions D015, D016, D017).*

**Status:** BUILT and tested hidden (section 5). Sean gave feedback on 2026-12-25 at 2:31 AM (change log).

## Review now

**(Claude to user)**
- **T002, the stories and wording** (about 15 minutes): the pictures in section 2, or the demos themselves. Steps: "Tests for the user", below. Start with demo 1: the others are written the same way.
- **Demo 11 has changed** (B017, section 4.2): panels 4 to 6 have new lines, and panel 5 a new text.
- **Demo 6 has changed** (B015, section 4.2): way 1 is now worked out in the demo, and way 2 is `fcn_MapGen_polytopesExpandEvenly`.

## 1. What it is for

A new user learns MapGen from its demos. Each one tells one story as panels in one figure: a goal, a setup, the steps, and a summary. `script_demo_MapGen` opens a menu of them. The rules are the IVSG template's: `Documents/Documentation_Templates_DemoScripts.md` in the Templates repo. Each demo also has a file that explains it, linked in section 2.

## 2. The demos

In each picture, "3.4" is panel 3, step 4. Animations show their first, middle and last step. The pictures are drawn without the figure's buttons, which a hidden run cannot show.

### 2.1 Demo 1: build an obstacle map from scattered points
`script_demo_MapGen_buildMap` · [explanation](Documentation_MapGen_DemoExplanation_buildMap.md)

![All panels of demo 1](../Images/Demos_buildMap_allPanels.png)

### 2.2 Demo 2: compare five ways of scattering seed points
`script_demo_MapGen_compareSeedPoints` · [explanation](Documentation_MapGen_DemoExplanation_compareSeedPoints.md)

![All panels of demo 2](../Images/Demos_compareSeedPoints_allPanels.png)

### 2.3 Demo 3: make a map that repeats without seams
`script_demo_MapGen_tileMap` · [explanation](Documentation_MapGen_DemoExplanation_tileMap.md)

![All panels of demo 3](../Images/Demos_tileMap_allPanels.png)

### 2.4 Demo 4: let the obstacles of a map move
`script_demo_MapGen_movingMap` · [explanation](Documentation_MapGen_DemoExplanation_movingMap.md)

![All panels of demo 4](../Images/Demos_movingMap_allPanels.png)

### 2.5 Demo 5: shrink cells into obstacles, in three ways
`script_demo_MapGen_shrinkObstacles` · [explanation](Documentation_MapGen_DemoExplanation_shrinkObstacles.md)

![All panels of demo 5](../Images/Demos_shrinkObstacles_allPanels.png)

### 2.6 Demo 6: grow obstacles by the size of the vehicle
`script_demo_MapGen_expandObstacles` · [explanation](Documentation_MapGen_DemoExplanation_expandObstacles.md)

![All panels of demo 6](../Images/Demos_expandObstacles_allPanels.png)

### 2.7 Demo 7: measure how crowded a map is
`script_demo_MapGen_measureMap` · [explanation](Documentation_MapGen_DemoExplanation_measureMap.md)

![All panels of demo 7](../Images/Demos_measureMap_allPanels.png)

### 2.8 Demo 8: load a stored test map
`script_demo_MapGen_loadStoredMaps` · [explanation](Documentation_MapGen_DemoExplanation_loadStoredMaps.md)

![All panels of demo 8](../Images/Demos_loadStoredMaps_allPanels.png)

### 2.9 Demo 9: allow for the error of a vehicle's sensor
`script_demo_MapGen_sensorErrorBubble` · [explanation](Documentation_MapGen_DemoExplanation_sensorErrorBubble.md)

![All panels of demo 9](../Images/Demos_sensorErrorBubble_allPanels.png)

### 2.10 Demo 10: repair an outline that crosses itself
`script_demo_MapGen_repairSelfIntersection` · [explanation](Documentation_MapGen_DemoExplanation_repairSelfIntersection.md)

![All panels of demo 10](../Images/Demos_repairSelfIntersection_allPanels.png)

### 2.11 Demo 11: find the paths midway between obstacles
`script_demo_MapGen_voronoiBetweenObstacles` · [explanation](Documentation_MapGen_DemoExplanation_voronoiBetweenObstacles.md)

![All panels of demo 11](../Images/Demos_voronoiBetweenObstacles_allPanels.png)

### 2.12 Demo 12: cut overlapping obstacles into separate pieces
`script_demo_MapGen_flattenOverlaps` · [explanation](Documentation_MapGen_DemoExplanation_flattenOverlaps.md)

![All panels of demo 12](../Images/Demos_flattenOverlaps_allPanels.png)

### 2.13 Demo 13: predict how much of a map is free
`script_demo_MapGen_predictFreeSpace` · [explanation](Documentation_MapGen_DemoExplanation_predictFreeSpace.md)

![All panels of demo 13](../Images/Demos_predictFreeSpace_allPanels.png)

## 3. What happened to the older demos

Sean's decision D017: remove what a new demo covers. Git keeps every removed text (the last commit that holds them is d9c7cdf).

### 3.1 The 11 scripts that were in `DemoScripts/`

| Old script | Now |
|---|---|
| `script_demo_compare_random_normal_to_halton` | removed; demo 2 |
| `script_demo_comparisonOfPolytopeExpansionMethods` | removed; demo 6 |
| `script_demo_fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` | removed; demo 11 |
| `script_demo_fcn_MapGen_polytopesFlattenMap` | removed; demo 12. Its two checks (23 and 12 polytopes) are now in the function's test script |
| `script_demo_fcn_MapGen_polytopesPredictUnoccupancyRatio` | removed; demo 13 |
| `script_demo_fcn_MapGen_polytopesShrinkToGapSize` | removed; demo 5 |
| `script_demo_fcn_MapGen_ugvSensorError` | removed; demo 9. Its contour plot of the error over a whole area is not repeated |
| `script_demo_fcn_MapGen_ugvSensorErrorBubble` | removed; demo 9 |
| `script_demo_removalOfSelfIntersection` | removed; demo 10 |
| `script_demo_fcn_MapGen_polytopesPredictLengthCostRatio` | moved to `Functions/SCRIPTS_comeBackLater/`, beside its unfinished function |
| `script_demo_fcn_MapGen_snapInteriorPointToVertex` | moved to `Functions/SCRIPTS_comeBackLater/`, beside its unfinished function |

### 3.2 The sections of `script_demo_MapGen.m` after its menu

| Old section | Now |
|---|---|
| Step-by-step construction; typical generation of polytopes | removed; demo 1 |
| Polytopes from pseudo-random sources; many sets from the Halton set | removed; demo 2 |
| A Voronoi tiling that is a true tile | removed; demo 3 |
| Time-dependent generation (three sections, all switched off) | removed; demo 4. The two animated GIFs of the README were made by these sections: they stay, but the code that made them is only in git now |
| Shrinking to a radius; how shrinking changes statistics; shrinking one polytope | removed; demo 5 |
| Expanding one polytope; expanding many | removed; demo 6 |
| Polytope field statistics | removed; demo 7 |
| Points in a box; plotting; centroid and area; filling fields; several tilings on one map; trimming to a box; `polytopeMapGen`; `generatePolysFromName`; removing tight vertices | kept, under "Short examples of functions that no demo above shows". They are off by default (`flagShowShortExamples = false`), so that the script ends when the menu closes |

## 4. What Claude found on the way

### 4.1 Fixed (D016)

| Bug | What was wrong | Now |
|---|---|---|
| B001 | 7 old demos stopped with an error | 6 are replaced by new ones; the seventh, length-cost ratio, is beside its unfinished function |
| B002 | `script_demo_MapGen` stopped partway | it runs to its end, with the menu, and with the short examples |
| B006 | `fcn_MapGen_polytopesFlattenMap` failed for overlapping polytopes, or without a figure number | works. The method is new: repeated cutting of triangles counted some costs twice, in tests by up to the cost of a whole area, and once took 46 s. Now the polytopes are cut into regions first (0.3 s, exact) |
| B007 | `fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` cleared its figure after drawing | the figure shows the diagram and the obstacles |
| B008 | `fcn_MapGen_polytopesRadiusDistributions` stopped with a figure number, and took minutes | works, with the same answers (to 13 digits), about 40 times faster |

### 4.2 Fixed after the merge (D018, 2026-12-25)

- **B012: the function that crops cells to a box often fails.** `fcn_MapGen_generatePolysFromVoronoiAABB` stops, or leaves part of the box uncovered, for many sets of seed points: of 200 random sets, 162 with 10 points, 105 with 25, 63 with 50, and 44 with 100. The maps made by `fcn_MapGen_generatePolysFromSeedGeneratorNames` can fail in the same way. The tiling function does not. Most failures are errors; in 7 of the 800 maps, part of the box was left uncovered with no error. **Now:** no failure and no gap in the same 800 maps, by a new way to crop a cell (`fcn_MapGen_verticesCropCellToAABB`).
- **B013: the sensor error bubble ignores distance.** `fcn_MapGen_ugvSensorErrorBubble` uses the obstacle's side lengths as its distance. At 500 m, its bubble is 0.08 m where 0.40 m is right. **Now:** it uses each corner's distance and direction from the sensor. Demo 9 still makes its own bubbles, since its settings let the reader change the errors, and the function has one fixed set.
- **B014: some starts and finishes are not on the map.** `fcn_MapGen_loadTestMap` returns them in longitude and latitude for maps 4 and 5, and for one pair of map 6. **Now:** they are in the coordinates of their map.
- **B015: `fcn_MapGen_polytopesExpandEvenly` does not expand evenly.** It scales. Growing a 4 x 0.8 bar by 0.4 moves its long sides by only 0.08, so a planner that relies on it can hit the obstacle. **Now:** every edge moves by the whole distance.
- **B016: a polytope with its corners listed clockwise got a wrong center and wrong radii** (D020). `fcn_MapGen_polytopesFillFieldsFromVertices` used the average of the corners as the center. **Now:** the center is the true one for either order, and agrees with MATLAB's own `centroid`.
- **B017: demo 11 kept a line that cut through the tip of the triangle** (found by Sean, D020). The demo dropped only lines whose start, middle or end was in an obstacle. **Now:** it keeps a line only if it runs between points of two different obstacles. MATLAB's `polyshape` finds none of the 219 lines kept inside an obstacle. The points are also closer together (0.2), so the roads are smoother, and the dead end beside the L-shape is gone.
- **A sweep for more faults of this kind** (D021): every function that returns polytopes was called with several kinds of input, and each field compared with the corners, worked out without MapGen. It found three faults, all fixed:
  - **B018:** in stored map 1, the centers of 20 obstacles were 1.5 below the obstacles.
  - **B019:** `fcn_MapGen_polytopesIncreaseVertexCount` lost corners (the area changed for 73 of 80 polytopes), and left the side lengths and radii out of date. Demo 11 uses this function.
  - **B020:** at coordinates like UTM meters, rounding made centers wrong by up to 0.2 of the obstacle's size.

## 5. How it was checked

All in hidden runs, on 2026-12-25, MATLAB R2025b, with the newest libraries (DebugTools_2026_12_24, PathClass_v2026_06_01, GeometryClass_v2026_06_01) in a fresh install:
- Every demo: plays from start to end twice, prints nothing (three announce a slow step in one line), opens one figure, labels every panel with its number, draws every panel backwards and forwards with the plot in the same place, and has no Code Analyzer messages.
- The main demo: the menu ran all 13 demos and closed; a second run went through the short examples to the end.
- Every change suggested under "Try this" in the explanation files was run.
- The full test suite: 860 of 860 sections in 52 test scripts passed.

After the fixes of section 4.2 and the solid lines, the same day, on the repo itself with the same libraries: 886 of 886 sections in 53 test scripts passed (one new test was wrong in the first run; corrected and run again); the nine demos these changes touch played and passed the same checks.

After the fixes of B016 to B020: 898 of 898 sections in 53 test scripts passed; all 13 demos played and passed the same checks. The pictures of demo 11 changed, and one of demo 3, with the same content.

Not checked: how the demos look and feel on screen, with buttons, at normal speed.

## Plan

1. Sean reviews (T002). Claude changes what Sean asks for.
2. B012 to B015: done (D018). B016 and B017: done (D020). B018 to B020: done (D021).
3. Demos of the grid maps (`GridMapGen/`), once their functions have their new names (W009).

## Tests for the user

### T002: the stories and wording of the demos

Code has checked that everything opens and plays. This is about how it reads.
1. In MATLAB, open the repo's folder and run:
   ```
   script_demo_MapGen
   ```
2. Click demo 1 and let it play. Is the story clear to a student who has never seen a Voronoi diagram? Too fast, too slow?
3. Play demos 4 and 6 (an animation, and a safety lesson). Same questions.
4. Look at the menu: the 13 titles and their order.

Answer in the chat, for example "T002: demo 1 fine; demo 4 too fast; swap 7 and 8".

## Open questions

### Question list

(none)

## Change log

- 2026-12-25, Sean Brennan (D015, D016, D017; answers to Q014, Q015, Q016): all 13 demos; fix the five bugs; remove what is covered. Built unattended by Claude the same night.
- 2026-12-25, Sean Brennan (D018; answer to Q017): fix B012 to B015. Section 4.2 and demo 6 changed.
- 2026-12-25, Sean Brennan (T002, D019): "Many of the demos use dotted lines. These should be avoided": demos 7, 10 and 13 now have solid lines. Demo 6 needs clearer pictures of the vehicle and the obstacle, before and after: later (W015).
- 2026-12-25 12:08 PM, Sean Brennan (T002, D020): "demo 11 seems to have a bug where, in panel 5, it looks like there's a branch that goes through an obstacle that was kept. This is an error." Fixed: B017, section 4.2.
