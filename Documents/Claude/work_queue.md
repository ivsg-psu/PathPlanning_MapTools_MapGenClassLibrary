# Work queue: MapGenClassLibrary   (updated 2026-12-11)
Next IDs: Q009 · S001 · W012 · D010 · T002 · B009 · L002 · R001
<!-- Kit v0.9. Read at session start by the startup hook (first ~120 lines), so keep the important parts near the top and the file under ~150 lines. Claude updates the ID ledger in the same edit that assigns an ID. -->

## Now
*What Claude is actively doing; at most two items, each with what "done" looks like.*
- 

## Priorities
*W- and T-items, highest first, grouped High / Medium / Low / Someday. Open items only, redrawn after each finished item; a finished item moves to "Finished" below, newest first (`- [x] W031 Title (commit, date)`), never dropped. Format: `- [ ] W### (<tag>) Title — done when: … — links: Q/D/B IDs`, the tag saying who the item needs (Kit W072): **Blocked** (the item ends with why and on whom), **<User> heavy** (much interaction), **<User> light** (a few questions), **Unattended** (can run while the user is away); `<User>` is the user's first name (`Sean light`). Tags never reorder the list.*
### High
- [ ] W003 (Blocked) Migrate to IVSG template release v1.4 (MG1–MG10, `Documents/Documentation_MapGenClassLibrary_templateMigration.md` section 3; takes in W002 and W004) — done when: merged into main — links: D004–D007. Built and tested hidden on `claude/2026-12-11-mapgen-template-v1.4`; Blocked on Sean: the merge. No failure new to the migration (section 6 of the doc)
- [ ] B001/B002, B006–B008 (Sean light) Older bugs found by the hidden runs and the new W006 tests (see Bugs): fix with Sean's OK, one at a time (B004 and B005 fixed 2026-12-11, D009)
### Medium
- [ ] W009 (Blocked) Rename the 5 `GridMapGen/` functions `fcn_GridMapGen_...` to `fcn_MapGen_grid...` (D008), every caller listed first — Blocked on Sean: which other repos call them (Claude may not search outside this repo; BoundedAStar is likely). Q007 answered "C: Not sure yet" (2026-12-11 ~02:53): Sean checks
- [ ] W011 (Blocked) Waiting on _Kit: REQ_MapGenClassLibrary_W011 (B003: the template's gcf assert fails at random in hidden runs) — Blocked on the kit's answer. Taken as Kit W079 (2026-12-11 03:00); the kit forwards the template part to Templates
### Low
- [ ] W008 (Sean light) Bring the 11 demo scripts up to the demo-script v1.0 rules (one figure, titled, narrated steps); rename them `script_demo_MapGen_<topic>`
### Someday
- [ ] W010 Per-file `IVSG template: <kind> vX.Y` lines — SHOULD 3. Moved here 2026-12-11 03:00: 27 of 44 functions still use the old varargin layout, so a "function v1.0" line would claim a match that is not there; the lines go in with the Name=Value conversion
- [ ] Name=Value options (both-form, KIT-D031); `fcn_MapGen_polytopeShrinkEvenly_FAST` underscore (C1); the demo's TO-DO list; fill `Documents/Documentation_MapGenClassLibrary_template.md`; the Geometry release has neither `fcn_geometry_findIntersectionOfSegments` (only in its TO_MOVE/OLD) nor `fcn_geometry_checkInputsToFunctions`, which two MapGen files name

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix moves to Next or Bugs.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- 

### Tests to run
*T-step ranges and the design file they are in.*
- T001 (after W003 is merged): `Documents/Documentation_MapGenClassLibrary_templateMigration.md`, "Tests for the user"

## Blocked
- W003: Sean's merge. W009: the list of other repos that call `fcn_GridMapGen_...`.

## Bugs (open)
*Full B-items are kept here until closed (skill debugging).*
- B001 (found 2026-12-11 by Claude's hidden run; predates the migration, checked by rerunning with the old setup) Seven demo scripts in `DemoScripts/` stop with an error. Repro: `script_demo_MapGen`, then each script by name. Expected: each runs to the end. Actual: `compare_random_normal_to_halton` and `fcn_MapGen_polytopesShrinkToGapSize`: unrecognized field `linear_density_mean`; `fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` and `fcn_MapGen_polytopesPredictUnoccupancyRatio`: no function `fcn_MapGen_polytopesShrinkFromEdges`; `fcn_MapGen_polytopesFlattenMap`: `figNum` undefined; `fcn_MapGen_polytopesPredictLengthCostRatio`: `fcn_MapGen_statsPolytopes` line 370, "Unexpected results found in overlap calculations"; `removalOfSelfIntersection`: an assert fails. The menu marks these "not working yet".
- B002 (found 2026-12-11; predates the migration: the demo's own content, unchanged) `script_demo_MapGen` stops after its third demo figure: "Unrecognized function or variable 'trimmed_polytopes'". Expected: the demo runs to the end.
- B003 (found 2026-12-11; seen with the old setup too) `script_test_fcn_MapGen_loadTestMap` (cases 4–9, which ones varies by run) and `script_test_fcn_MapGen_generatePolysFromSeedGeneratorNames` (case 20004) fail `assert(isequal(get(gcf,'Number'),figNum))` in hidden runs (`matlab -batch -noFigureWindows`). Diagnosed 02:55 (probe `claudeRun_B003probe.m`): in hidden runs the current figure jumps back to an earlier figure at random after a map is loaded and plotted; the plot itself goes to figNum. A hidden-run effect, not a MapGen bug; the fix is a template choice, sent to the kit as W011. Not yet known whether it also happens in a normal MATLAB.
- B008 (found 2026-12-11 after the B004 fix; predates the migration) `fcn_MapGen_polytopesRadiusDistributions` with a figure number errors "Index in position 1 exceeds array bounds. Index must not exceed 21." (line 433, its plotting code). Before that it prints histogram objects to the screen (a missing `;`) and writes six `d_eff_*.fig` files into the current folder (`savefig`, line 434). Without a figure number it works but is slow (minutes for 21 polytopes: the loop at lines 362-385 steps every 0.2 offset, every 0.1 depth and every bin). Repro: BUG case 90001 in its test script.
- B006 (found 2026-12-11 by the W006 tests; predates the migration) `fcn_MapGen_polytopesFlattenMap`: without a figure number (none, `[]` or -1) it errors "Unrecognized function or variable 'figNum'" (line 145). Overlapping polytopes also fail: the plot errors because the triangles' cost is not numeric (set by a DEPRECATED function), the recursive call at line 290 passes no figure number, and the `overlapped_real_world_polys` fixture errors at line 237 (struct fields do not match). Works only for polytopes that do not overlap, with a figure number.
- B007 (found 2026-12-11 by the W006 tests; predates the migration) `fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` calls `clf` (line 184) after `voronoi` has drawn, so its figure ends up empty and the returned plot handles are deleted. No error. Smaller findings sit in the new test scripts' TO-DO lists (ugvSensorErrorBubble, the ugvSensorError header, RadiusDistributions writes `.fig` files into the current folder, polytopeShrinkEvenly_FAST needs a function now only in `DEPRECATED/`).

## Parked / Someday
- 

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L001 (Sean, 2026-12-11 02:05 and 02:09) "Please follow the template for questions like this one" / "Please post questions in clickable panels, with one option at end for "Other" being a textbox entry" → proposed layer: global (Questions from Claude). Why: at 2:05 AM Claude posted Q003–Q006 only as text (KIT-D008 shape plus the design file) and no clickable panel, though the global rule says "Clickable, always". The design file and the clickable panel both carry the question, with the same letters. (AskUserQuestion adds the "Other" textbox itself.)

## Done (last two weeks)
- [x] B004 PredictUnoccupancyRatio and RadiusDistributions read `experimental_linear_density_mean` (the field `fcn_MapGen_statsPolytopes` makes); 3 functions run again, their BUG cases are now DEMO/TEST/FAST cases. Note: their answers vary from run to run, since that field comes from 10 random sample lines; tests fix the seed with `rng(1)` (D009 ← Q008, 2026-12-11)
- [x] B005 `polytopesShrinkToGapSize` runs with a figure number (leftover old-style plot call removed; debug mode plots into `debug_figNum`); BUG case 90001 is now TEST case 20003 (D009 ← Q008, 2026-12-11)
- [x] W006 Test scripts for the 9 functions that had none (MUST 2): all 9 pass in a hidden run, outside their BUG cases; 4 of the functions are broken (B004–B007), and those cases wait under BUG in `if 1==0` (claude/2026-12-11-mapgen-template-v1.4, 2026-12-11)
- [x] W007 `fcn_MapGen_plotPolytopes` names its axes by handle (MUST 11), new TEST case 20001; its test passed 3 of 3 hidden runs (claude/2026-12-11-mapgen-template-v1.4, 2026-12-11)
- [x] W004 seedMap input check fixed, with test case 20008 (on `claude/2026-12-11-mapgen-template-v1.4`, 2026-12-11; D003 ← Q002, REQ_DebugTools_W046)
- [x] W002 README facts fixed, inside W003 as MG9 (2026-12-11)
- [x] W005 Answer the kit's first-hour survey (REQ__Kit_W064): receipt Done in the kit's mailbox (2026-12-11 02:15)
- [x] W001 Fill in CLAUDE.md Purpose, Commands, Layout (526d596, 2026-12-10; D002 ← Q001)
- 2026-12-10 Project set up from Claude_BrennanStarterKit (core, matlab).
