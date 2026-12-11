# Work queue: MapGenClassLibrary   (updated 2026-12-11)
Next IDs: Q007 · S001 · W011 · D009 · T002 · B004 · L002 · R001
<!-- Kit v0.9. Read at session start by the startup hook (first ~120 lines), so keep the important parts near the top and the file under ~150 lines. Claude updates the ID ledger in the same edit that assigns an ID. -->

## Now
*What Claude is actively doing; at most two items, each with what "done" looks like.*
- 

## Priorities
*W- and T-items, highest first, grouped High / Medium / Low / Someday. Open items only, redrawn after each finished item; a finished item moves to "Finished" below, newest first (`- [x] W031 Title (commit, date)`), never dropped. Format: `- [ ] W### (<tag>) Title — done when: … — links: Q/D/B IDs`, the tag saying who the item needs (Kit W072): **Blocked** (the item ends with why and on whom), **<User> heavy** (much interaction), **<User> light** (a few questions), **Unattended** (can run while the user is away); `<User>` is the user's first name (`Sean light`). Tags never reorder the list.*
### High
- [ ] W003 (Blocked) Migrate to IVSG template release v1.4 (MG1–MG10, `Documents/Documentation_MapGenClassLibrary_templateMigration.md` section 3; takes in W002 and W004) — done when: merged into main — links: D004–D007. Built and tested hidden on `claude/2026-12-11-mapgen-template-v1.4`; Blocked on Sean: the merge. No failure new to the migration (section 6 of the doc)
- [ ] B001/B002 (Sean light) Older demo bugs found by the hidden run (see Bugs): fix with Sean's OK, one at a time
### Medium
- [ ] W009 (Blocked) Rename the 5 `GridMapGen/` functions `fcn_GridMapGen_...` to `fcn_MapGen_grid...` (D008), every caller listed first — Blocked on Sean: which other repos call them (Claude may not search outside this repo; BoundedAStar is likely)
- [ ] W006 (Unattended) Test scripts for the 9 functions that have none (list in the migration doc section 4) — MUST 2
- [ ] W007 (Unattended) `fcn_MapGen_plotPolytopes`: 3 `set(gca/gcf, ...)` calls get an explicit handle — MUST 11
- [ ] B003 (Unattended) Figure-number asserts fail at random in two test scripts (see Bugs)
### Low
- [ ] W008 (Sean light) Bring the 11 demo scripts up to the demo-script v1.0 rules (one figure, titled, narrated steps); rename them `script_demo_MapGen_<topic>`
- [ ] W010 (Unattended) Per-file `IVSG template: <kind> vX.Y` lines in functions and test scripts — SHOULD 3
### Someday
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
- B003 (found 2026-12-11; seen with the old setup too) `script_test_fcn_MapGen_loadTestMap` (cases 4–9, which ones varies by run) and `script_test_fcn_MapGen_generatePolysFromSeedGeneratorNames` (case 20004) fail `assert(isequal(get(gcf,'Number'),figNum))` in hidden runs (`matlab -batch -noFigureWindows`). Not yet known whether they also fail in a normal MATLAB.

## Parked / Someday
- 

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L001 (Sean, 2026-12-11 02:05 and 02:09) "Please follow the template for questions like this one" / "Please post questions in clickable panels, with one option at end for "Other" being a textbox entry" → proposed layer: global (Questions from Claude). Why: at 2:05 AM Claude posted Q003–Q006 only as text (KIT-D008 shape plus the design file) and no clickable panel, though the global rule says "Clickable, always". The design file and the clickable panel both carry the question, with the same letters. (AskUserQuestion adds the "Other" textbox itself.)

## Done (last two weeks)
- [x] W004 seedMap input check fixed, with test case 20008 (on `claude/2026-12-11-mapgen-template-v1.4`, 2026-12-11; D003 ← Q002, REQ_DebugTools_W046)
- [x] W002 README facts fixed, inside W003 as MG9 (2026-12-11)
- [x] W005 Answer the kit's first-hour survey (REQ__Kit_W064): receipt Done in the kit's mailbox (2026-12-11 02:15)
- [x] W001 Fill in CLAUDE.md Purpose, Commands, Layout (526d596, 2026-12-10; D002 ← Q001)
- 2026-12-10 Project set up from Claude_BrennanStarterKit (core, matlab).
