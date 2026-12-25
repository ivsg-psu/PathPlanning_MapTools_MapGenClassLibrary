# Work queue: MapGenClassLibrary
**ID ledger: next Q014 · S001 · W014 · D015 · T002 · B012 · L002 · R001**
<!-- Kit v0.9. The priorities are cards (skill session-handoff, cards.md). The start-up hook shows the cards and the sections down to Item notes; keep what a new session must see above Item notes. Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
- **G1 MapGen follows the current IVSG template, so it installs, sets its path and tests the same way as the other IVSG libraries.** Done when: the migration is merged, Sean has judged the demo menu, and the demo scripts meet the template's demo-script rules.
- **G2 Every MapGen function and demo runs without error, so path-planning researchers can trust the maps it makes.** Done when: the full test suite and every script in `DemoScripts/` run to the end in a hidden run, with no false failures.
- **G3 MapGen's function names follow the IVSG naming rules without breaking any caller in other repos.** Done when: the `GridMapGen/` functions carry the `fcn_MapGen_` prefix and every known caller is updated.

## Names
- **MapGen**: this repo, MapGenClassLibrary: MATLAB code that builds polytope obstacle maps for testing path planners.
- **GridMapGen**: the `GridMapGen/` folder of this repo: grid (occupancy) maps; its functions are still named `fcn_GridMapGen_...`.
- **IVSG template**: the lab's standard repo layout and install code, kept in the Templates repo (`Errata_MATLAB_Templates`); its **bootstrap block** is the install code copied verbatim into `script_demo_MapGen.m`.
- **DemoScripts**: the folder of 11 demo scripts, started from the menu in `script_demo_MapGen.m`.
- **Hidden run**: Claude's test runs in a separate MATLAB with no figure windows (`matlab -batch ... -noFigureWindows`).
- **The kit**: Claude's shared rules and skills (`_Kit`), which answer requests from repos through the shared Requests folder.
- **BUG case**: a test case kept inside `if 1==0` because the function still fails on it.

## Priorities
*As of: 2026-12-24 23:37*

### #1 A new MapGen release carries the fixes that three other repos asked for
*Five requests from four repos were taken on 2026-12-24 (decisions D011 to D014). The fixes, the newer install code and the release notes are on the branch `claude/2026-12-24-mailbox-fixes`; the merge and the release are left.*
- **Status:** Now
- **Goal:** G2
- **What:** Merge the branch, then make the GitHub release MapGenClass_v2026_12_24. It answers REQ_BoundedAStar_W014, REQ_DebugTools_W055, REQ_HighSpeedSteadyState_W009, REQ_HighSpeedSteadyState_W013 and REQ_VertexSkeleton_W037.
- **Why:** The other repos get MapGen only through a release, and the last one (November 2025) does not install PathClass and stops at random on small maps.
- **How:** Sean merges the pull request, then drafts the release with the notes Claude posts (the same text is in README.md, "Major release versions").
- **Then:** Claude adds Done and Check lines to the five receipts, and closes this card.
- **Next by:** Sean
- **Next:** Merge the pull request of `claude/2026-12-24-mailbox-fixes`, then make the release.
- **Sean's part:** Light: one merge and one release, about 10 minutes.
- **Duration:** Sean 10 min, Claude 10 min afterwards
- **Can start:** now
- **As of:** 2026-12-24 23:37
- **ID:** W012

### #2 Sean has judged the demo menu's titles and order
*The main demo now opens a menu of the 11 demo scripts. A script checked that it runs; whether the titles and order make sense is a person's judgment.*
- **Status:** Now
- **Goal:** G1
- **What:** Run `script_demo_MapGen` once in Sean's own MATLAB and judge the demo menu: the 11 titles, their order, and the "not working yet" marks.
- **Why:** Titles and order are read by students; a test cannot judge whether they read well.
- **How:** The steps are in `Documents/Documentation_MapGenClassLibrary_templateMigration.md`, "Tests for the user".
- **Then:** Claude renames or reorders the menu entries Sean asks for.
- **Next by:** Sean
- **Next:** Run `script_demo_MapGen` in Sean's MATLAB, look at the menu, and say what to change (or "fine").
- **Sean's part:** Light: one demo run and a look, about 5 minutes.
- **Duration:** Sean 5 min, Claude 10 min afterwards
- **Can start:** now
- **As of:** 2026-12-15 01:59
- **ID:** T001

### #3 The GridMapGen functions carry the repo's prefix, with every caller updated
*Sean chose the new names `fcn_MapGen_grid...` (decision D008). Claude may not search other repos, so the rename waits until Sean names the repos that call these functions.*
- **Status:** Blocked
- **Goal:** G3
- **What:** Rename the 5 functions in `GridMapGen/` from `fcn_GridMapGen_...` to `fcn_MapGen_grid...`, with their test scripts.
- **Why:** The IVSG naming rule says each repo's functions carry its own prefix; two prefixes in one repo confuse users and the path.
- **How:** List every caller first (this repo, and each repo Sean names), rename with `git mv`, update callers and tests, run the GridMapGen tests hidden.
- **Then:** Callers in other repos are changed through change requests to those repos.
- **Next by:** Sean
- **Next:** Sean names the other repos that call `fcn_GridMapGen_...` functions (BoundedAStar is likely).
- **Sean's part:** Light: name the repos, about 5 minutes.
- **Duration:** Claude 1 h, Sean 5 min
- **Can start:** when Sean names the calling repos
- **Waits on:** Sean's list of calling repos (question Q007 was answered "Not sure yet")
- **As of:** 2026-12-15 01:59
- **ID:** W009

### #4 The 11 demo scripts meet the template's demo-script rules
*The demos were moved into `DemoScripts/` but not rewritten; 7 of them stop with errors (bug B001). Since template v1.6, demos play as panels in one figure, with a menu window and an explanation file each; this is what keeps MapGen at template v1.4 while the latest is v1.10 (decision D014).*
- **Status:** Now
- **Goal:** G1
- **What:** Rewrite the 11 scripts in `DemoScripts/` as panels (demo script v2.1), rename them `script_demo_MapGen_<topic>`, copy in the template's panel, menu and icon functions, and write one explanation file per demo. Then MapGen's template release line can say v1.10.
- **Why:** Students learn the library from the demos; the template's rules make each demo readable on its own, and the repo prefix keeps names consistent.
- **How:** Rework one demo first as a sample for Sean, then the rest; update the menu in `script_demo_MapGen.m`; run each hidden.
- **Then:** The menu's "not working yet" marks come off as demos are fixed.
- **Next by:** Sean
- **Next:** Sean OKs the renaming to `script_demo_MapGen_<topic>` and picks the demo to rework first.
- **Sean's part:** Light: a naming OK and a look at one sample demo, about 15 minutes.
- **Duration:** Claude 3 h (estimated before panels were asked for; likely more), Sean 15 min
- **Can start:** now
- **As of:** 2026-12-24 23:37
- **ID:** W008

## Someday
- W013 Move MapGen's callers of its old polytope-shrinking code to the VertexSkeleton library (`fcn_VSkel_*`, as a dependency), then retire the old copy (item 2 of request REQ_VertexSkeleton_W037; D011, 2026-12-24)
- W010 Per-file `IVSG template: <kind> vX.Y` lines — SHOULD 3. Moved here 2026-12-11 03:00: 27 of 44 functions still use the old varargin layout, so a "function v1.0" line would claim a match that is not there; the lines go in with the Name=Value conversion
- Name=Value options (both-form, KIT-D031); `fcn_MapGen_polytopeShrinkEvenly_FAST` underscore (C1); the demo's TO-DO list; fill `Documents/Documentation_MapGenClassLibrary_template.md`; the Geometry release has neither `fcn_geometry_findIntersectionOfSegments` (only in its TO_MOVE/OLD) nor `fcn_geometry_checkInputsToFunctions`, which two MapGen files name

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix moves to Next or Bugs.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- (none open; Q009, the goals, answered A 2026-12-15, D010)

### Tests to run
*T-step ranges and the design file they are in.*
- T001: card #2 above.

## Bugs (open)
*Full B-items are kept here until closed (skill debugging). Fixing them waits on Sean's OK, one at a time (B004 and B005 fixed 2026-12-11, D009).*
- B001 (found 2026-12-11 by Claude's hidden run; predates the migration, checked by rerunning with the old setup) Seven demo scripts in `DemoScripts/` stop with an error. Repro: `script_demo_MapGen`, then each script by name. Expected: each runs to the end. Actual: `compare_random_normal_to_halton` and `fcn_MapGen_polytopesShrinkToGapSize`: unrecognized field `linear_density_mean`; `fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` and `fcn_MapGen_polytopesPredictUnoccupancyRatio`: no function `fcn_MapGen_polytopesShrinkFromEdges`; `fcn_MapGen_polytopesFlattenMap`: `figNum` undefined; `fcn_MapGen_polytopesPredictLengthCostRatio`: `fcn_MapGen_statsPolytopes` line 370, "Unexpected results found in overlap calculations"; `removalOfSelfIntersection`: an assert fails. The menu marks these "not working yet".
- B002 (found 2026-12-11; predates the migration: the demo's own content, unchanged) `script_demo_MapGen` stops after its third demo figure: "Unrecognized function or variable 'trimmed_polytopes'". Expected: the demo runs to the end.
- B008 (found 2026-12-11 after the B004 fix; predates the migration) `fcn_MapGen_polytopesRadiusDistributions` with a figure number errors "Index in position 1 exceeds array bounds. Index must not exceed 21." (line 433, its plotting code). Before that it prints histogram objects to the screen (a missing `;`) and writes six `d_eff_*.fig` files into the current folder (`savefig`, line 434). Without a figure number it works but is slow (minutes for 21 polytopes: the loop at lines 362-385 steps every 0.2 offset, every 0.1 depth and every bin). Repro: BUG case 90001 in its test script.
- B006 (found 2026-12-11 by the W006 tests; predates the migration) `fcn_MapGen_polytopesFlattenMap`: without a figure number (none, `[]` or -1) it errors "Unrecognized function or variable 'figNum'" (line 145). Overlapping polytopes also fail: the plot errors because the triangles' cost is not numeric (set by a DEPRECATED function), the recursive call at line 290 passes no figure number, and the `overlapped_real_world_polys` fixture errors at line 237 (struct fields do not match). Works only for polytopes that do not overlap, with a figure number.
- B007 (found 2026-12-11 by the W006 tests; predates the migration) `fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` calls `clf` (line 184) after `voronoi` has drawn, so its figure ends up empty and the returned plot handles are deleted. No error. Smaller findings sit in the new test scripts' TO-DO lists (ugvSensorErrorBubble, the ugvSensorError header, RadiusDistributions writes `.fig` files into the current folder, polytopeShrinkEvenly_FAST needs a function now only in `DEPRECATED/`).

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L001 (Sean, 2026-12-11 02:05 and 02:09) "Please follow the template for questions like this one" / "Please post questions in clickable panels, with one option at end for "Other" being a textbox entry" → proposed layer: global (Questions from Claude). Why: at 2:05 AM Claude posted Q003–Q006 only as text (KIT-D008 shape plus the design file) and no clickable panel, though the global rule says "Clickable, always". The design file and the clickable panel both carry the question, with the same letters. (AskUserQuestion adds the "Other" textbox itself.)

## Item notes
*The old priority lines, word for word, kept at the move to cards (2026-12-15).*
- **W003:** - W003 (Blocked) Migrate to IVSG template release v1.4 (MG1–MG10, `Documents/Documentation_MapGenClassLibrary_templateMigration.md` section 3; takes in W002 and W004) — done when: merged into main — links: D004–D007. Built and tested hidden on `claude/2026-12-11-mapgen-template-v1.4`; Blocked on Sean: the merge. No failure new to the migration (section 6 of the doc)
- **B001/B002, B006–B008:** - B001/B002, B006–B008 (Sean light) Older bugs found by the hidden runs and the new W006 tests (see Bugs): fix with Sean's OK, one at a time (B004 and B005 fixed 2026-12-11, D009)
- **W009:** - W009 (Blocked) Rename the 5 `GridMapGen/` functions `fcn_GridMapGen_...` to `fcn_MapGen_grid...` (D008), every caller listed first — Blocked on Sean: which other repos call them (Claude may not search outside this repo; BoundedAStar is likely). Q007 answered "C: Not sure yet" (2026-12-11 ~02:53): Sean checks
- **W011:** - W011 (Blocked) Waiting on _Kit: REQ_MapGenClassLibrary_W011 (B003: the template's gcf assert fails at random in hidden runs) — Blocked on the kit's answer. Taken as Kit W079 (2026-12-11 03:00); the kit forwards the template part to Templates
- **W008:** - W008 (Sean light) Bring the 11 demo scripts up to the demo-script v1.0 rules (one figure, titled, narrated steps); rename them `script_demo_MapGen_<topic>`
- **T001:** - T001 (after W003 is merged): `Documents/Documentation_MapGenClassLibrary_templateMigration.md`, "Tests for the user"
- **Blocked section:** - W003: Sean's merge. W009: the list of other repos that call `fcn_GridMapGen_...`.

## Done (last two weeks)
- [x] B009 `fcn_MapGen_loadTestMap` found its stored maps only from the repo root. Cause: it looked in `pwd`. Fix: it looks beside its own file. Guard: TEST case 20011, all 9 maps from the temp folder (claude/2026-12-24-mailbox-fixes, 2026-12-24)
- [x] B010 `fcn_MapGen_statsPolytopes` stopped at random on small or sparse maps, and counted a missed sample line as one hit. Cause: a miss was returned as polytope ID 0. Fix: a miss is an empty list, counted as 0 (D012); lines stay inside maps too short for the margins. Guard: TEST cases 20001 to 20003, 40 seeds each (claude/2026-12-24-mailbox-fixes, 2026-12-24)
- [x] B011 `fcn_MapGen_loadTestMap` stopped for maps 6 and 8 with a boundary. Cause: the boundary and the stored map had different fields. Guard: TEST case 20010, maps 5 to 9 with a boundary (claude/2026-12-24-mailbox-fixes, 2026-12-24)
- [x] W003 MapGen on IVSG template release v1.4 (bootstrap block, `dependencies.json`, `DemoScripts/` with a menu, README facts, seedMap check fix, new tests): merged into main by Sean as pull request #11 (3ba598b), with #10 (a78c026) (card closed 2026-12-15)
- [x] W011 and B003 Hidden test runs no longer fail on the random figure jump: the kit's skill now says to judge a figure by its handle, Templates answered with test script v1.2 (kit request W087, Taken receipt written), and `script_test_fcn_MapGen_loadTestMap` and `script_test_fcn_MapGen_generatePolysFromSeedGeneratorNames` check each case's own figure; both passed 3 of 3 hidden runs (21/21 each). Case 20005's old check passed only by accident and now checks that nothing is drawn (claude/2026-12-15-work-queue-cards, 2026-12-15)
- [x] B004 PredictUnoccupancyRatio and RadiusDistributions read `experimental_linear_density_mean` (the field `fcn_MapGen_statsPolytopes` makes); 3 functions run again, their BUG cases are now DEMO/TEST/FAST cases. Note: their answers vary from run to run, since that field comes from 10 random sample lines; tests fix the seed with `rng(1)` (D009 ← Q008, 2026-12-11)
- [x] B005 `polytopesShrinkToGapSize` runs with a figure number (leftover old-style plot call removed; debug mode plots into `debug_figNum`); BUG case 90001 is now TEST case 20003 (D009 ← Q008, 2026-12-11)
- [x] W006 Test scripts for the 9 functions that had none (MUST 2): all 9 pass in a hidden run, outside their BUG cases; 4 of the functions are broken (B004–B007), and those cases wait under BUG in `if 1==0` (claude/2026-12-11-mapgen-template-v1.4, 2026-12-11)
- [x] W007 `fcn_MapGen_plotPolytopes` names its axes by handle (MUST 11), new TEST case 20001; its test passed 3 of 3 hidden runs (claude/2026-12-11-mapgen-template-v1.4, 2026-12-11)
- [x] W004 seedMap input check fixed, with test case 20008 (on `claude/2026-12-11-mapgen-template-v1.4`, 2026-12-11; D003 ← Q002, REQ_DebugTools_W046)
- [x] W002 README facts fixed, inside W003 as MG9 (2026-12-11)
- [x] W005 Answer the kit's first-hour survey (REQ__Kit_W064): receipt Done in the kit's mailbox (2026-12-11 02:15)
- [x] W001 Fill in CLAUDE.md Purpose, Commands, Layout (526d596, 2026-12-10; D002 ← Q001)
- 2026-12-10 Project set up from Claude_BrennanStarterKit (core, matlab).
