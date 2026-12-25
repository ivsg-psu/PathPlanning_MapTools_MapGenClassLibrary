# Work queue: MapGenClassLibrary
**ID ledger: next Q023 · S001 · W020 · D023 · T003 · B021 · L003 · R001**
<!-- Kit v0.9. The priorities are cards (skill session-handoff, cards.md). The start-up hook shows the cards and the sections down to Item notes; keep what a new session must see above Item notes. Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
- **G1 MapGen follows the current IVSG template, so it installs, sets its path and tests the same way as the other IVSG libraries.** Done when: the migration is merged, Sean has judged the demo menu, and the demo scripts meet the template's demo-script rules.
- **G2 Every MapGen function and demo runs without error, so path-planning researchers can trust the maps it makes.** Done when: the full test suite and every script in `DemoScripts/` run to the end in a hidden run, with no false failures.
- **G3 MapGen's function names follow the IVSG naming rules without breaking any caller in other repos.** Done when: the `GridMapGen/` functions carry the `fcn_MapGen_` prefix and every known caller is updated.

## Names
- **MapGen**: this repo, MapGenClassLibrary: MATLAB code that builds polytope obstacle maps for testing path planners.
- **GridMapGen**: the `GridMapGen/` folder of this repo: grid (occupancy) maps; its functions are still named `fcn_GridMapGen_...`.
- **IVSG template**: the lab's standard repo layout and install code, kept in the Templates repo (`Errata_MATLAB_Templates`); its **bootstrap block** is the install code copied verbatim into `script_demo_MapGen.m`.
- **DemoScripts**: the folder of 13 demo scripts, started from the menu in `script_demo_MapGen.m`.
- **Hidden run**: Claude's test runs in a separate MATLAB with no figure windows (`matlab -batch ... -noFigureWindows`).
- **The kit**: Claude's shared rules and skills (`_Kit`), which answer requests from repos through the shared Requests folder.
- **BUG case**: a test case kept inside `if 1==0` because the function still fails on it.

## Priorities
*As of: 2026-12-25 14:18*

### #1 The 13 new demos are reviewed, merged and released
*Claude built 13 demos as panels with a menu window, fixed bugs B001, B002, B006, B007 and B008, and removed the older demos they cover (decisions D015 to D017). All tests pass in hidden runs. Merged as pull request #13. Sean gave feedback on 2026-12-25 at 2:31 AM (W015, W016) and 12:08 PM (B017, fixed). All fixes up to B020 are merged (pull request #15).*
- **Status:** Now
- **Goal:** G1
- **What:** Sean judges the stories, wording and pace of the demos (test T002). A release follows if Sean wants one.
- **Why:** Students learn the library from the demos; a test cannot judge whether a story reads well. All 13 are written in the same way, so a complaint about demo 1 probably holds for the others.
- **How:** `Documents/Documentation_MapGenClassLibrary_demos.md` has every panel of every demo in pictures, the test's steps, and what happened to the older demos.
- **Then:** Claude changes what Sean asks for, and prepares the release notes (README.md has them, "In progress").
- **Next by:** Sean
- **Next:** Say whether T002 is finished, or name what else should change. The release (card #3) does not wait for it.
- **Sean's part:** Light: about 15 minutes to look.
- **Duration:** Sean 15 min, Claude 30 min afterwards
- **Can start:** now
- **As of:** 2026-12-25 14:03
- **ID:** W008

### #2 The GridMapGen functions carry the repo's prefix, with every caller updated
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

### #3 MapGen's new demos and fixes are released as MapGenClass_v2026_12_25
*Other repos install MapGen from its newest release, and the last one has neither the 13 demos nor the fixes of B012 to B020 (D022).*
- **Status:** Now
- **Goal:** G2
- **What:** Sean merges `claude/2026-12-25-settings-and-records`, then makes the release on GitHub.
- **Why:** Until then, no other repo gets the fixes.
- **How:** The release notes are in `README.md`, "Major release versions"; Claude posts them in the chat, ready to paste.
- **Then:** Claude checks the release, and closes this card.
- **Next by:** Sean
- **Next:** Merge, then "Draft a new release" on GitHub: a full release, not a pre-release.
- **Sean's part:** Light: one merge and one paste.
- **Duration:** Sean 10 min
- **Can start:** now
- **As of:** 2026-12-25 14:18
- **ID:** W019

## Someday
- W015 Refine demo 6, growing obstacles by the size of the vehicle (Sean, 2026-12-25 02:31): "the use of a circle in panel 5 of 7 is confusing, as it would make a rounded dilation. As well, it mixes vehicle representation as a point and as an object. Need clearer visualizations comparing before and after representations of the vehicle / object pairs"
- W013 Move MapGen's callers of its old polytope-shrinking code to the VertexSkeleton library (`fcn_VSkel_*`, as a dependency), then retire the old copy (item 2 of request REQ_VertexSkeleton_W037; D011, 2026-12-24)
- W010 Per-file `IVSG template: <kind> vX.Y` lines — SHOULD 3. Moved here 2026-12-11 03:00: 27 of 44 functions still use the old varargin layout, so a "function v1.0" line would claim a match that is not there; the lines go in with the Name=Value conversion
- Name=Value options (both-form, KIT-D031); `fcn_MapGen_polytopeShrinkEvenly_FAST` underscore (C1); the demo's TO-DO list; fill `Documents/Documentation_MapGenClassLibrary_template.md`; the Geometry release has neither `fcn_geometry_findIntersectionOfSegments` (only in its TO_MOVE/OLD) nor `fcn_geometry_checkInputsToFunctions`, which two MapGen files name

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix moves to Next or Bugs.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- (none open; Q021 replaced by Q022, answered 2026-12-25, D021)

### Tests to run
*T-step ranges and the design file they are in.*
- T002: card #1 above; steps in `Documents/Documentation_MapGenClassLibrary_demos.md`, "Tests for the user". (It takes the place of T001, whose menu is gone.)

## Bugs (open)
*Full B-items are kept here until closed (skill debugging). Fixing them waits on Sean's OK, one at a time (B004 and B005 fixed 2026-12-11, D009).*
- (none open)

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L002 (Sean, 2026-12-25 02:31) "Many of the demos use dotted lines. These should be avoided as it's easy to mistake these for objects that are very thin and aligned with each other, with gaps." → proposed layer: skill (demo rules, in the Templates repo). Applied in W016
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
- [x] W017 and W018 (card "The fixes of B016 to B020 are merged"): merged into main by Sean as pull request #15 (64e20ba) (2026-12-25)
- [x] W018 Sweep of every function that returns polytopes (D021; scratch `claudeRun_B018sweep`): each field compared with the corners, worked out without MapGen. Found B018 to B020, all fixed; none left. Seen and left: stored map 8 has no fields `radii`, `mean_radius`, `parent_poly_id`; one outline each in maps 4 and 5 crosses itself in a tiny place (under 0.004% of its area) (claude/2026-12-25-fix-b016, 2026-12-25)
- [x] B018 Stored map 1: the `mean` of the 20 obstacles north of the canyon was 1.5 too low. Cause: the move north changed `yv` and `vertices` only. Guard: TEST case 20014 of `script_test_fcn_MapGen_loadTestMap`, all 9 maps (claude/2026-12-25-fix-b016, 2026-12-25)
- [x] B019 `fcn_MapGen_polytopesIncreaseVertexCount` lost corners, listed vertical sides in the wrong order, and filled only `xv` and `yv`. Cause: steps in x that miss a side's end corner. Guard: TEST cases 20001 to 20003 (claude/2026-12-25-fix-b016, 2026-12-25)
- [x] B020 Centers and areas were wrong far from the origin (UTM meters). Cause: rounding in products of large coordinates. Fix: `fcn_MapGen_polytopeCentroidAndArea` measures from the first vertex. Guard: TEST case 20003 (claude/2026-12-25-fix-b016, 2026-12-25)
- [x] W017 B016 and B017 fixed, tested and pushed; the merge is card #3 (claude/2026-12-25-fix-b016, 2026-12-25)
- [x] B016 Center and radii were wrong for corners listed clockwise. Cause: `fcn_MapGen_polytopeCentroidAndArea` used the average of the corners when the signed area was negative, and `fcn_MapGen_polytopesFillFieldsFromVertices` filled fields from the old corner order. Guard: TEST cases 20001 and 20002 of the first, 20003 to 20005 of the second, 20001 of `fcn_MapGen_polytopesExpandEvenlyForConcave` (claude/2026-12-25-fix-b016, 2026-12-25)
- [x] B017 (Sean, 2026-12-25 12:08 PM) Demo 11, panel 5, kept a line through the tip of the triangle. Cause: only the start, middle and end of each line were checked. Fix: keep a line only if it runs between points of two different obstacles. Guard: TEST case 20004 of `script_test_fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` (claude/2026-12-25-fix-b016, 2026-12-25)
- [x] W014 and W016 (card "The fixes of B012 to B015 and the solid lines are merged"): merged into main by Sean as pull request #14 (906b67b) (2026-12-25)
- [x] B012 Maps from many sets of seed points stopped, or did not fill the box. Cause: the steps that replaced corners at infinity by guesses. Fix: `fcn_MapGen_verticesCropCellToAABB` cuts the box by the halfway lines. 857 seed sets: none stops or leaves a gap now; every map that filled the box before is the same, but for one tiny edge that rounding had removed. Guard: its own test script, and TEST cases 20001 and 20002 of the two callers (claude/2026-12-25-fix-b012-b015, 2026-12-25)
- [x] B013 The sensor error bubble ignored distance. Fix: distance and direction of each corner from the sensor at (0,0). Guard: TEST cases 20003 to 20005 (claude/2026-12-25-fix-b012-b015, 2026-12-25)
- [x] B014 Starts and finishes of maps 4 and 5, and one pair of map 6, were not in the map's coordinates. Map 5's second pair was in the older coordinates and is converted too. Guard: TEST cases 20012 and 20013 (claude/2026-12-25-fix-b012-b015, 2026-12-25)
- [x] B015 `fcn_MapGen_polytopesExpandEvenly` scaled. Fix: every edge moves by the whole distance; area and radius agree with MATLAB's `polybuffer`. Guard: TEST cases 20001 to 20003 (claude/2026-12-25-fix-b012-b015, 2026-12-25)
- [x] W016 Dotted and dashed lines in demos 7, 10 and 13 are solid (L002; Q019: only those three) (claude/2026-12-25-fix-b012-b015, 2026-12-25)
- [x] B001 Seven old demos stopped with an error. Six are replaced by new demos. The seventh, the length-cost study, reads the current field names and is beside its unfinished function in `Functions/SCRIPTS_comeBackLater/`; a shortened run (4 of its 510 maps) reaches the end (claude/2026-12-25-demo-panels, 2026-12-25)
- [x] B002 `script_demo_MapGen` stopped partway. Cause: a renamed variable, in a section that a new demo now covers. Guard: hidden runs of the whole script in a fresh install, with the menu and with the short examples (claude/2026-12-25-demo-panels, 2026-12-25)
- [x] B006 `fcn_MapGen_polytopesFlattenMap` failed for overlapping polytopes, or without a figure number. Fix: polytopes are cut into regions first, then into triangles. Guard: DEMO case 10002, TEST cases 20003 to 20006 (10 random maps with exact areas and costs; the 23 and 12 polytopes of the old demo) (claude/2026-12-25-demo-panels, 2026-12-25)
- [x] B007 `fcn_MapGen_generateVoronoiDiagramBetweenPolytopes` cleared its figure after drawing. Guard: DEMO case 10001, TEST case 20003 (claude/2026-12-25-demo-panels, 2026-12-25)
- [x] B008 `fcn_MapGen_polytopesRadiusDistributions` stopped with a figure number and took minutes. Same answers to 13 digits, about 40 times faster. Guard: TEST cases 20002 and 20003 (claude/2026-12-25-demo-panels, 2026-12-25)
- [x] W012 The five mailbox requests (REQ_BoundedAStar_W014, REQ_DebugTools_W055, REQ_HighSpeedSteadyState_W009, REQ_HighSpeedSteadyState_W013, REQ_VertexSkeleton_W037) are fixed in release MapGenClass_v2026_12_24: merged and released by Sean as pull request #12 (d00f8ae); receipts marked Done, with REQ__Kit_W087's (2026-12-25)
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
