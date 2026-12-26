# Work queue: MapGenClassLibrary
**ID ledger: next Q042 · S001 · W025 · D035 · T004 · B057 · L006 · R001**
<!-- Kit v0.9. The priorities are cards (skill session-handoff, cards.md). The start-up hook shows the cards and the sections down to Item notes; keep what a new session must see above Item notes. Claude updates the ID ledger in the same edit that assigns an ID. -->

## Goals
- **G1 MapGen follows the current IVSG template, so it installs, sets its path and tests the same way as the other IVSG libraries.** Done when: the migration is merged, Sean has judged the demo menu, and the demo scripts meet the template's demo-script rules.
- **G2 Every MapGen function and demo runs without error, so path-planning researchers can trust the maps it makes.** Done when: the full test suite and every script in `DemoScripts/` run to the end in a hidden run, with no false failures.
- **G3 MapGen's function names follow the IVSG naming rules without breaking any caller in other repos.** Done when: the `GridMapGen/` functions carry the `fcn_MapGen_` prefix and every known caller is updated.

## Names
- **MapGen**: this repo, MapGenClassLibrary: MATLAB code that builds polytope obstacle maps for testing path planners.
- **GridMapGen**: the `GridMapGen/` folder of this repo: grid (occupancy) maps; its functions are named `fcn_MapGen_grid...`, and were `fcn_GridMapGen_...` until 2026-12-25.
- **DebugTools, PathClass, VertexSkeleton**: other IVSG libraries, installed with MapGen (`dependencies.json`). **Geometry**: one more; MapGen does not use it (D030).
- **IVSG template**: the lab's standard repo layout and install code, kept in the Templates repo (`Errata_MATLAB_Templates`); its **bootstrap block** is the install code copied verbatim into `script_demo_MapGen.m`.
- **DemoScripts**: the folder of 13 demo scripts, started from the menu in `script_demo_MapGen.m`.
- **Hidden run**: Claude's test runs in a separate MATLAB with no figure windows (`matlab -batch ... -noFigureWindows`).
- **The kit**: Claude's shared rules and skills (`_Kit`), which answer requests from repos through the shared Requests folder.
- **BUG case**: a test case kept inside `if 1==0` because the function still fails on it.

## Priorities
*As of: 2026-12-26 00:27*

### #1 MapGen has no known bugs, and a release says so
*MapGenClass_v2026_12_25b went out with four known small bugs, and eight more were in Claude's notes but not on the bug list. Sean was rightly upset (2026-12-25 23:10).*
- **Status:** Waiting
- **Goal:** G2
- **What:** Fix every known bug, each with a test case; then a new release without a "Known problems" part.
- **Why:** People who install the newest release get these bugs until then.
- **How:** All bugs with a cause in MapGen are fixed (B031 to B054, B056), and every function but the three demo players has been run and reviewed. Left: B055, whose cause is in VertexSkeleton. Then, once: the full test suite, all demos, the README examples, and the install in a fresh copy (steps in `handoff.md`).
- **Then:** Sean merges and releases.
- **Next by:** Claude
- **Next:** When card #2 is done: test with VertexSkeleton's new release, then the final checks.
- **Waits on:** card #2 (Sean, Q040: the release waits for VertexSkeleton's fix)
- **Sean's part:** Light: one merge, one release.
- **Duration:** Claude 30 min for the final checks (a guess), Sean 10 min
- **Can start:** when VertexSkeleton's fix is released
- **As of:** 2026-12-26 00:26
- **ID:** W023

### #2 VertexSkeleton's skeleton never runs forever
*MapGen's newer shrinking method uses it, and can hang with it on almost symmetric shapes.*
- **Status:** Blocked
- **Goal:** G2
- **What:** Waiting on VertexSkeleton: REQ_MapGenClassLibrary_W024 (the endless loop; and two smaller faults that MapGen works around).
- **Why:** A program that hangs is worse than one that stops with an error.
- **Next by:** VertexSkeleton
- **Next:** Fix it (taken as VertexSkeleton W058, 2026-12-26 00:22), then a release. Its final depth for shapes that end as a line stays as it is there, by Sean's decision: MapGen keeps its own handling (B042).
- **Waits on:** "Done" in the receipt in MapGen's mailbox
- **Then:** Claude tests the new release with the shapes that looped, and closes B055.
- **Sean's part:** Light: one release there.
- **Duration:** Claude 10 min here, Sean 10 min
- **Can start:** when that release is out
- **As of:** 2026-12-26 00:27
- **ID:** W024

## Someday
- Sean's own list of new features and clean-up is the TO-DO block of `script_demo_MapGen.m`, checked against the code on 2026-12-25
- Blanks left in `CLAUDE.md`: Never open, where `LargeData/` is backed up; and is "x to the right, y up" right (marked there as a guess)?

## Waiting on the user
*Only what is still undecided or untested; answered items come off as soon as they are read. A BUG answer closes the test and the fix moves to Next or Bugs.*
### Questions
*Self-contained: files, items, options (recommended first), what each leads to.*
- (none open)

### Tests to run
*T-step ranges and the design file they are in.*
- (none open; T003b, demo 6, passed 2026-12-25)

## Bugs (open)
*Full B-items are kept here until closed (skill debugging). Claude fixes them without waiting to be asked, and no release goes out while one is open (D032; `CLAUDE.md`, "Before asking for a release"; this replaces D009's "one at a time, with Sean's OK").*
- **B055 (OPEN; found 2026-12-26 with B038)** Shrinking with 'nonconvex' can run forever for almost symmetric shapes with an inward corner, such as a turned shape with corners rounded to 6 decimals: 41 of 264 in a hard test. Cause: the main loop of VertexSkeleton's `fcn_VSkel_polytopeFindVertexSkeleton` does not check for NaN. It cannot be cured in MapGen: W024. VertexSkeleton found (2026-12-26 00:22) that the same fault can also end without a loop and give skeleton points outside the shape, with no warning; so its fix is tested here for both. Expected: a right answer, or an error

## Rules learned (to place into the kit)
*`L### (<who>, YYYY-MM-DD HH:MM) "<their words>" → proposed layer: global / skill / project`*
- L005 (Sean, 2026-12-25 23:10) "Sean is upset that MapGen just pushed out a release and left small bugs in that release. Please don't do this again. Releases should not go out with known bugs, especially ones that are small and easy to fix." → proposed layer: global, and skill git-workflow (section 3 step 8, asking for a release): the three checks in this repo's `CLAUDE.md`, "Before asking for a release". What went wrong: Claude listed B031 to B034 as "for a later batch" and as "Known problems" in the release notes, never asked Sean about releasing with them, and left eight more faults (B035 to B042) in its subagents' reports, unrecorded
- L004 (Sean, 2026-12-25, between 16:37 and 23:05) "other repos should not be getting dependency installs "through" another dependency install. This is very poor coding practice and one that *should* intentionally cause error, if it is happening." → proposed layer: skill (matlab-ivsg-style, and the Templates repo's rules for `dependencies.json`): a repo lists every library that its own code calls
- L003 (Sean, 2026-12-25 15:06) "Please request read access for entire folder, not each file one-at-a-time" → proposed layer: skill (folder-access): when the user names a folder outside the session, ask for the whole folder once, before the first read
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
- [x] B056 (found 2026-12-26) Seven functions in `Functions/DEPRECATED` stopped when they plotted, since they called `fcn_MapGen_plotPolytopes` in the form it had until 2025; three test scripts there made outdated calls. Older than this batch. Fixed; the 13 test scripts there pass, 226 of 226 (claude/2026-12-25-fix-known-bugs, 2026-12-26)
- [x] Q041, both items (D034): `fcn_MapGen_generatePolysFromTiling` calls `fcn_MapGen_generatePolysFromVoronoiAABB` (1600 of 1600 maps the same to the bit; check: scratch `claudeRun_W025twins`), and the older copy of the shrinking code is removed (claude/2026-12-25-fix-known-bugs, 2026-12-26)

*B031 to B054 below: fixed on `claude/2026-12-25-fix-known-bugs`, each with a TEST case where its file has a test script; the merge is card #1. Texts as they were recorded, so some causes are first guesses.*
- [x] B031 (found 2026-12-25, with B026) Crops in very small boxes can lose corners: in a box 0.01 wide, 14 of 158 crops by `fcn_MapGen_verticesCropToAABB` are wrong. Likely cause, by reading: the fixed 1e-7 tolerance in `fcn_MapGen_polytopeRemoveColinearVertices`. Expected: the size of the box does not matter
- [x] B032 (found 2026-12-25, with B025) `fcn_MapGen_generatePolysFromVoronoiAABBWithTiling` stops for a single seed point: `length(seedPoints)` where it needs the number of rows (lines 214 and 253). Expected: a map from one seed point
- [x] B033 (found 2026-12-25, with B024, by reading; not run) `fcn_MapGen_AABBprojectVectorTo` with snap type 1 chooses the "closest wall" by the angle from the middle of the box, so in a box that is not square it may not be the closest. Expected: the closest wall, or a header that says what is meant
- [x] B034 (found 2026-12-25, with B029) `fcn_MapGen_statsPolytopes` gives a wrong `average_vertex_angle` on stored maps 2, 3, 5, 6 and 8 (map 8: 114.9 degrees; its number of corners requires 94.3). Likely cause, not tested: outlines listed clockwise. Map 6 gave it before this batch too. Expected: the mean inside angle, whichever way the corners run
- [x] B035 (seen 2026-12-25, W010; recorded 23:10) `fcn_MapGen_plotPolytopes` draws only the first polytope of a column array (N-by-1). Expected: all of them
- [x] B036 (seen 2026-12-25, W010; recorded 23:10) `fcn_MapGen_gridDilateByN` and `fcn_MapGen_gridDilateDerivativeByN`, called with 3 inputs, silently ignore the left multiplier. Expected: it is used, or an error says that both are needed
- [x] B037 (seen 2026-12-25, W010; recorded 23:10) `fcn_MapGen_generatePolysFromName` checks its input `plot_flag` but never uses it. Expected: it does what its header says
- [x] B038 (seen 2026-12-25, W013; recorded 23:10) Shrinking with 'convex' gives NaN corners, without an error, for a polytope with an extra corner on a straight side, at every cut. Expected: the right shape
- [x] B039 (seen 2026-12-25, W013; recorded 23:10) `fcn_MapGen_polytopesShrinkEvenly` and `fcn_MapGen_polytopesShrinkToGapSize` with 'convex' stop on stored map 8 ("dissimilar structures": it lacks some fields), and with a subscript error on an empty map. Expected: map 8 shrinks if its outlines are convex, else the error says why; an empty map gives an empty map
- [x] B040 (seen 2026-12-25, W013; recorded 23:10) Shrinking replaces the `cost` of every polytope by a new random number. Expected: the obstacle keeps its cost. Other functions that change polytopes may do the same
- [x] B041 (seen 2026-12-25; recorded 23:10) Wrong texts: the header of `fcn_MapGen_polytopesShrinkEvenly` recommends `fcn_MapGen_polytopesShrinkEvenlyForConcave`, which does not exist; switched-off code in `fcn_MapGen_generatePolysFromVoronoiAABBWithTiling` calls a removed function; `README.md` uses old function names, such as `fcn_MapGen_isWithinAABB`
- [x] B042 (seen 2026-12-25, W013; recorded 23:10) Shrinking with 'convex': a shape that collapses to a line gets too large a final depth (a 2 by 1 rectangle is flat at 0.5, but is listed to 1), so cuts in between return a shortening line. The cause is in VertexSkeleton's convex-only function. Expected: nothing is left past the depth where the shape is flat
- [x] B043 (found 2026-12-25 with B033, by reading) `fcn_MapGen_AABBsnapTo` with snap type 1 chooses the wall by angle too, so in a box that is not square it may not be the closest. Expected: the closest wall
- [x] B044 (found 2026-12-25 with B033, by reading) `fcn_MapGen_AABBsnapTo` accepts snap types that do not exist. Expected: an error
- [x] B045 (found 2026-12-25 with B043) `fcn_MapGen_verticesCropToAABB` with a corner at infinity gives a wrong crop most of the time: in a 1 by 1 box, 228 of 251 cells, typically by 25 to 40% of the area. Cause: the directions of the two endless edges are not among its inputs, so it guesses them. Expected: an error that names the right function (Q039 A)
- [x] B046 (found 2026-12-25 with B043, by reading; how often it is wrong is not measured) `fcn_MapGen_verticesRemoveInfinite` replaces corners at infinity by guesses as well; those guesses were the cause of B012. Expected: a warning (Q039 A)
- [x] B047 (found 2026-12-25 with B036) `GridMapGen/fcn_GridMapGen_generateRandomOccupancyMap_OLD.m` passes a figure number where the left multiplier goes (line 96); this was ignored before, and stops since B036 is fixed. Expected: it runs
- [x] B048 (found 2026-12-25 with B036) `fcn_MapGen_gridDilateOccupancyByN` accepts numbers other than 0 and 1, and then sets neighbouring cells to 1. Expected: an error, since its header asks for 0 and 1
- [x] B049 (found 2026-12-25 with B045, by reading; not known whether it can happen) `fcn_MapGen_generatePolysFromVoronoiAABBWithTiling` stores a corner that is more than 1e7 box sizes away as infinity. Expected: every polytope of the map has finite corners
- [x] B050 (found 2026-12-25 with B040, caused by its fix; not in any release) `fcn_MapGen_polytopeMapGen` and `fcn_MapGen_generatePolysFromName` set their random seed only just before shrinking, so, now that costs are kept, the same seed or name gives other costs each time. Expected: the same map, costs included
- [x] B051 (found 2026-12-25 with B050, by reading; then reproduced as fixed) `GUIs/script_ui_manuallyDefineMapLayers.m` could not flatten the drawn map: the older function it called for the costs, `Functions/DEPRECATED/fcn_polytope_editing_set_all_costs`, stored a whole structure as the cost. It also stopped for shapes with an inward corner, and at layers 12, 18 and so on. Expected: it runs; check: scratch `claudeRun_B051gui`
- [x] B052 (found 2026-12-25 with B034, by reading) `fcn_MapGen_polytopesPredictUnoccupancyRatio` divides lists as matrices in two places, so its kite areas and its gap scaling are wrong. Expected: element by element
- [x] B053 (found 2026-12-25 with B049, by reading) `fcn_MapGen_verticesCropCellToAABB` merges corners closer than 1e-9 of the box's longer side, which in extremely long boxes can be real corners. Expected: only equal corners are merged
- [x] B054 (found 2026-12-25 with B049, by reading) `fcn_MapGen_AABBConvertToWalls` and `fcn_MapGen_verticesCropToAABB` plot boxes far from the origin very small. Expected: the box fills the plot

- [x] W022 (card "The converted functions, the new shrinking and nine fixes are released as MapGenClass_v2026_12_25b"): notes merged by Sean as pull request #19 (2bf89c5) and released; checked on GitHub: a full release, marked Latest, its tag on 2bf89c5 (2026-12-25)

*The next six lines: merged into main by Sean as pull request #18 (2d9361b), 2026-12-25. Full test suite: 1100 of 1100, without DebugTools and Geometry; all 13 demos and both grid demos pass.*
- [x] W010 and W021 (cards "MapGen's functions follow the current function template" and "... check their inputs with MATLAB's own functions"): 49 functions converted, old calls kept (D028); old and new compared over thousands of calls, and the differences are in `README.md`, release MapGenClass_v2026_12_25b. New: `fcn_MapGen_checkPolytopes`, `fcn_MapGen_plotFormatFromText` (2026-12-25)
- [x] W013 (card "MapGen shrinks polytopes with the maintained VertexSkeleton library"): `SkeletonMethod`, 'convex' by default (the same results in 10,680 saved cases) or 'nonconvex'; `_FAST` is a wrapper that warns (D027). Guards: the four test scripts of the shrinking functions; scratch `claudeRun_W013build`, `claudeRun_W013maps` (2026-12-25)
- [x] W015 Demo 6 reworked after VDClass demo 24, panel 2 (D026): T003b "A: Pass" (2026-12-25)
- [x] B022 to B030 fixed (D029), each with a TEST case in the test script of its function. B027 also looped for a `minRadius` larger than `desiredRadius`; an infinite `minRadius`, guessed at first, was not a cause (2026-12-25)
- [x] The old names of the grid map functions removed (D028): `GridMapGen/DEPRECATED/` and `script_test_fcn_MapGen_gridOldNames` (2026-12-25)
- [x] Small Someday items: Sean's to-do list checked against the code; `CLAUDE.md` blanks filled where the repo gives the facts; the checks in the deprecated point-in-polytope function. "Fill the documentation template" was a mistake: that file is the blank form to copy (2026-12-25)
- [x] W009 (card "The GridMapGen functions carry the repo's prefix, with every caller updated"): the five functions are `fcn_MapGen_grid...`, the old names warn and call them (D008, D024). Guard: `script_test_fcn_MapGen_gridOldNames`. Merged into main by Sean as pull request #17 (f677fad) (2026-12-25)
- [x] W020 RepoCensus asked for the callers of the old grid map names (REQ_MapGenClassLibrary_W020; its W046): none in the 82 public repos searched; repos that are not public, or not cloned on this computer, were not looked at. No change request is needed. The folder name `GridMapGen` is used by three repos' installs: noted in `CLAUDE.md`, Gotchas (2026-12-25)
- [x] B021 `script_demo_dilateCompareDilateByNSpeeds` stopped at its first call. Cause: the random map function takes its inputs as names and values since 2025_07_20, and this caller was not changed. Found while renaming (W009). Checked: runs to the end, 18 s (claude/2026-12-25-close-w019, 2026-12-25)
- [x] W008 (card "The 13 new demos are reviewed, merged and released") and T002: "T002 is pass. Looks good overall." (Sean, 14:30, D023). Merged as pull request #13, corrected in #14 and #15, released in MapGenClass_v2026_12_25 (2026-12-25)
- [x] W019 (card "MapGen's new demos and fixes are released as MapGenClass_v2026_12_25"): merged by Sean as pull request #16 (4e671d8) and released; checked on GitHub: a full release, marked Latest, its tag on 4e671d8 (2026-12-25)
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
