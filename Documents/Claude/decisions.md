# Decisions: MapGenClassLibrary
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-10 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

## D002 · 2026-12-10 23:23 ET · Sean Brennan
"A: Write as is": Claude's draft of CLAUDE.md Purpose, Commands and Layout goes into CLAUDE.md unchanged.  ← Q001
Why: (no reason given)
Affects: W001, CLAUDE.md.

## D003 · 2026-12-11 01:08 ET · Sean Brennan
"A: 2orMore": the matrix seedMap check in fcn_GridMapGen_generateRandomOccupancyMap uses 'positive_2orMorecolumn_of_numbers', so a one-column seed map is refused.  ← Q002 (REQ_DebugTools_W046)
Why: (no reason given; the code's own comment says "2+ by 2+ matrix")
Affects: W004, GridMapGen/fcn_GridMapGen_generateRandomOccupancyMap.m.

## D004 · 2026-12-11 01:08 ET · Sean Brennan
"For W003: Please address W003 item by comparing with the Template and editing accordingly: C:\Users\snb10\Desktop\GitHubRepos\IVSG\Errata\MATLAB\Templates. With the same template, suggest additional W items to bring the repo into standard form. ... prepare to stage questions for Sean so that as many of these issues can be fixed unattended, while Sean is away."
Why: bring the repo into IVSG standard form.
Affects: W003 and the W-items that follow from it; CLAUDE.local.md (Templates folder approved, read only).

## D005 · 2026-12-11 02:10 ET · Sean Brennan
"A: '2025b'": repoSettings.ExpectedRelease = '2025b'.  ← Q003
Why: (no reason given; same as Templates)
Affects: W003 (MG2), script_demo_MapGen.m.

## D006 · 2026-12-11 02:10 ET · Sean Brennan
"B: PathClass + Geometry": dependencies.json lists PathClass and GeomTools, each with Functions and Data.  ← Q004
Why: (no reason given; fcn_MapGen_AABBprojectVectorTo calls fcn_geometry_ functions)
Affects: W003 (MG6), dependencies.json.

## D007 · 2026-12-11 02:10 ET · Sean Brennan
"A: All": Claude does MG1–MG10 unattended on one claude/ branch, including moving the 11 demo scripts to DemoScripts/ with a menu.  ← Q005
Why: (no reason given)
Affects: W003, W004 (same branch), script_demo_MapGen.m, dependencies.json, Installer/, DemoScripts/, README.md.

## D008 · 2026-12-11 02:19 ET · Sean Brennan
"B: Rename to fcn_MapGen_grid...": the GridMapGen functions get the repo's prefix, every caller listed first.  ← Q006
Why: (no reason given; MUST 1, the repo's own prefix)
Affects: W009, GridMapGen/.

## D009 · 2026-12-11 09:19 ET (approx.; answer seen 09:20) · Sean Brennan
"A: Fix both (Recommended)": Claude fixes B004 (read `experimental_linear_density_mean`) and B005 (remove the leftover old-style plot call) on the same branch, and turns their BUG cases into passing TEST cases.  ← Q008
Why: (no reason given)
Affects: B004, B005; fcn_MapGen_polytopesPredictUnoccupancyRatio, fcn_MapGen_polytopesRadiusDistributions, fcn_MapGen_polytopesShrinkToGapSize and their test scripts.

## D010 · 2026-12-15 02:03 ET (answer seen) · Sean Brennan
"A: Keep as written (Recommended)": the work queue's goals are G1 (MapGen follows the current IVSG template), G2 (every function and demo runs without error) and G3 (function names follow the IVSG naming rules without breaking callers), as drafted at the move to cards.  ← Q009
Why: (no reason given)
Affects: Documents/Claude/work_queue.md, Goals and every card's Goal field.

## D011 · 2026-12-24, between 11:12 and 11:18 PM ET (answer seen) · Sean Brennan
"A: Take all, fix now (Recommended)": the five requests REQ_BoundedAStar_W014, REQ_DebugTools_W055, REQ_HighSpeedSteadyState_W009, REQ_HighSpeedSteadyState_W013 and REQ_VertexSkeleton_W037 are taken and fixed on a claude/ branch, for one new MapGen release that Sean makes. VertexSkeleton gets the README and header note now; moving callers to it is a later item.  ← Q010
Why: (no reason given)
Affects: W012, W013, B009, B010, B011.

## D012 · 2026-12-24, between 11:12 and 11:18 PM ET (answer seen) · Sean Brennan
"A: Count a miss as 0 (Recommended)": in fcn_MapGen_statsPolytopes, a sample line that misses every obstacle counts as 0 obstacles hit in the linear density (it counted as 1).  ← Q011
Why: (no reason given; the question said that numbers for sparse maps go down)
Affects: B010, fcn_MapGen_statsPolytopes, and the functions that read its linear density.

## D013 · 2026-12-24, between 11:12 and 11:18 PM ET (answer seen) · Sean Brennan
"(A), but let's expose an option to pass in an RNG seed value so that, if desired, the same costs can be generated over/over": the random cost in fcn_MapGen_polytopesFillFieldsFromVertices is intended; it is documented, and an optional seed is added.  ← Q012
Why: "so that, if desired, the same costs can be generated over/over"
Affects: W012, fcn_MapGen_polytopesFillFieldsFromVertices (the 'CostSeed' option).

## D014 · 2026-12-24, between 11:31 and 11:33 PM ET (answer seen) · Sean Brennan
"A: Bootstrap now, demos later (Recommended)": before the release, bootstrap v1.8 and the installer are copied from the Templates repo, DebugTools is listed in dependencies.json, and the result is tested. The header keeps template release v1.4; the demos are rewritten as panels in a later work item (W008).  ← Q013
Why: Sean asked at 11:31 PM to "confirm code is up to latest template version. If so, prep for a release"; it was not (v1.4, latest v1.10), and three repos wait for the fixes.
Affects: W012, W008, script_demo_MapGen.m, Installer/, dependencies.json, README.md.

## D015 · 2026-12-25, between 12:45 and 12:50 AM ET (answer seen) · Sean Brennan
"A: All 13 (Recommended)": Claude builds 13 demos unattended, as template v1.10 panels named script_demo_MapGen_<topic>: buildMap, compareSeedPoints, tileMap, movingMap, shrinkObstacles, expandObstacles, measureMap, loadStoredMaps, sensorErrorBubble, repairSelfIntersection, voronoiBetweenObstacles, flattenOverlaps, predictFreeSpace; each finished and tested before the next, with a picture sheet for Sean's review.  ← Q014
Why: "letting MapGen run in unattended mode the rest of the night and into tomorrow".
Affects: W008, DemoScripts/, Functions/, Documents/, Images/.

## D016 · 2026-12-25, between 12:45 and 12:50 AM ET (answer seen) · Sean Brennan
"A: Fix all five (Recommended)": Claude fixes B001, B002, B006, B007 and B008 unattended, each with a test that fails before the fix and passes after. Anything that would change a function's inputs, or the numbers it returns, is written up for Sean and not changed.  ← Q015
Why: (no reason given)
Affects: B001, B002, B006, B007, B008.

## D017 · 2026-12-25, between 12:45 and 12:50 AM ET (answer seen) · Sean Brennan
"A: Remove what is covered (Recommended)": the older demos in script_demo_MapGen.m after its menu, and the 11 old scripts in DemoScripts/, are removed where a new demo covers them, on the branch, with a table of what went where.  ← Q016
Why: (no reason given; git keeps the old text, and nothing reaches main until Sean merges)
Affects: W008, B002, script_demo_MapGen.m, DemoScripts/.

## D018 · 2026-12-25 02:15 ET · Sean Brennan
"Please fix B012 to B015", followed by "PAUSE": Claude may fix all four, and starts only after Sean says RESUME.  ← Q017
Why: (no reason given)
Affects: W014, B012, B013, B014, B015.

## D019 · 2026-12-25 02:33 ET (answers seen) · Sean Brennan
"A: Fixes and dotted lines (Recommended)": finish the checks of the B012 to B015 fixes, change the dotted lines in the demos (W016) on the same branch, commit and push.  ← Q018
"A: Only those three": demos 7, 10 and 13.  ← Q019
Why: dotted lines are easy to mistake for thin objects in a row, with gaps (L002). Demo 6's refinement goes to Someday (W015).
Affects: W014, W015, W016.

## D020 · 2026-12-25 12:06 and 12:08 PM ET · Sean Brennan
"Next, please fix B016": Claude fixes it on a new branch; returned centers and radii change for corners listed clockwise.  ← Q020
"For T002, demo 11 seems to have a bug where, in panel 5, it looks like there's a branch that goes through an obstacle that was kept. This is an error.": recorded as B017 and fixed on the same branch.
Why: (B016: no reason given) a road through an obstacle is wrong.
Affects: W017, B016, B017, T002.

## D021 · 2026-12-25, between 12:27 and 12:42 PM ET (answer seen) · Sean Brennan
"(A) B018 and a sweep (Recommended)": on the branch that waits for its merge, Claude fixes B018, then checks every function that returns polytopes for centers, areas, radii and side lengths that disagree with the corners, and fixes faults of that kind; returned numbers may change.  ← Q022 (it takes the place of Q021)
Why: "so that we can get them all out in the same merge".
Affects: W018, B018, B019, B020.

## D022 · 2026-12-25 14:15 ET · Sean Brennan
"Yes, prepare it": Claude prepares the release request for MapGenClass_v2026_12_25, without waiting for T002 to finish.
Why: (no reason given)
Affects: W019, W008.

## D023 · 2026-12-25 14:30 ET · Sean Brennan
"T002 is pass. Looks good overall." and "W015 is a someday item, not urgent and not even appropriate for a card. Very minor.": the review of the 13 demos is finished; demo 6's refinement stays one line under Someday.
Why: (no reason given)
Affects: W008, T002, W015.

## D024 · 2026-12-25 14:35 ET · Sean Brennan
"(A), and keep the old names as wrappers that warn about the rename and then pass through inputs to the correctly named functions. As well, send a note to RepoCensus to answer this ... RepoCensus is the right agent for this work.": the five grid map functions are renamed now, without waiting for the list of callers, and RepoCensus is asked for that list.  ← Q023
Why: (A) breaks nothing in other repos.
Affects: W009, W020, GridMapGen/.

## D025 · 2026-12-25 14:52 ET · Sean Brennan
"(A) with a note that, after we fix the input checking, we might not have any dependency on DebugTools anyway, so we should probably hold a full suite run until our function work is done.": no full test suite until the work on the functions (W013, W021, W010) is done; each changed function's own test script still runs.  ← Q024
Why: the libraries that the suite needs may change with that work.
Affects: W010, W013, W021.

## D026 · 2026-12-25 15:23 ET · Sean Brennan
"A: Half the diagonal (Recommended)": demo 6 grows obstacles by half the vehicle's diagonal.  ← Q030. Before it, at 15:14, on the demo's look (T003): "what is good about that demo is that it clearly shows the vehicle separate from the obstacle, and both changing together. This clarity is missing on the demo item here in MapGen" (that demo: VDClass demo 24, panel 2, steps 1 and 2).
Why: "our vehicles (robots) can sometimes spin in place. So our dilation here will be slightly conservative, which is OK."
Affects: W015, T003b.

## D027 · 2026-12-25 15:23 ET · Sean Brennan
"Both A and B, with an input option that allows user to specify. Default should be A": MapGen's shrinking offers both methods of VertexSkeleton, the convex-only one (A, the default, today's results) and the newer one (B).  ← Q031. On `fcn_MapGen_polytopeShrinkEvenly_FAST`: "Can Claude confirm that same functionality is not in VertexSkeleton? If so, then let's wrap this function around VertexSkeleton and throw warning to use that instead."  ← Q032. Claude read the "not" as a slip: the functionality is there (`fcn_VSkel_polytopeShrinkFromEdges_fast`), so the function becomes a wrapper that warns.
Why: (no reason given)
Affects: W013.

## D034 · 2026-12-26, between 00:09 and 00:20 ET · Sean Brennan
"A: Wait for the fix (Recommended)": MapGen's next release waits until VertexSkeleton has released a fix of the endless loop (B055).  ← Q040. "A: Join the twin generators,B: Remove old shrinking copy": both go into the same release.  ← Q041. At 00:20: "Let's continue what we can while VertexSkeleton fixes the bug."
Why: no release with a known bug (D032).
Affects: W023, W024, B055.

## D033 · 2026-12-25, between 23:11 and 23:26 ET · Sean Brennan
"A: Keep its cost (Recommended)": a polytope keeps its cost when MapGen reshapes it; the pieces of a split one get their parent's.  ← Q038. "A: Error and deprecate (Recommended)": `fcn_MapGen_verticesCropToAABB` stops for a corner at infinity and names `fcn_MapGen_verticesCropCellToAABB`; `fcn_MapGen_verticesRemoveInfinite` moves to `Functions/DEPRECATED` and warns.  ← Q039
Why: (no reason given)
Affects: B040, B045, B046.

## D032 · 2026-12-25 23:10 ET · Sean Brennan
"Releases should not go out with known bugs, especially ones that are small and easy to fix.": all known bugs are fixed before a release is asked for; open bugs no longer wait for Sean's OK one at a time (that part of D009 ends).
Why: "Sean is upset that MapGen just pushed out a release and left small bugs in that release. Please don't do this again." And at 23:17: "running a full test suite, checking all the demos, updating the README, and doing a fresh install verification, this is work that gets repeated each and every time a release takes place. This can be very costly - in time especially, but also in requiring attention and focus - for each release. So releases should try to be as complete as possible before starting such tests."
Affects: W023, B031 to B042, L005, `CLAUDE.md` ("Before asking for a release").

## D031 · 2026-12-25, between 16:37 and 23:05 ET · Sean Brennan
"B" (release now), "No need to ask RepoCensus about this.": the release without Geometry goes out without looking for repos that got it through MapGen.  ← Q037
Why: "other repos should not be getting dependency installs "through" another dependency install. This is very poor coding practice and one that *should* intentionally cause error, if it is happening."
Affects: W022, L004.

## D030 · 2026-12-25, between 16:20 and 16:35 ET · Sean Brennan
"B: Remove it": the Geometry library comes out of `dependencies.json`, since no MapGen function calls it; a repo that got it only through MapGen must list it itself.  ← Q036. "A: Yes, run it (Recommended)": the install is tested before the merge, with downloads.  ← Q035
Why: (no reason given)
Affects: W022, dependencies.json.

## D029 · 2026-12-25 15:50 ET · Sean Brennan
"A: All nine (Recommended)": the older faults B022 to B030, found during the conversions, are fixed now, in the same merge.  ← Q033. "A: Make them work (Recommended)": `axis_limits` and `axis_style` of `fcn_MapGen_generatePolysFromName` start working, as its header describes them.  ← Q034
Why: (no reason given)
Affects: B022 to B030, W010.

## D028 · 2026-12-25 15:14 ET · Sean Brennan
"A: Yes, in parallel (Recommended)": the other 48 functions are converted like `fcn_MapGen_AABBConvertToWalls`, in parallel groups; those the pattern does not fit get their own plan first.  ← Q028. "A: Yes, the 6 files (Recommended)": the old grid map names are removed.  ← Q029, Q027. The work runs in parallel, not one item after another (14:56).  ← Q026. VertexSkeleton is read from Sean's own copy on this computer.  ← Q025
Why: "so that progress can continue quickly in parallel, rather than in serial."
Affects: W010, W021, W009, W013.
