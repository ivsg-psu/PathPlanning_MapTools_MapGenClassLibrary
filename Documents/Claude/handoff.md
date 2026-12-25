# Handoff — 2026-12-25 02:17 ET
**PAUSED by Sean at 2:15 AM: no MATLAB and no git until Sean says RESUME.**
Was doing: W008, the 13 panel demos (template v1.10) and bugs B001, B002, B006 to B008: done, tested, pushed as 451de13. Sean then approved fixing B012 to B015 (D018, card #3, W014): not started.
Branch: claude/2026-12-25-demo-panels. Sean said at 2:17 AM that the merge (MRG5) is complete; not checked by Claude, since git is paused.
Files touched (uncommitted): `Documents/Claude/decisions.md` (D018), `work_queue.md` (cards #1, #3), `handoff.md`: keep them, commit them first. `.claude/settings.json` was already changed before the 2026-12-24 session (it looks like the kit's update, not Claude's): leave it out.
Running now: nothing
Next step, after RESUME: (1) `git fetch origin`, check with `gh pr list --state all --limit 3` that the pull request of claude/2026-12-25-demo-panels is merged; (2) `git switch --no-track -c claude/2026-12-25-fix-b012-b015 origin/main` (the three record files come along; if git refuses, stop and tell Sean); (3) commit the records with the pending message file; (4) start B012.
Open questions: none
Waiting on the user: RESUME; T002 (judge the demos); whether to release after the merge or after the fixes; the W009 caller list.

## Plan for B012 to B015 (repros in work_queue.md, Bugs)
Each: failing test first, fix, list the callers, run the tests.
1. **B012** (`fcn_MapGen_generatePolysFromVoronoiAABB`, also reached through `..._generatePolysFromTiling` and `..._generatePolysFromSeedGeneratorNames`). Cause not known: both error messages come from handling cells that run off to infinity (`fcn_MapGen_verticesRemoveInfinite` line 299, `fcn_INTERNAL_addCorners` line 506). Reproduce and count with `scratch\claudeRun_B012probe.m` (162, 105, 63, 44 failures of 200 for 10, 25, 50, 100 points; turn warnings off, its output is long). Where it works today, the cells should stay the same: save some first and compare. An idea, not tried: mirror the seed points across the four sides of the box before `voronoin`, so that every cell inside is finite and ends at the box. After the fix, the notes about B012 in demo 2's settings, demo 1's explanation and the README come out.
2. **B015** (`fcn_MapGen_polytopesExpandEvenly`): move every edge by the full distance, as `fcn_MapGen_polytopesExpandEvenlyForConcave` does (its miter limit of 2 cuts very sharp corners). The function's own test expects the old numbers (area 0.0150, radius 0.1445). Demo 6 is built around the difference between the two functions, so its story must change.
3. **B013** (`fcn_MapGen_ugvSensorErrorBubble`): use each corner's distance from the sensor, not `distances` (side lengths). No input says where the sensor is; its angle calculation already assumes (0,0). It uses `atan`, so corners behind the sensor get a wrong angle too. Demo 9 can then use the function.
4. **B014** (`fcn_MapGen_loadTestMap`): convert the starts and finishes of maps 4 and 5 and the one pair of map 6 to the map's coordinates. Maps 5 and 6 also hold points from an "old enu": check each point against its map. Demo 8's explanation mentions this.
B013, B014 and B015 change numbers that other repos may use: say so in the README, "What may break".

## How to check (scratch folder, `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch`)
- `claudeRun_W008tests('<name after script_test_fcn_MapGen_>', ...)`: test scripts. `claudeRun_W008demo('<topic>', ...)`: plays and checks demos, saves their pictures into Images. `claudeRun_W008explain('<topic>')`: rewrites explanation files from `explanations.txt` and runs each "Try this" (not two at once).
- `claudeRun_W008menu('menu')` and `('examples')`: the main demo in a fresh copy with its own install. `claudeRun_W008suite(k,4)`, k = 1 to 4 in parallel: the full suite there (860 sections passed, 2026-12-25).
- **After a restart** the temporary folders of this session may be gone: `claudeSetPath.m` (libraryRoot), `claudeRun_W008menu.m` and `claudeRun_W008suite.m` (copyRoot) name them. Run `claudeRun_W008menu('examples')` with a new folder name first, then point the others at its `Utilities`. The repo's own `Utilities/` holds an older DebugTools.
Gotchas: a vector `0:0.1:x` and a `for` loop over the same range can round differently; hidden runs can move gcf (B003); run test scripts whole, not their sections mixed.
Requests: none open, in either direction.
Commit message file (pending): C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\commits\MapGenClassLibrary\commit_message_MapGenClassLibrary_2026_12_25_0217_PASTE_THIS.txt
Context not carried over: none
