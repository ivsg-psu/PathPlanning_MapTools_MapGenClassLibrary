# Handoff — 2026-12-25 12:43 ET
Was doing: W017 and W018 (bugs B016 to B020, and a sweep for more of the kind): done, tested, on the branch below. Waiting for Sean's merge.
Branch: claude/2026-12-25-fix-b016, started from main after pull request #14 (906b67b).
Files touched (uncommitted): none
Running now: nothing
Next step: after Sean's merge, `git fetch origin` and check it; then a release if Sean wants one (notes in `README.md`, "In progress"). W015 (demo 6) is under Someday.
Open questions: none
Waiting on the user: the merge; whether T002 is finished; whether to release; the W009 caller list; the stash below.
**Stash (GitHub Desktop, "Stashed changes" of branch claude/2026-12-25-fix-b012-b015):** two files. `Documents/Claude/work_queue.md` in it is out of date (only Q020, now answered). `.claude/settings.json` in it is the kit's update of that file, not in main: Sean decides where it goes. Claude never edits that file. Until it is settled, that local branch must stay, or GitHub Desktop no longer shows the stash.

## What to know about the fixes
- **B012:** `fcn_MapGen_verticesCropCellToAABB` is new. `fcn_MapGen_verticesRemoveInfinite`, the old step, is no longer called by any function here; it stays, with its test, since other repos may call it. `fcn_MapGen_verticesCropToAABB` also has no caller left in the two fixed functions.
- **B015:** keeps the number and order of the corners; very sharp corners move far (no cut, unlike `..._polytopesExpandEvenlyForConcave`).
- **B016:** a shape with an inward corner keeps the corner order it was given, also clockwise; one without is turned around, as before.
- **B019:** `fcn_MapGen_polytopesIncreaseVertexCount` steps from each side's first corner; the last gap on a side may be shorter. It keeps `cost` and `parent_poly_id`.
- **B013 to B020** change numbers that other repos may use: README, "What may break". No other repo was searched.

## How to check (scratch folder, `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch`)
- `claudeRun_W008tests('<name after script_test_fcn_MapGen_>', ...)`: test scripts. `claudeRun_W014suite(k,5)`, k = 1 to 5 in parallel: the full suite on the repo itself, under a minute (898 sections, 2026-12-25).
- `claudeRun_B018sweep`: every function that returns polytopes, each field against the corners. "WRONG" with only "clockwise", or "missing" for map 8, is expected.
- `claudeRun_B016maps('compare')`: 12 maps against those of the code before B016 (`B016_reference.mat`). `claudeRun_B016check`: centers of the stored maps against MATLAB's `centroid`, and demo 11's roads.
- `claudeRun_B012compare(k,6)`, k = 1 to 6 in parallel: 857 seed sets against the cells of the old code (`B012_reference.mat`).
- `claudeRun_W008demo('<topic>', ...)`: plays and checks demos, and replaces a picture in Images only if its pixels changed. `claudeRun_W008explain('<topic>')`: rewrites explanation files from `explanations.txt` and runs each "Try this" (not two at once).
- `claudeRun_W008menu('menu')` and `('examples')`: the main demo in a fresh copy with its own install; both ran to the end on 2026-12-25 (the menu before B016, the examples after B020). The menu run takes 6 minutes: split it by demo before the next use.
- **After a restart** the temporary folders of the 2026-12-24 session may be gone: `claudeSetPath.m` (libraryRoot) names the libraries there. Run `claudeRun_W008menu('examples')` with a new folder name first, then point it at that copy's `Utilities`. The repo's own `Utilities/` holds an older DebugTools.
Gotchas: a vector `0:0.1:x` and a `for` loop over the same range can round differently; hidden runs can move gcf (B003); test sections run on their own, so each must make its own variables.
Requests: none open, in either direction.
Commit message file (pending): none after this commit
Context not carried over: none
