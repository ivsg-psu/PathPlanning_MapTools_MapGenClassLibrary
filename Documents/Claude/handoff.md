# Handoff — 2026-12-25 14:52 ET
Was doing: nothing open. Everything up to pull request #17 (f677fad) is merged; MapGenClass_v2026_12_25 is released, without the new grid map names (W009).
Branch: claude/2026-12-25-close-w009: records only, not merged. Start the next branch from it (skill git-workflow, "Stacking"), or merge it with the next work.
Files touched (uncommitted): none
Running now: nothing
Next step: Sean wants to clear the old Someday items after the restart: W013 (VertexSkeleton) and W010 (function template), perhaps all of them. They are cards #1 to #3 in the work queue, with W021 (input checks). First ask Q025, then agree the order and the batches with Sean, then start with card #1.
**No full test suite until the function work is done** (D025, Sean: "after we fix the input checking, we might not have any dependency on DebugTools anyway"). Run each changed function's own test script, and those of its callers.
Open questions: Q025 (how Claude may read the VertexSkeleton code)
Waiting on the user: Q025
Tests so far: the full suite passed on 2026-12-25 (912 of 912) with DebugTools_2026_12_23c. With 2026_12_24, only parts 1 and 2 of 5 ran, 378 of 378 passed; the rest was stopped by Sean's question, and waits as above.
Lesson: Claude started that second suite run without saying why, during a handoff. Say so and ask first when a run is not part of what Sean asked for.

## How to check (scratch folder, `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch`)
- **Libraries:** `claudeSetPath.m` names the ones that hidden runs use. They are now in `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\libraries`, which a restart does not clear. The repo's own `Utilities/` holds an older DebugTools.
- `claudeRun_W008tests('<name after script_test_fcn_MapGen_>', ...)`: test scripts, by name. `claudeRun_W009check('tests')`: the grid map tests. `claudeRun_W009check('<script_demo_...>')`: one demo of `GridMapGen/`.
- `claudeRun_W014suite(k,5)`, k = 1 to 5 in parallel: the full suite, under a minute (912 sections).
- `claudeRun_B018sweep`: every function that returns polytopes, each field against the corners; useful after W013. "WRONG" with only "clockwise", or "missing" for map 8, is expected.
- `claudeRun_B016maps('compare')`: 12 maps against those before B016 (`B016_reference.mat`); a pattern for comparing shrunk maps in W013. `claudeRun_B012compare(k,6)`: 857 seed sets.
- `claudeRun_W008demo('<topic>', ...)`: plays and checks demos, and replaces a picture in Images only if its pixels changed. `claudeRun_W008explain('<topic>')`: rewrites explanation files from `explanations.txt` (not two at once).
- `claudeRun_W008menu('examples')`, `('menuShort')`, `('menu')`: the main demo in a fresh copy with its own install: 25 s, 75 s and 6 minutes.

## What to know about the code
- **B012:** `fcn_MapGen_verticesRemoveInfinite` has no caller here any more; it stays, with its test, since other repos may call it. `fcn_MapGen_verticesCropToAABB` has none in the two fixed functions.
- **B016:** a shape with an inward corner keeps the corner order it was given, also clockwise; one without is turned around.
- **W009:** old grid map names warn and pass through (`GridMapGen/DEPRECATED/`). Never rename the folder `GridMapGen/`: three repos install it by name (`CLAUDE.md`, Gotchas).
- **Release notes** since the last release: `README.md`, "In progress".
Gotchas: a vector `0:0.1:x` and a `for` loop over the same range can round differently; hidden runs can move gcf (B003); test sections run on their own, so each must make its own variables.
Requests: none open, in either direction.
Commit message file (pending): none after this commit
Context not carried over: none
