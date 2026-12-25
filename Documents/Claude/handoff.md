# Handoff — 2026-12-25 16:19 ET
Was doing: clearing the Someday items (W010, W013, W015, W021, the old grid map names, B022 to B030). All are built and tested; the merge and the release are card #1 (W022).
Branch: claude/2026-12-25-someday-items, started from claude/2026-12-25-close-w009 (records only, not merged): merging the newer one brings both.
Files touched (uncommitted): none after this commit
Running now: nothing
Next step: Sean answers Q035 (may the install test download the libraries) and Q036 (does Geometry stay in `dependencies.json`); then the merge, then the release.
Open questions: Q035, Q036
Waiting on the user: Q035, Q036, the merge
Tests so far: the full suite on 2026-12-25 at 16:12, 1100 of 1100, with only PathClass and VertexSkeleton on the path; all 13 demos; both grid demos. After it, only README, records, and comments and one menu text of `script_demo_MapGen.m` changed.
**Not tested:** the install with VertexSkeleton in `dependencies.json`. The tests used Sean's own copy of that library (read only), not its release.

## How to check (scratch folder, `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch`)
- **Libraries:** `claudeSetPath.m` names the ones that hidden runs use: PathClass, and Sean's VertexSkeleton folder. DebugTools and Geometry are left out on purpose, so that a test fails if a function needs them again.
- `claudeRun_W014suite(k,5)`, k = 1 to 5 in parallel: the full suite, about 80 s.
- `claudeRun_W008tests('<name after script_test_fcn_MapGen_>', ...)`: test scripts, by name.
- `claudeRun_W008demo('<topic>', ...)`: plays and checks demos, and replaces a picture in Images only if its pixels changed. `claudeRun_W009check('<script_demo_...>')`: one demo of `GridMapGen/`.
- `claudeRun_W008menu('examples')`, `('menuShort')`, `('menu')`: the main demo in a fresh copy with its own install (downloads the libraries): 25 s, 75 s and 6 minutes.
- **Old against new:** `W010_baseline` holds the functions as they were before the conversions, and `W013_reference.mat` the results of the old shrinking. `claudeRun_W013maps`, `claudeRun_W013build`, `claudeRun_G1compare` to `claudeRun_G6compare` and `claudeRun_F1`, `claudeRun_F2check` compare.
- **Do not rerun** `claudeRun_G1apply`, `claudeRun_G2convert`, `claudeRun_G2tests`, `claudeRun_G3convert`, `claudeRun_F2fix`, `claudeRun_F2tests`: they write files in the repo from old copies.

## What to know about the code
- **Both forms:** options by name, FigNum last; the old calls by position still work, and giving both is an error. `fcn_MapGen_plotPolytopes` and `fcn_MapGen_generatePolysFromName` keep `varargin`, since a text format such as 'p' could be read as an option's name.
- **Shrinking:** 'nonconvex' can give none, one or several polytopes for one obstacle. For these, `parent_poly_id` is the index of the obstacle in the input map. 'convex' still stops for stored map 8.
- **B016:** a shape with an inward corner keeps the corner order it was given, also clockwise; one without is turned around.
- Never rename the folder `GridMapGen/`: three repos install it by name (`CLAUDE.md`, Gotchas).
- **Release notes** since the last release: `README.md`, "In progress".
Gotchas: hidden runs can move gcf (B003); test sections run on their own, so each must make its own variables.
Requests: none open, in either direction.
Commit message file (pending): none after this commit
Context not carried over: none
