# Handoff — 2026-12-26 04:43 ET
Was doing: card #1 (W023), release MapGenClass_v2026_12_26 without known bugs (D032, L005). B031 to B057 are fixed, and the final checks have passed.
Branch: claude/2026-12-25-fix-known-bugs, started from claude/2026-12-25-close-w022 (records only, not merged): merging the newer one brings both.
Files touched (uncommitted): none after this commit
Running now: nothing
**Next step: Sean merges (MRG3).** Then:
1. `git fetch origin`, check the merge, and post the release request for MapGenClass_v2026_12_26 with its Markdown notes (`README.md` has the content; no "Known problems").
2. After the release: check on GitHub that it is full, marked Latest, and its tag is on main; close W023.
Open questions: none
Waiting on the user: the merge MRG3, then the release
**Final checks, 2026-12-26, between 04:05 and 04:43, all hidden:** the full suite as a user gets it, in a fresh copy with the libraries it installed itself (DebugTools_2026_12_24, PathClass_v2026_12_26, VSkel_2026_12_26): 1206 of 1206. All 13 demos, both grid demos and the 6 README examples run; no picture changed. Deprecated functions' tests: 226 of 226. The main demo ran to the end in two fresh copies. Not tried: the real windows and clicks of the menu and the GUI script.

## How to check (scratch folder, `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch`)
- **As a user gets it:** `claudeRun_W008menu('examples')` first, then `claudeRun_W023installed(k,5)`, k = 1 to 5: the full suite in that fresh copy. Use this one before a release: PathClass had a new release in the middle of the checks of 2026-12-26.
- `claudeRun_B055release(k,3)`: almost symmetric shapes, with a time limit. `claudeRun_W023seeds(k,3)`: tests that draw random numbers, with other seeds.
- **Libraries:** `claudeSetPath.m` names the ones that hidden runs use: PathClass_v2026_06_01 and VSkel_2026_12_26, both releases. DebugTools and Geometry are left out on purpose, so that a test fails if a function needs them again.
- `claudeRun_W014suite(k,5)`, k = 1 to 5 in parallel: the full suite, about 80 s. `claudeRun_W008tests('<name after script_test_fcn_MapGen_>', ...)`: test scripts, by name.
- `claudeRun_W008demo('<topic>', ...)`: plays and checks demos, and replaces a picture in Images only if its pixels changed. `claudeRun_W009check('<script_demo_...>')`: one demo of `GridMapGen/`.
- `claudeRun_W023readme`: every code example of the README. `claudeRun_W025more('deprecated now')`: the tests in `Functions/DEPRECATED`. `claudeRun_B051gui`: the script for drawing maps, with prepared answers.
- `claudeRun_W008menu('examples')`, `('menuShort')`: the main demo in a fresh copy with its own install (downloads the libraries). Then `claudeRun_W022release(1)` and `(2)`: the shrinking tests with the installed VertexSkeleton.
- **Do not rerun** scripts that write into the repo: `claudeRun_G1apply`, `G2convert`, `G2tests`, `G3convert`, `F2fix`, `F2tests`, `K2build` to `K2build5`, `K4edit`, `K5build('install')`, `K5cases`, `K5b050('apply')`, `K6tests('install')`, `K7edit`, `K7tests`, `W025twins('edit')`, `B056edit`.

## What to know about the code
- **Both forms:** options by name, FigNum last; the old calls by position still work, and giving both is an error. `fcn_MapGen_plotPolytopes` and `fcn_MapGen_generatePolysFromName` keep `varargin`, since a text format such as 'p' could be read as an option's name.
- **Costs** are kept by `fcn_MapGen_polytopesFillFieldsFromVertices`; only a missing one is drawn at random, and `CostSeed` asks for new ones. A function that promises the same map from a seed must take the costs off before it sets the seed (B050).
- **Shrinking:** 'nonconvex' can give none, one or several polytopes for one obstacle; `parent_poly_id` is then the index of the obstacle in the input map.
- **Large coordinates:** `voronoin` loses accuracy for them, so the generators cut each cell from the seed points (B049).
- **Dependencies:** a repo lists every library its own code calls (D031, L004). Never rename the folder `GridMapGen/`: three repos install it by name (`CLAUDE.md`, Gotchas).
- **Release notes** since the last release: `README.md`, MapGenClass_v2026_12_26.
Gotchas: hidden runs can move gcf (B003); test sections run on their own, so each must make its own variables.
Requests: one open, REQ_MapGenClassLibrary_W026 to VertexSkeleton; nothing here waits for it
Commit message file (pending): none after this commit
Context not carried over: none
