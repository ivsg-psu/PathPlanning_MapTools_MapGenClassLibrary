# Handoff — 2026-12-26 00:25 ET
Was doing: card #1 (W023), a release without known bugs, after MapGenClass_v2026_12_25b went out with some (D032, L005). B031 to B054 and B056 are fixed, and both small items of Q041 are done.
Branch: claude/2026-12-25-fix-known-bugs, started from claude/2026-12-25-close-w022 (records only, not merged): merging the newer one brings both.
Files touched (uncommitted): none after this commit
Running now: nothing
**Next step: wait for VertexSkeleton** (card #2, W024; Q040 A). Its receipt comes into `C:\Users\snb10\Desktop\Claude\Requests\MapGenClassLibrary\`. When its release is out:
1. Test the endless loop (B055) with that release, not with Sean's copy: `claudeRun_K4search`, `claudeRun_K4stress('new',1)` to `('new',6)`, with a time limit. **Also check that every shrunk piece and skeleton point lies inside the starting shape, and the areas against `polybuffer`:** the same fault can give wrong shapes without a loop or a warning (their receipt, 2026-12-26 00:22). Their final depth for shapes that end as a line stays as it is, so MapGen keeps its own handling of it (B042). Then take the warning about it out of the header of `fcn_MapGen_polytopeShrinkEvenly`, and see whether MapGen's own workarounds (R2, R3 of the request) can stay as they are.
2. Read `CLAUDE.md`, "Before asking for a release": "Bugs (open)" must be empty.
3. The final checks, once: the full suite (five parts), all 13 demos (three parts), both grid demos, the README examples, the deprecated functions' tests, and the install in a fresh copy.
4. Give the release its name in `README.md` ("In progress") and in `script_demo_MapGen.m`, then ask for the merge (MRG3) and the release.
Open questions: none
Waiting on the user: nothing here; the VertexSkeleton session works on the fix (its W058)
Tests so far: each changed function's test script and those of its callers, hidden, all passed. **The full suite has not run since the changes of this batch,** on purpose (Sean, 2026-12-25 23:17).

## How to check (scratch folder, `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch`)
- **Libraries:** `claudeSetPath.m` names the ones that hidden runs use: PathClass, and Sean's VertexSkeleton folder. DebugTools and Geometry are left out on purpose, so that a test fails if a function needs them again.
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
- **Release notes** since the last release: `README.md`, "In progress".
Gotchas: hidden runs can move gcf (B003); test sections run on their own, so each must make its own variables.
Requests: one open, REQ_MapGenClassLibrary_W024 to VertexSkeleton
Commit message file (pending): none after this commit
Context not carried over: none
