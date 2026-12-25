# Handoff — 2026-12-25 02:50 ET
Was doing: W014 (bugs B012 to B015) and W016 (no dotted lines in the demos): done, tested, on the branch below. Waiting for Sean's merge.
Branch: claude/2026-12-25-fix-b012-b015, started from main after pull request #13 (99cad87).
Files touched (uncommitted): only `.claude/settings.json`, already changed before the 2026-12-24 session (it looks like the kit's update, not Claude's): leave it out of commits.
Running now: nothing
Next step: after Sean's merge, `git fetch origin` and check it; then a release if Sean wants one (notes in `README.md`, "In progress"). W015 (demo 6) is under Someday.
Open questions: none
Waiting on the user: the merge; whether T002 is finished; whether to release; whether to fix B016; the W009 caller list.

## What to know about the fixes
- **B012:** `fcn_MapGen_verticesCropCellToAABB` is new. `fcn_MapGen_verticesRemoveInfinite`, the old step, is no longer called by any function here; it stays, with its test, since other repos may call it. `fcn_MapGen_verticesCropToAABB` also has no caller left in the two fixed functions.
- **B015:** keeps the number and order of the corners; very sharp corners move far (no cut, unlike `..._polytopesExpandEvenlyForConcave`).
- **B013, B014, B015** change numbers that other repos may use: README, "What may break". No other repo was searched.
- **B016** (open): found while checking B015; its cause is in the work queue.

## How to check (scratch folder, `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch`)
- `claudeRun_W008tests('<name after script_test_fcn_MapGen_>', ...)`: test scripts. `claudeRun_W014suite(k,5)`, k = 1 to 5 in parallel: the full suite on the repo itself, under a minute (886 sections, 2026-12-25).
- `claudeRun_B012compare(k,6)`, k = 1 to 6 in parallel: 857 seed sets against the cells of the old code (`B012_reference.mat`).
- `claudeRun_W008demo('<topic>', ...)`: plays and checks demos, and replaces a picture in Images only if its pixels changed. `claudeRun_W008explain('<topic>')`: rewrites explanation files from `explanations.txt` and runs each "Try this" (not two at once).
- `claudeRun_W008menu('menu')` and `('examples')`: the main demo in a fresh copy with its own install; both ran to the end on 2026-12-25. The menu run takes 6 minutes: split it by demo before the next use.
- **After a restart** the temporary folders of the 2026-12-24 session may be gone: `claudeSetPath.m` (libraryRoot) names the libraries there. Run `claudeRun_W008menu('examples')` with a new folder name first, then point it at that copy's `Utilities`. The repo's own `Utilities/` holds an older DebugTools.
Gotchas: a vector `0:0.1:x` and a `for` loop over the same range can round differently; hidden runs can move gcf (B003); test sections run on their own, so each must make its own variables.
Requests: none open, in either direction.
Commit message file (pending): none after this commit
Context not carried over: none
