# Handoff — 2026-12-15 02:17 ET
Was doing: work queue moved to cards (acadf13), goals confirmed (D010, db92c21), and card W011 finished: the two test scripts check each case's own figure (template test script v1.2), 3 of 3 hidden runs passed; committed on `claude/2026-12-15-work-queue-cards` (records plus two test scripts).
Branch: claude/2026-12-15-work-queue-cards (from main after pull request #11, 3ba598b)
Files touched (uncommitted): none after the commit
Running now: nothing
Next step: card #1 (W003) to Finished with 3ba598b; then the cards Next by Sean: T001 (judge the demo menu), W009 (name the calling repos), W008 (OK the demo renames).
Open questions: none numbered.
Waiting on the user: T001; the W009 caller list; the W008 naming OK; OK to fix B001, B002, B006–B009; merge of this branch when convenient (records and test scripts only).
Gotchas found this session: run MATLAB tests from the repo root by name: `runtests` on a full path changes into `Functions\`, and `fcn_MapGen_loadTestMap` reads maps from `pwd\Data` (B009); a long `matlab -batch` output is saved where Claude may not read it, so capture test output with evalc and print only result lines; in hidden runs gcf jumps to an older figure at random: check a figure by its handle; runtests runs each %% section on its own; `fcn_MapGen_statsPolytopes`' experimental_linear_density_mean is random (rng(1) in tests); `fcn_MapGen_polytopesRadiusDistributions` takes about 2 minutes per call.
Requests: REQ__Kit_W087 answered (Taken, W011); none of this repo's own requests is waiting.
Commit message files: C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\commits\MapGenClassLibrary\ (the kit's hook renames used ones COMMITTED_...)
Context not carried over: none
