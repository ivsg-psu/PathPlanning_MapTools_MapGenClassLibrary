# Handoff — 2026-12-15 03:39 ET
Was doing: shutdown wrap-up (Sean is installing two MATLAB releases; agents quiet). Card W003 moved to Done (merged as pull request #11, 3ba598b); the cards renumbered: #1 T001, #2 W009, #3 W008. Earlier this session: work queue to cards (acadf13), goals confirmed (D010, db92c21), W011 finished (813ab82).
Branch: claude/2026-12-15-work-queue-cards (from main after pull request #11, 3ba598b); pushed; not merged yet (MRG3 posted 2026-12-15 2:18 AM).
Files touched (uncommitted): none after the shutdown commit
Running now: nothing (no MATLAB, no agents, no background commands)
Next step: after Sean's restart, first check which MATLAB `matlab -batch` now starts (new releases being installed; CLAUDE.local.md's MATLAB line is still a placeholder: ask Sean to fill it); then wait for Sean on card #1 T001 (judge the demo menu), #2 W009 (name the calling repos), #3 W008 (OK the demo renames).
Open questions: none numbered.
Waiting on the user: merge of this branch (MRG3: records plus two test scripts); T001; the W009 caller list; the W008 naming OK; OK to fix B001, B002, B006–B009.
Gotchas found this session: run MATLAB tests from the repo root by name: `runtests` on a full path changes into `Functions\`, and `fcn_MapGen_loadTestMap` reads maps from `pwd\Data` (B009); a long `matlab -batch` output is saved where Claude may not read it, so capture test output with evalc and print only result lines; in hidden runs gcf jumps to an older figure at random: check a figure by its handle; runtests runs each %% section on its own; `fcn_MapGen_statsPolytopes`' experimental_linear_density_mean is random (rng(1) in tests); `fcn_MapGen_polytopesRadiusDistributions` takes about 2 minutes per call.
Requests: REQ__Kit_W087 answered with a Taken receipt (W011); add its Done line (813ab82, or the merge commit) once Sean merges this branch. None of this repo's own requests is waiting.
Commit message files: C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\commits\MapGenClassLibrary\ (the kit's hook renames used ones COMMITTED_...)
Context not carried over: none
