# Handoff — 2026-12-25 00:23 ET
Was doing: W012, the five mailbox requests: done. Sean merged pull request #12 (d00f8ae) and released MapGenClass_v2026_12_24; all receipts say Done.
Branch: claude/2026-12-25-close-w012 (from main, d00f8ae): records only, no merge asked for; the next code batch may continue on it.
Files touched (uncommitted): `.claude/settings.json` was already changed before the 2026-12-24 session (it looks like the kit's settings update, not Claude's); left out of every commit.
Running now: nothing
Next step: card #3 W008 (demos as panels, which brings MapGen from template v1.4 to v1.10) once Sean picks the first demo; or the open bugs, with Sean's OK.
Open questions: none numbered.
Waiting on the user: T001 (judge the demo menu); the W009 caller list; the W008 naming OK and first demo; OK to fix B001, B002, B006 to B008.
Gotchas found this session: test against the libraries a new user gets, not the older ones in this PC's `Utilities/`: copy the repo without `Utilities/` to a temporary folder and run the demo there (`scratch\claudeRun_W012install.m`, then `claudeRun_W012fresh(1)` to `(4)` in parallel for the whole suite; both name a temporary folder of that session, so set a new one); that split mixes sections of different scripts, so checks on open or current figures can fail there: rerun such a script alone with `claudeRun_W012alone` before calling it a bug (5 of 750 sections, all passed alone); MapGen's template release stays v1.4 until the demos are panels, though its bootstrap block is v1.8; in code run by evalc, do not name a variable after a function (`message`).
Requests: none open, in either direction.
Commit message files: C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\commits\MapGenClassLibrary\ (the kit's hook renames used ones COMMITTED_...)
Context not carried over: none
