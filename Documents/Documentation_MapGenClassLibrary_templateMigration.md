# Design: bringing MapGenClassLibrary to IVSG template release v1.4

*Laid out from `Documents/Documentation_MapGenClassLibrary_template.md`. Compared against the Templates repo (`C:\Users\snb10\Desktop\GitHubRepos\IVSG\Errata\MATLAB\Templates`, release v1.4 of 2026-12-06, bootstrap v1.3), using the kit's `repo-migration` checklist and the `matlab-ivsg-style` MUST/SHOULD rules.*

**Status:** BUILT, 2026-12-11, by Claude on `claude/2026-12-11-mapgen-template-v1.4`, waiting for Sean's merge (W003, D004–D007).

## Review now

**(Claude to user)**
1. Section 6: test results. No failure is new to the migration; the older ones are now B001–B003.
2. The pull request for `claude/2026-12-11-mapgen-template-v1.4`: merge it, then do T001 below.

## 1. What it is for
The migration brings this repo's setup up to the current IVSG template, so that it installs and tests the same way as the other migrated repos (Templates, Laps, PlotRoad, VDClass, VDCore). It changes layout and setup only, not what the code does.

## 2. The repo now (survey, 2026-12-11)
- **Template style:** 2025 autoInstall (`dependencyURLs{ith_repo}` + `fcn_DebugTools_autoInstallRepos` in `script_demo_MapGen.m`). It has no `IVSG template release` line, no `IVSG BOOTSTRAP` block, no `dependencies.json` and no `DemoScripts/`.
- **Short name:** `MapGen`. All 49 functions, including the ones in `GridMapGen/`, use `MATLABFLAG_MAPGEN_...` flags, which matches (MUST 4 met).
- **Direct dependencies:** PathClass (`Functions`, `Data`), installed by the demo today. Geometry and PlotRoad are commented out in the demo. The code of `fcn_MapGen_AABBprojectVectorTo` calls `fcn_geometry_...` functions; PathClass may bring Geometry in as its own dependency. Claude has not checked this (Q004).
- **On the path today:** `Functions`, `testFixtures`, `Data`, `GridMapGen`, with their subfolders (`Functions/DEPRECATED`, `Functions/SCRIPTS_comeBackLater`, `GridMapGen/PathPlannersToAdd`).
- **Already clean:** `.gitignore` has `Utilities/`, `LargeData/` and `~$*` (MUST 9). There are no code zips (MUST 8) and no file near 20 MB (MUST 10). Files are CRLF, and the migration keeps them CRLF.
- **Tests:** 35 of the 44 functions in `Functions/` have a `script_test_fcn_`; 9 do not (section 4, W006).

## 3. The migration (W003): one claude/ branch, one pull request

| # | File | Change | Rule |
|---|---|---|---|
| MG1 | `script_demo_MapGen.m` | Header lines `% IVSG template: main demo v1.4 (2026-12-06)` and `% IVSG template release: v1.4 (2026-12-06)` | SHOULD 3 |
| MG2 | `script_demo_MapGen.m` | New "Settings for this repo (EDIT HERE)": `RepoShortName = 'MapGen'`, `ExpectedRelease = '2025b'` (D005), `ProjectFolders = {'Functions','testFixtures','Data','GridMapGen','DemoScripts'}`, `FlagClassRepo = false` | template |
| MG3 | `script_demo_MapGen.m` | "Settings for installed libraries (EDIT HERE)", with the PlotRoad lines commented out as in the template | SHOULD 7 |
| MG4 | `script_demo_MapGen.m` | The old install code (`dependencyURLs`, `func_handle(...)`, the `setenv` lines) is replaced by the template's standard installer section (flag `flag_MapGen_Folders_Initialized`) and its release-check section | template |
| MG5 | `script_demo_MapGen.m` | The old `fcn_INTERNAL_clearUtilitiesFromPathAndFolders` at the end is replaced by the `IVSG BOOTSTRAP v1.3` block, copied byte for byte from Templates and checked by fingerprint | MUST 6 |
| MG6 | `dependencies.json` (new) | PathClass and GeomTools, each `Functions` + `Data` (D006) | bootstrap v1.3 |
| MG7 | `Installer/fcn_DebugTools_autoInstallRepos.m` | Verbatim copy of the Templates repo's copy (the DebugTools release that reads `dependencies.json`) | MUST 6 |
| MG8 | `DemoScripts/` (new) | The 11 `script_demo_*.m` move there from `Functions/` (`git mv`), and the template's demo menu lists them (Q005) | template v1.4 |
| MG9 | `README.md` | Install steps name `script_demo_MapGen.m`; Directories lists every top folder; Dependencies points to `dependencies.json`; release notes in progress. Layout and voice kept (KIT-D050). This takes in W002 | checklist 16 |
| MG10 | `script_demo_MapGen.m` | A revision entry for this release, "drafted with Claude" | MUST 5 |

**Kept as they are:** the demo's own content (the polytope examples between the installer and `%% Functions follow`), its TO-DO list and its history; `DEPRECATED/`, `OLD/`, `ToDo/` and `SCRIPTS_comeBackLater/` (KIT-D025).

**How Claude checks it, unattended (code tests):**
- The bootstrap block is compared by fingerprint with the Templates copy.
- Every written file is read back.
- `script_demo_MapGen.m` is run hidden (`matlab -batch`; the menu is skipped under -batch).
- `Functions/script_test_all_functions.m` and `GridMapGen/script_test_all_GridMapGen_functions.m` are run hidden.

## 4. Further work to reach standard form (new W-items, not part of the migration)

| W | What | Rule | Needs |
|---|---|---|---|
| W006 (**Done** 2026-12-11: 9 test scripts, all pass outside their BUG cases; 4 functions found broken, B004–B007 in the work queue) | Test scripts for the 9 functions that have none: `generateVoronoiDiagramBetweenPolytopes`, `polytopeShrinkEvenly_FAST`, `polytopesFlattenMap`, `polytopesPredictLengthCostRatioStraightPath`, `polytopesPredictUnoccupancyRatio`, `polytopesRadiusDistributions`, `polytopesShrinkToGapSize`, `ugvSensorError`, `ugvSensorErrorBubble` (several have a demo script instead) | MUST 2 | Unattended |
| W007 | `fcn_MapGen_plotPolytopes`: its 3 `set(gca/gcf, ...)` calls name the handle instead. **Done** 2026-12-11, same branch, with TEST case 20001 | MUST 11 | Unattended |
| W008 | Bring the 11 demo scripts up to the demo-script v1.0 rules (one figure, titled, narrated steps) | template v1.4 | Sean light |
| W009 | `GridMapGen/` functions are named `fcn_GridMapGen_...`, not `fcn_MapGen_...`: rename to `fcn_MapGen_grid...`, every caller listed first (D008) | MUST 1 | Sean light |
| W010 | Per-file `IVSG template: <kind> vX.Y` lines in the functions and test scripts. **Moved to Someday:** 27 of 44 functions use the old varargin layout, so the line would claim a match that is not there; it goes in with the Name=Value conversion | SHOULD 3 | later |
| W011 | B003, the template's `assert(isequal(get(gcf,'Number'),figNum))` failing at random in hidden runs, sent to the kit as REQ_MapGenClassLibrary_W011 | — | Blocked on the kit |
| (someday) | Name=Value options (both-form functions, KIT-D031); the underscore in `fcn_MapGen_polytopeShrinkEvenly_FAST` (C1); the demo's TO-DO list; filling `Documents/Documentation_MapGenClassLibrary_template.md` | SHOULD 1, 2 | later |

## 5. Plan
1. Done: Sean answered Q003–Q006 (D005–D008).
2. Done: one branch, `claude/2026-12-11-mapgen-template-v1.4`, made on top of the unmerged `claude/2026-12-10-claude-md-fill` (so the one pull request holds both). On it: W004 (the seedMap check, D003) and MG1–MG10.
3. Done: the checks of section 3, hidden (section 6).
4. Next: Sean merges the newer pull request only, closes the older one, then does T001.
5. Then the Unattended W-items of section 4 (W006, W007, W010) and B003, each as its own small batch. W009 waits for the list of other repos that call the GridMapGen functions.

## 6. Test results (hidden runs, 2026-12-11)
Runs: `C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch\claudeRun_W003tests.m` (new setup), `claudeRun_W003baseline.m` (the old setup: PathClass only, no Geometry, no path cleaning) and `claudeRun_W003checkT02.m`, each run as `matlab -batch "<name>" -noFigureWindows -sd "C:\Users\snb10\Desktop\Claude\Project_MapGenClassLibrary\scratch"`.

| Check | New setup | Old setup | Verdict |
|---|---|---|---|
| Bootstrap block fingerprint (SHA-256, CR removed) | `6acd1043…fd2aa5`, same as Templates | — | matches |
| Installer copy | byte for byte the Templates copy | — | matches |
| Install from `dependencies.json` | DebugTools_2026_12_11, PathClass_v2026_06_01, GeometryClass_v2026_06_01 installed; 5 project folders on the path | — | works |
| `script_test_fcn_GridMapGen_generateRandomOccupancyMap` (with new case 20008) | pass | — | W004 works |
| `script_test_all_GridMapGen_functions` | pass | — | pass |
| `script_test_all_functions` | runs to the end; `loadTestMap` cases 5–9 and `generatePolysFromSeedGeneratorNames` case 20004 fail a figure-number assert | the same tests fail (`loadTestMap` cases 4, 6–9) | older, flaky (B003) |
| `script_demo_MapGen` | installs, then stops at its third demo figure: `trimmed_polytopes` undefined | (demo content unchanged) | older (B002) |
| 4 demo scripts | pass: `snapInteriorPointToVertex`, `ugvSensorError`, `ugvSensorErrorBubble`, `comparisonOfPolytopeExpansionMethods` (this one fails only after another demo's leftover variables; it passes from a clean workspace) | — | pass |
| 7 demo scripts | stop with errors (B001) | the same errors | older (B001) |

Found on the way: the Geometry release (`GeometryClass_v2026_06_01`) has `fcn_geometry_findIntersectionOfSegments` only in its `TO_MOVE/OLD` folder, which is not on the path, and has no `fcn_geometry_checkInputsToFunctions`. MapGen's `fcn_MapGen_AABBprojectVectorTo` (in input checks of its own internal copy) and `fcn_MapGen_verticesCropToWallIntersections` (in its header) name these. Geometry stays listed (D006); this is noted for later.

## Tests for the user

**T001.** After the merge, run the demo once in Sean's own MATLAB and judge the demo menu: are the 11 demos' titles and their order sensible?
Setup:
```
close all; clear functions; clc
cd('C:\Users\snb10\Desktop\GitHubRepos\IVSG\PathPlanning\MapTools\MapGenClassLibrary'); script_demo_MapGen
```
(A) The titles read well and the order makes sense. (B) Some titles or the order should change: note which.

## Open questions

Key: as in `Documents/Documentation_MapGenClassLibrary_template.md` (options lettered, recommended first; answers in parentheses).

### Question list

**(Claude to user)**

(none)

## Change log
- 2026-12-11 02:05, Claude: file written from Sean's request of 01:08 (D004); laid out from the repo's design-file template at Sean's request of 02:05.
- 2026-12-11 02:10, Sean (in the chat, during planning): Q003 "Which MATLAB release does the demo say the code is tested on?" → (A) `'2025b'` (D005). Q004 "What goes in `dependencies.json`?" → (B) PathClass and Geometry, each with `Functions` + `Data` (D006). Q005 "Approve MG1–MG10 for unattended work?" → (A) all, including the DemoScripts move (D007). Section 3 (MG2, MG6) reflects these.
- 2026-12-11 02:19, Sean (in the chat, during the build): Q006 "GridMapGen functions named `fcn_GridMapGen_...`: exception, rename, or later?" → (B) rename to `fcn_MapGen_grid...`, every caller listed first (D008). Section 4 (W009) reflects this.
- 2026-12-11 02:25, Claude: built on `claude/2026-12-11-mapgen-template-v1.4` and tested hidden; section 6 added with the results; status BUILT.

## Sources
- Templates repo: `README.md` ("Directories", "Dependencies", "Updating an existing repo") and `script_demo_Templates.m` (v1.4).
- Kit skills: `repo-migration` (with its `reference.md` checklist) and `matlab-ivsg-style`.
