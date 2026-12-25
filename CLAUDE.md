# MapGenClassLibrary   (project code MAPGN)
<!-- Kit v0.9 (DRAFT), roles per KIT-D029. Made from Claude_BrennanStarterKit profiles: core, matlab on 2026-12-10. Fill in every <...>; delete sections that don't apply. Keep under ~100 lines: this file loads in every session in this repo. -->

**Owner: Sean Brennan (sbrennan@psu.edu)**   <!-- The repo owner (KIT-D029): reviews and merges into main (in branch mode Claude makes its own claude/ branches, KIT-D053; in owner-commits mode the owner makes them), approves exceptions, deletions and copies between repos. Skills say "the repo owner" and mean this person. -->

**Session marker: 🗺️ MapGenClassLibrary**   <!-- One icon per project, from the list in the kit README; no two projects share one (KIT-D022). Every message starts with it, then the time. A second session on this project at the same time adds its role: 🗺️ MapGenClassLibrary·UI. -->

**This file and `Documents/Claude/` are this project's rules and record.** Nothing else holds project rules (no copies in a Claude app project, no stray how-we-work files). If another document disagrees with this one, say so to the user.

## Never open   <!-- KIT-D042. Files and folders Claude must never read, search, copy or check, even when asked indirectly. Each line here ALSO gets deny rules in .claude/settings.json, so Claude Code enforces it: "Read(/<path>)", "Edit(/<path>)" and "Bash(*<distinctive part of the name>*)" (a single leading / means "from the repo root"; use /<folder>/** for a whole folder). Never "//C:/...": with the colon it matches nothing (sandbox test 2026-12-07). The Read rule stops Claude's file tools and cat; only the Bash rule stops Windows type and Get-Content; the rule in the global CLAUDE.md covers everything else (scripts, MATLAB, wildcard names). Delete this section only if the repo has no such files. -->
- <path from the repo root>: <why, in a few words: e.g. access codes; student data>

## Git
- **Git mode: branch mode**   <!-- "branch mode" (default: Claude commits and pushes only claude/… branches; the repo owner merges into main) or "owner commits" (opt-out: Claude never commits). The two modes differ in .claude/settings.json. To switch modes, the repo owner runs the kit's update_repo_kit.ps1 -GitMode branch (or owner): it changes this line and the settings together, keeping the repo's own rules. Details: skill git-workflow. -->
- File sizes: under 20 MB may be committed; over 20 MB goes to `LargeData/` (never committed) unless the repo owner approves an exception, recorded in `Documents/Claude/style_exceptions.md` (KIT-D030). (GitHub warns at 50 MB and refuses 100 MB.) `LargeData/` is backed up by the repo owner, by hand: <where>; Claude reminds them after major data changes and weekly.

## Purpose
MATLAB library (IVSG) that builds polytope obstacle maps for testing path planners and path-following controllers. Most maps are procedural: seed points (Halton, Sobol, random, ...) → Voronoi cells → crop to an axis-aligned bounding box (AABB) → shrink or expand the polytopes; there are also tools to change obstacle costs, size and size distribution, to analyze an obstacle field, and to make grid occupancy maps (`GridMapGen/`).

## Start here
- State: `Documents/Claude/handoff.md`, `work_queue.md`, `decisions.md` (handoff and queue are printed at session start by the hook in `.claude/settings.json`).
- Paths on this computer (where this repo is, Claude's work folder `Project_MapGenClassLibrary`, GitHub Desktop's git, MATLAB version): `CLAUDE.local.md`, one per computer, not committed. If it is missing, ask the user and create it from the kit's template.
- Design and reference docs: `Documents/Documentation_MapGenClassLibrary_<topic>.md`.
- Using the Claude app instead of Claude Code: paste `Documents/Claude/claude_app_project_instructions.md` into the app project's instructions.

## Commands
- Demo: `script_demo_MapGen.m` in the repo root. The first run installs DebugTools into `Utilities/` (via `Installer/fcn_DebugTools_autoInstallRepos.m`) and sets the path.
- Full test suite: `Functions/script_test_all_functions.m`; grid maps: `GridMapGen/script_test_all_GridMapGen_functions.m`.
- Claude runs MATLAB only as `matlab -batch "claudeRun_<what>" -noFigureWindows -sd "<work folder>\scratch"` (skill matlab-from-claude).

## Layout (only what differs from the profile's standard)
- `Functions/`: `fcn_MapGen_*` and their `script_test_*`; `Functions/DEPRECATED/` (replaced functions), `Functions/SCRIPTS_comeBackLater/` (unfinished).
- `GridMapGen/`: grid (occupancy) maps, `fcn_MapGen_grid*`; `GridMapGen/DEPRECATED/` holds their old names, `fcn_GridMapGen_*`, which warn and call the new ones (W009); `GridMapGen/PathPlannersToAdd/` holds planners not yet integrated.
- `GUIs/`: `script_ui_manuallyDefineMapLayers.m`.
- `Data/`: `DATA_fcn_MapGen_loadTestMap_*.mat`, read by `fcn_MapGen_loadTestMap`.
- `testFixtures/`: `.mat` inputs for test scripts.
- `OLD/`, `ToDo/`: old and pending code (guess: not on the path).
- `Images/`: figures for `README.md`.

## Single sources ("one list in one place")
- <what list>: <the one function or file that holds it, and its EDIT HERE block>   <!-- Other files point to the list instead of copying it (example: "what never goes to the student repo: README.md, 'What stays in this repo'"). -->

## Conventions for this repo
- Units and coordinates: <e.g. meters; x forward, y left, z up>
- <anything else that differs from the global rules>

## Related repos
- Change requests to any repo go to the shared folder `%USERPROFILE%\Desktop\Claude\Requests\<that repo>\`, never into that repo (skill `change-requests`, KIT-D052).   <!-- kit line: update_repo_kit.ps1 keeps it current -->
- <repo>: <how this one depends on it>

## Glossary
- <term>: <meaning in this project>

## Gotchas
- Never rename or remove the folder `GridMapGen/` on its own: BoundedAStar, Greedy and VGraph list it in their `dependencies.json`, and the installer stops when a listed folder is not in the release (RepoCensus, 2026-12-25; W020).
- <one line each, with its L- or D-ID>
