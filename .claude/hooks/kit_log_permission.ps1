# kit_log_permission.ps1 - Claude Code "PermissionRequest" hook: LOG ONLY (KIT-D048).
# Runs each time Claude Code is about to ask the user to allow something.
# Adds one line to <repo>\Documents\Claude\permission_requests.tsv:
#   time <TAB> project <TAB> session <TAB> mode <TAB> tool <TAB> what was asked
# It prints nothing and always exits 0, so it never approves, denies or
# delays the prompt. The log is git-ignored (kit .gitignore lines): it can hold
# commands as typed, so it stays on this computer.
# Why: the user sees prompts one at a time; the log shows the pattern, so a
# general rule can replace them (Sean's VDCore log, 2026-11-30: 38 prompts,
# 32 of them joined commands). Ask Claude: "read the permission log and
# suggest rules". From Sean's draft (2026-11-30, VDCore D014).
# Source: profiles\core\repo\dot-claude\hooks in Claude_BrennanStarterKit.

try {
    $in = [Console]::In.ReadToEnd() | ConvertFrom-Json

    # The repo folder: Claude Code sets CLAUDE_PROJECT_DIR; otherwise the session folder
    $project = $env:CLAUDE_PROJECT_DIR
    if (-not $project) { $project = $in.cwd }

    # What was asked: the shell command for Bash, otherwise the tool's input
    if ($in.tool_input.command) {
        $detail = [string]$in.tool_input.command
    } else {
        $detail = $in.tool_input | ConvertTo-Json -Compress -Depth 5
    }
    # One line per request: tabs and line breaks become spaces; long ones are cut
    $detail = $detail -replace "[`t`r`n]+", ' '
    if ($detail.Length -gt 500) { $detail = $detail.Substring(0, 500) + ' ...' }

    # Short session id (tells two sessions apart) and the mode it was in
    $session = [string]$in.session_id
    if ($session.Length -gt 8) { $session = $session.Substring(0, 8) }
    $mode = [string]$in.permission_mode

    $logFolder = Join-Path $project 'Documents\Claude'
    if (-not (Test-Path $logFolder)) { exit 0 }   # not a kit project: log nothing
    $logFile = Join-Path $logFolder 'permission_requests.tsv'
    if (-not (Test-Path $logFile)) {
        Add-Content -Path $logFile -Value "time`tproject`tsession`tmode`ttool`tdetail" -Encoding UTF8
    }
    $line = "{0}`t{1}`t{2}`t{3}`t{4}`t{5}" -f (Get-Date -Format 'yyyy-MM-dd HH:mm:ss'),
            (Split-Path $project -Leaf), $session, $mode, $in.tool_name, $detail
    Add-Content -Path $logFile -Value $line -Encoding UTF8
} catch {
    # Never let a logging problem get in the way of the prompt
}
exit 0
