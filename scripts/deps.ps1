# Switch fpm.toml dependencies between local sibling folders and GitHub URLs (Windows).
#   pixi run deps-local    use sibling folders when present, and mark fpm.toml skip-worktree
#   pixi run deps-github   restore GitHub URLs from git and clear skip-worktree
param(
    [Parameter(Mandatory = $true)]
    [ValidateSet("local", "github")]
    [string]$Mode
)

$ErrorActionPreference = "Stop"
$RepoRoot = Resolve-Path (Join-Path $PSScriptRoot "..")
Set-Location $RepoRoot

if ($Mode -eq "local") {
    git update-index --no-skip-worktree fpm.toml 2>$null
    git checkout -- fpm.toml

    $content = Get-Content fpm.toml -Raw
    if (Test-Path "..\critical-soil-models") {
        $content = $content -replace '(?m)^critical-soil-models = .*', 'critical-soil-models = { path = "../critical-soil-models" }'
        Write-Host "critical-soil-models -> ../critical-soil-models (local)"
    } else {
        Write-Host "critical-soil-models -> GitHub (sibling folder not found)"
    }

    if (Test-Path "..\csm-tensors") {
        $content = $content -replace '(?m)^csm-tensors = .*', 'csm-tensors = { path = "../csm-tensors" }'
        Write-Host "csm-tensors          -> ../csm-tensors (local)"
    } else {
        Write-Host "csm-tensors          -> GitHub (sibling folder not found)"
    }

    Set-Content -Path fpm.toml -Value $content -NoNewline
    git update-index --skip-worktree fpm.toml
    Write-Host "Marked fpm.toml skip-worktree so local paths are not committed."
} else {
    git update-index --no-skip-worktree fpm.toml 2>$null
    git checkout -- fpm.toml
    Write-Host "Restored GitHub dependencies in fpm.toml and cleared skip-worktree."
}
