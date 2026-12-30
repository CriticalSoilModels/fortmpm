#!/bin/sh
# Switch fpm.toml dependencies between local sibling folders and GitHub URLs.
#   pixi run deps-local    use sibling folders when present, and mark fpm.toml skip-worktree
#   pixi run deps-github   restore GitHub URLs from git and clear skip-worktree
set -eu

repo_root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$repo_root"

mode="${1:-}"
case "$mode" in
   local)
      # Restore clean tracked version first so switching is idempotent
      git update-index --no-skip-worktree fpm.toml 2>/dev/null || true
      git checkout -- fpm.toml

      if [ -d "../critical-soil-models" ]; then
         sed -i 's|^critical-soil-models = .*|critical-soil-models = { path = "../critical-soil-models" }|' fpm.toml
         echo "critical-soil-models -> ../critical-soil-models (local)"
      else
         echo "critical-soil-models -> GitHub (sibling folder not found)"
      fi

      if [ -d "../csm-tensors" ]; then
         sed -i 's|^csm-tensors = .*|csm-tensors = { path = "../csm-tensors" }|' fpm.toml
         echo "csm-tensors          -> ../csm-tensors (local)"
      else
         echo "csm-tensors          -> GitHub (sibling folder not found)"
      fi

      git update-index --skip-worktree fpm.toml
      echo "Marked fpm.toml skip-worktree so local paths are not committed."
      ;;
   github)
      git update-index --no-skip-worktree fpm.toml 2>/dev/null || true
      git checkout -- fpm.toml
      echo "Restored GitHub dependencies in fpm.toml and cleared skip-worktree."
      ;;
   *)
      echo "Usage: $0 {local|github}" >&2
      exit 1
      ;;
esac
