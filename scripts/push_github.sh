#!/usr/bin/env bash
set -euo pipefail

if [ $# -lt 1 ]; then
  echo "Usage: bash scripts/push_github.sh <github-remote-url>"
  echo "Example: bash scripts/push_github.sh https://github.com/distanceandapple-cpu/RealPanel-ST.git"
  exit 1
fi

REMOTE_URL="$1"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

if git remote get-url origin >/dev/null 2>&1; then
  git remote set-url origin "$REMOTE_URL"
else
  git remote add origin "$REMOTE_URL"
fi

echo "Pushing branch 'main' and tag 'v0.2.0' to $REMOTE_URL ..."
git push -u origin main
git push origin v0.2.0
echo "Done."
