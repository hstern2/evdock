#!/usr/bin/env bash
# Run on your laptop: deploy what is pushed to origin/main to appserver.
set -euo pipefail
cd "$(dirname "$0")/.."
[ -z "$(git status --porcelain)" ] || { echo "Uncommitted changes; commit first." >&2; exit 1; }
git push
ssh "${DEPLOY_HOST:-appserver}" 'cd evdock && deploy/update.sh'
