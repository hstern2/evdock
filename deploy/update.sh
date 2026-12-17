#!/usr/bin/env bash
# Run ON the server: pull latest, rebuild, restart. Safe to run repeatedly.
set -euo pipefail
cd "$(dirname "$0")/.."

git pull --ff-only
[ -d .venv ] || python3 -m venv .venv
.venv/bin/pip install -q -r requirements.txt
npm ci --no-audit --no-fund
npm run build
sudo systemctl restart evdock
sleep 2
systemctl is-active evdock
echo "EvDock updated to $(git rev-parse --short HEAD)"
