#!/usr/bin/env bash
# Run ON the server once (Ubuntu/Debian): install deps, install service, first build.
set -euo pipefail
cd "$(dirname "$0")/.."
sudo apt-get update
sudo apt-get install -y git python3 python3-venv python3-pip nodejs npm
sudo install -m 644 deploy/evdock.service /etc/systemd/system/evdock.service
sudo systemctl daemon-reload
sudo systemctl enable evdock
deploy/update.sh
