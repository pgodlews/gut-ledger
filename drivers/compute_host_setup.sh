#!/usr/bin/env bash
# One-time compute-host setup, detached so a dropped ssh session doesn't kill the index build.
# Export GUT_METAPHLAN_SHA256_FILE and GUT_HUMANN_SHA256_FILE first (see README).
# Usage (on the compute host): mkdir -p ~/microbiome/logs && nohup drivers/compute_host_setup.sh > ~/microbiome/logs/setup.log 2>&1 &
set -euo pipefail
cd "$(dirname "$0")/.."
export GUT_ROOT="${GUT_ROOT:-$HOME/microbiome}"
export GENOMES_ROOT="${GENOMES_ROOT:-$HOME/genomes}"
mkdir -p "$GUT_ROOT/logs"
python3 run.py setup
