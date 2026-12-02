#!/usr/bin/env bash
# Regenerates every deterministic JSON result file for BioSystems 258 (2025) 105608.
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.cargo/bin:$PATH"
cargo build --release
BIN=target/release/falsifiability_sim
mkdir -p ../results
for assay in analytical binary_projection stochastic_resonance predictability_horizon scale_dependent; do
  echo "== $assay $(date -u +%H:%M:%SZ)"
  "$BIN" "$assay" out=../results
done
echo "== done $(date -u +%H:%M:%SZ)"
