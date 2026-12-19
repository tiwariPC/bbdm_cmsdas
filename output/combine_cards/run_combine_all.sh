#!/usr/bin/env bash
set -euo pipefail

# Run from a CMSSW environment with Combine available.
# Outputs (higgsCombine*.root) are written next to the datacards.
CARDS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${CARDS_DIR}"

for card in datacard_*.txt; do
  base=$(basename "${card}" .txt)
  # Goodness of fit (saturated): on data, then on toys for the p-value
  combine -M GoodnessOfFit -d "${card}" --algo=saturated -n ."${base}"
  combine -M GoodnessOfFit -d "${card}" --algo=saturated -t 200 --toysFrequentist -n ."${base}".toys
  # Asymptotic CLs 95% CL upper limit on the signal strength r
  combine -M AsymptoticLimits -d "${card}" -n ."${base}"
done

echo "Combine outputs in: ${CARDS_DIR}"
