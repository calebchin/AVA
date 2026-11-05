#!/bin/zsh
# usage: ./run_seed.sh N [workers]   -> runs seed N, then writes seed_N/manifest.csv. Resumable.
cd "$(dirname "$0")"
venv/bin/python scripts/run_inference.py --seed $1 --workers ${2:-4} && venv/bin/python scripts/make_manifest.py seed_$1
