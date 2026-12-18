#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ ! -s bubbleSuddenExpansion.re2 ]]; then
    if [[ -s bubbleSuddenExpansion.re2.gz ]]; then
        gzip -dc bubbleSuddenExpansion.re2.gz > bubbleSuddenExpansion.re2
    else
        python3 make_mesh.py
    fi
fi
# Keep the user's normal NekRS MPI launcher and allow additional launcher args.
if [[ "$#" -eq 0 ]]; then set -- 4; fi
exec nrsmpi bubbleSuddenExpansion "$@"
