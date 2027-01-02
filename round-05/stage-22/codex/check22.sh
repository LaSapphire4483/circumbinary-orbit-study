#!/usr/bin/env bash
set -euo pipefail
sha256sum --quiet -c freeze.sha256
sha256sum --quiet -c analysis.sha256
python3 controls.py
python3 score.py
python3 roots.py
python3 verdict.py
python3 plot.py
