#!/usr/bin/env bash
set -euo pipefail
. ./environment.sh
sha256sum --quiet -c registration.sha256
sha256sum --quiet -c raw.sha256
python -c 'from driver import build; build()'
python stateaudit.py
python measure.py
python verdict.py
python verify.py
