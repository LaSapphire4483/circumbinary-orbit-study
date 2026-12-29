#!/bin/bash
# Recompute derived tables in a scratch copy, no new long integrations.
set -euo pipefail
. ./environment.sh
bash inputs.sh
sha256sum --quiet -c raw.sha256
python -c 'from probes import build, probes; build(); probes()'
for p in audit_old score contrasts response checks; do python -u "$p.py"; done
if test -f scored.sha256; then sha256sum --quiet -c scored.sha256; fi
