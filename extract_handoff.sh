#!/usr/bin/env bash
# Build the untracked transfer archive handoff/ (see extract_handoff.py and docs/handoff/).
# Box files are fetched read-only from $AWS_BOX_HOST (from box.local.env if present);
# --no-box leaves them out. --self-test runs the tests on a tiny fake tree.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
if [[ -z ${AWS_BOX_HOST:-} && -f $HERE/box.local.env ]]; then
  # shellcheck disable=SC1091
  source "$HERE/box.local.env"
fi
export AWS_BOX_HOST=${AWS_BOX_HOST:-}
exec python3 "$HERE/extract_handoff.py" "$@"
