#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Commit everything and add an annotated tag.
# usage: scripts/checkpoint.sh <tag> "<message>"
set -euo pipefail
[ $# -eq 2 ] || { echo "usage: $0 <tag> \"<message>\"" >&2; exit 1; }
tag="$1"; msg="$2"
cd "$(git rev-parse --show-toplevel)"
git add -A
if git diff --cached --quiet; then
  echo "Nothing new to commit; tagging current HEAD."
else
  git commit -m "Checkpoint ${tag}: ${msg}"
fi
git tag -a "${tag}" -m "${msg}"   # fails if the tag exists; never moves an old tag
echo "Created ${tag}. Publish it with: git push --follow-tags"
