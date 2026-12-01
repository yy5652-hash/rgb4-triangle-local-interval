#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
shasum -a 256 -c SHA256SUMS
while IFS=$'\t' read -r command seconds; do
    if [[ "$command" == command ]]; then
        continue
    fi
    read -r -a args <<< "$command"
    printf '\n$ bash run_check.sh %s\n' "$command"
    time bash run_check.sh "${args[@]}"
done < REPLAY.tsv
