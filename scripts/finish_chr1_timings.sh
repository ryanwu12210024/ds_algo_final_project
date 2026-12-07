#!/bin/bash
# Resume all five timing blocks, backing off after a memory-pressure stop.
set -eu

cd "$(dirname "$0")/.."
runner=("$HOME/miniconda3/bin/python" scripts/chr1_steps.py)
errors=$(mktemp -t chr1-timing-errors)
trap 'rm -f "$errors"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

for block in 1 2 3 4 5; do
    while true; do
        if "${runner[@]}" time "$block" 2>"$errors"; then
            cat "$errors" >&2
            break
        else
            rc=$?
        fi
        cat "$errors" >&2
        case "$(tail -n 1 "$errors")" in
            *"macOS reports elevated memory pressure."*|*"memory pressure remained elevated for "*|*"swap growth exceeded configured limit")
                echo "Block $block stopped for memory pressure or swap growth. Retrying in 5 minutes." >&2
                sleep 300
                ;;
            *) exit "$rc" ;;
        esac
    done
done

"${runner[@]}" status
