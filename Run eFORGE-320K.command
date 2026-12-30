#!/bin/bash
# Finder opens the picker. Passing an input path works without GUI automation.
set -eu
script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ -f "$script_dir/mouse/eforge.py" ]]; then
    script_dir="$script_dir/mouse"
fi
interactive=0
if [[ $# -eq 0 ]]; then
    interactive=1
    method=$(/usr/bin/osascript -e 'button returned of (display dialog "Choose the FDR correction across mouse atlas profiles." buttons {"Cancel", "BH", "BY"} default button "BY" cancel button "Cancel" with title "eFORGE-320K")') || exit 0
    set -- --correction "$method"
    input=$(/usr/bin/osascript -e 'POSIX path of (choose file with prompt "Choose a text file of mouse probe IDs, one per line")') || exit 0
else
    input=$1
    shift
fi
python=python3
if [[ -x /opt/homebrew/bin/python3 ]]; then
    python=/opt/homebrew/bin/python3
fi
out="$input.eforge320-$(date +%Y%m%d-%H%M%S)"
"$python" "$script_dir/eforge.py" --f "$input" --label "$(basename -- "$input")" --out "$out" "$@"
if [[ $interactive -eq 1 ]]; then
    /usr/bin/open "$out/results.html"
fi
