#!/bin/sh
# SedArch - stratigraphic forward modelling
# Copyright (C) 2026 Prashant Dhote (pdhoteg@gmail.com)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. This program is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
# Public License for more details. You should have received a copy of the
# GNU General Public License along with this program (the LICENSE file);
# if not, see <https://www.gnu.org/licenses/>.
# Copy the SedArch v2 files over a SedArch_v1 checkout.
# Usage: apply_v2.sh /path/to/SedArch_v1
set -e
BASE=51cef30
V1=${1:?usage: apply_v2.sh /path/to/SedArch_v1}
HERE=$(cd "$(dirname "$0")" && pwd)
SRC="$HERE/SedArch_Python_GUI_v1"
DST="$V1/SedArch_Python_GUI_v1"
[ -d "$DST/sedarch" ] || { echo "not a SedArch_v1 checkout: $V1" >&2; exit 1; }
if [ -d "$V1/.git" ]; then
    head=$(git -C "$V1" rev-parse --short=7 HEAD)
    [ "$head" = "$BASE" ] || echo "warning: SedArch_v1 is at $head, v2 is based on $BASE" >&2
fi
n=0
skipped=0
while IFS= read -r f; do
    [ -n "$f" ] || continue
    # results kept out of the repository (.gitignore: result.gridb, run.log,
    # *.ckpt) are not here: running the example writes them again
    if [ ! -f "$SRC/$f" ]; then
        skipped=$((skipped + 1))
        continue
    fi
    mkdir -p "$DST/$(dirname "$f")"
    cp -p "$SRC/$f" "$DST/$f"
    n=$((n + 1))
done < "$HERE/FILES.txt"
echo "copied $n files into $DST"
[ "$skipped" -eq 0 ] || echo "skipped $skipped listed files not in this copy (results: run the examples to write them)"
