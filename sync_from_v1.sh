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
# Copy the v2 files from a working SedArch_v1 checkout (with v2 applied)
# back into this repository.
# Usage: sync_from_v1.sh /path/to/SedArch_v1
set -e
BASE=51cef30
V1=${1:?usage: sync_from_v1.sh /path/to/SedArch_v1}
HERE=$(cd "$(dirname "$0")" && pwd)
SRC="$V1/SedArch_Python_GUI_v1"
DST="$HERE/SedArch_Python_GUI_v1"
# tracked v1 files changed since the base commit
git -C "$V1" diff --name-only "$BASE" -- SedArch_Python_GUI_v1 \
    | sed 's|^SedArch_Python_GUI_v1/||' > "$HERE/.changed"
cat "$HERE/FILES.txt" "$HERE/.changed" | awk 'NF && !seen[$0]++' > "$HERE/.files"
n=0
while IFS= read -r f; do
    if [ -f "$SRC/$f" ]; then
        mkdir -p "$DST/$(dirname "$f")"
        cp -p "$SRC/$f" "$DST/$f"
        n=$((n + 1))
    else
        echo "missing in v1: $f" >&2
    fi
done < "$HERE/.files"
mv "$HERE/.files" "$HERE/FILES.txt"
rm -f "$HERE/.changed"
echo "copied $n files into $DST"
