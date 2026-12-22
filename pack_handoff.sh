#!/usr/bin/env bash
# Pack the transfer archive built by extract_handoff.sh into one tarball with one checksum.
#   bash pack_handoff.sh        ->  gracilis_transfer_archive_<version>.tar.gz  and  .tar.gz.sha256
# The manifest inside the archive is verified first. The tarball unpacks to a directory named
# after the archive version. Both outputs are untracked.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=${1:-$HERE/handoff}
[ -s "$SRC/MANIFEST.tsv" ] && [ -s "$SRC/VERSION" ] || { echo "no archive at $SRC (run extract_handoff.sh)" >&2; exit 1; }
VER=$(awk -F'\t' '$1 == "archive_version" {print $2}' "$SRC/VERSION")
[ -n "$VER" ] || { echo "no archive_version in $SRC/VERSION" >&2; exit 1; }
(cd "$SRC" && tail -n +2 MANIFEST.tsv | awk -F'\t' '{print $3"  "$1}' | sha256sum -c --quiet) \
  || { echo "manifest check failed: not packing" >&2; exit 1; }
# every file is in the manifest, apart from the manifest itself
n_files=$(cd "$SRC" && find . -type f ! -name MANIFEST.tsv | wc -l)
n_man=$(($(wc -l < "$SRC/MANIFEST.tsv") - 1))
[ "$n_files" -eq "$n_man" ] || { echo "$n_files files but $n_man manifest lines: not packing" >&2; exit 1; }
NAME=gracilis_transfer_archive_$VER
OUT=$HERE/$NAME.tar.gz
tar -C "$SRC" --sort=name --owner=0 --group=0 --numeric-owner \
    --transform "s,^\.,$NAME," -cf - . | gzip -n > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
(cd "$HERE" && sha256sum "$NAME.tar.gz" > "$NAME.tar.gz.sha256")
echo "packed $OUT ($(du -h "$OUT" | cut -f1)), $n_man files + manifest"
cat "$HERE/$NAME.tar.gz.sha256"
