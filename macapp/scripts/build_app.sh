#!/bin/bash
# Build "PEAR-TREE Review.app" (release) into macapp/build/. Usage: bash macapp/scripts/build_app.sh
set -euo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
cd "$HERE"
swift build -c release --scratch-path .build-app --product PearTreeReview
swift build -c release --scratch-path .build-app --product ptreview
BIN="$(swift build -c release --scratch-path .build-app --show-bin-path)"
APP="$HERE/build/PEAR-TREE Review.app"
rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources/rte_library"
cp "$BIN/PearTreeReview" "$APP/Contents/MacOS/PearTreeReview"
cp "$BIN/ptreview" "$APP/Contents/MacOS/ptreview"
cp "$HERE/scripts/Info.plist" "$APP/Contents/Info.plist"
# the RTE library the importer aligns against (the big flank archives are not used by the app)
for f in "$REPO"/resources/rte_library/*; do
  case "$f" in *flanks_*) ;; *) cp "$f" "$APP/Contents/Resources/rte_library/";; esac
done
# app icon: regenerate with `python3 macapp/scripts/make_icon.py` when the logo changes
cp "$HERE/scripts/AppIcon.icns" "$APP/Contents/Resources/AppIcon.icns"
# document icon for .peartree files: regenerate with `python3 macapp/scripts/make_doc_icon.py`
cp "$HERE/scripts/DocIcon.icns" "$APP/Contents/Resources/DocIcon.icns"
[ -f "$REPO/peartree_logo.png" ] && cp "$REPO/peartree_logo.png" "$APP/Contents/Resources/"
codesign --force --sign - "$APP" >/dev/null 2>&1 || true
echo "built $APP"
