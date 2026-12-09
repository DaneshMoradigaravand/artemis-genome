#!/usr/bin/env bash
# Wrap dist/Artemis.app in a compressed disk image with an /Applications link.
#   packaging/make_dmg.sh <output.dmg>
set -euo pipefail
out="${1:?usage: make_dmg.sh output.dmg}"
stage="$(mktemp -d)"
cp -R dist/Artemis.app "$stage/"
ln -s /Applications "$stage/Applications"
hdiutil create -volname "Artemis" -srcfolder "$stage" -ov -format UDZO "$out"
rm -rf "$stage"
