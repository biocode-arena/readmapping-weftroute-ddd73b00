#!/bin/sh
set -eu
here=$(dirname "$0")
if [ ! -x "$here/weft" ]; then "$here/build.sh"; fi
exec "$here/weft" "$@"
