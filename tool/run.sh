#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
[ -x "$base/genecaller" ] || "$base/build.sh"
exec "$base/genecaller" "$1" "$2" "${3:-1}"
