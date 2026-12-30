#!/bin/sh
# Runs the first program of README.md as a program outside of sci would be, and
# compares what it prints with what its comment says.
set -e
here=$(cd "$(dirname "$0")/.." && pwd)
to=$(mktemp -d)
trap 'rm -rf "$to"' EXIT
awk '/^```nox$/ { on = 1; next } /^```$/ { if (on) exit } on' "$here/README.md" > "$to/program.nox"
cp -r "$here" "$to/sci"
echo 'deps := .{ .sci = .{ .path = "sci" } };' > "$to/build.nox"
cd "$to"
found=$(nox run program.nox)
[ "$found" = "[1.0, 3.0]" ] || { echo "README.md: the program prints '$found'"; exit 1; }
echo "README.md: ok"
