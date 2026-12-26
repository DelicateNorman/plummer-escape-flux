#!/bin/sh
set -eu
cd "$(dirname "$0")"
for s in lower upper controls independent
do
  python3 -B "$s.py"
done
