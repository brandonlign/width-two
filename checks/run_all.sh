#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 threshold.py
python3 roots.py
python3 crosscheck.py
