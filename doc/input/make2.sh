#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
"${PYTHON:-python3}" doc/build_manual.py
"${PYTHON:-python3}" doc/check_docs.py
