#!/usr/bin/env bash
set -euo pipefail
rm -rf build dist *.egg-info .pytest_cache .ruff_cache .mypy_cache __pycache__
echo "Cleaned."
