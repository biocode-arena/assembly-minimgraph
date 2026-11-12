#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
g++ -O3 -march=native -flto -std=c++17 -pthread "$SCRIPT_DIR/src/main.cpp" -o "$SCRIPT_DIR/assembler"
chmod +x "$SCRIPT_DIR/assembler"
