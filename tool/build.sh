#!/bin/sh
set -eu
cd "$(dirname "$0")"
${CXX:-g++} -std=c++17 -O3 -march=native -pthread -fopenmp -Wall -Wextra -o weft main.cpp -L/opt/nbb-agent-env/lib -Wl,-rpath,/opt/nbb-agent-env/lib -l:libz.so.1
