#!/bin/sh
# Compiles the caller into this directory (vc). Needs only g++ and pthreads.
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
g++ -O2 -std=c++17 -pthread -Wall -o "$DIR/vc" "$DIR/vc.cpp"
