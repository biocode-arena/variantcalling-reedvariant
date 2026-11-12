#!/bin/sh
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
if [ ! -x "$DIR/vc" ]; then
  sh "$DIR/build.sh"
fi
exec "$DIR/vc" "$1" "$2" "$3" "$4"
