#!/usr/bin/env bash
# Verify that samtools/htslib decodes gc-splitter's BAM and CRAM output to
# exactly the expected SAM records.
#   scripts/check_with_samtools.sh target/release/gc-splitter
set -euo pipefail
bin=$(realpath "$1")
cd "$(dirname "$0")/../tests/data"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

for name in edge dorado_300; do
    for fmt in bam cram; do
        "$bin" -i "$name.bam" -o "$tmp/$name.$fmt" --no-pg 2>/dev/null
        samtools quickcheck -u "$tmp/$name.$fmt"
        diff <(samtools view --no-PG -h "$tmp/$name.$fmt") "$name.expected.sam"
        echo "ok: $name.$fmt"
    done
done
