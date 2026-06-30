#!/bin/bash -l

# destrand_check.sh
# Randomly verify destranding by comparing a position between files
#
# Usage: bash destrand_check.sh destranded.cov.gz original.cov.gz

DESTRANDED="$1"
ORIGINAL="$2"

# Pick a random position from the destranded file
POS=$(zcat "$DESTRANDED" | shuf -n 1)
CHR=$(echo "$POS" | awk '{print $1}')
START=$(echo "$POS" | awk '{print $2}')
D_M=$(echo "$POS" | awk '{print $5}')
D_U=$(echo "$POS" | awk '{print $6}')

echo "=== Destranded ==="
echo "$POS"

echo ""
echo "=== Original ==="
ORIG=$(zcat "$ORIGINAL" | awk -v c="$CHR" -v s="$START" '$1==c && ($2==s || $2==s+1)')
echo "$ORIG"

echo ""
echo "=== Verification ==="
O_M=$(echo "$ORIG" | awk '{sum += $5} END {print sum}')
O_U=$(echo "$ORIG" | awk '{sum += $6} END {print sum}')
O_LINES=$(echo "$ORIG" | wc -l)

echo "Original lines found: $O_LINES"
echo "Sum count_M: $O_M (destranded: $D_M)"
echo "Sum count_U: $O_U (destranded: $D_U)"

if [[ "$O_M" -eq "$D_M" && "$O_U" -eq "$D_U" ]]; then
    echo "PASS"
else
    echo "FAIL"
fi