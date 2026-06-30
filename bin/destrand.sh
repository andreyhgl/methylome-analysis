#!/bin/bash -l

# destrand.sh
# Merge adjacent CpG positions (forward + reverse strand) in Bismark 
# coverage files
#
# Coverage file header:
# Input:  chr  start  end  meth_pct  count_M  count_U
# Output: same format with adjacent positions merged
#
# Usage:
# destrand.sh sample.cov.gz destranded_sample.cov.gz

#  chr   start     end strand coverage numCs numTs
#1   1 3050095 3050095      *       32    23     9
#2   1 3050096 3050096      *       19    15     4
#3   1 3050195 3050195      *       31    20    11
#4   1 3050196 3050196      *       38    24    14


INPUT="$1"
OUTPUT="$2"

zcat "$INPUT" | sort -k1,1 -k2,2n | awk '
BEGIN {
  OFS = "\t"       # output field separator
  prev_chr = ""
  prev_start = -1
  prev_M = 0
  prev_U = 0
}
{
  chr = $1; start = $2; end = $3; M = $5; U = $6

  # Check if this position is the reverse strand partner of the previous
  if (chr == prev_chr && start == prev_start + 1) {
    # Merge: sum counts, recalculate methylation percentage
    total_M = prev_M + M
    total_U = prev_U + U
    total = total_M + total_U
    pct = (total > 0) ? (100 * total_M / total) : 0
    print prev_chr, prev_start, prev_start, pct, total_M, total_U

    # Reset so next line starts fresh
    prev_chr = ""
    prev_start = -1
  } else {
    # Print previous unpaired position (singleton)
    if (prev_chr != "") {
        print prev_chr, prev_start, prev_start, prev_pct, prev_M, prev_U
    }
    # Store current position
    prev_chr = chr
    prev_start = start
    prev_pct = $4
    prev_M = M
    prev_U = U
  }
}
END {
  # Print last position if unpaired
  if (prev_chr != "") {
    print prev_chr, prev_start, prev_start, prev_pct, prev_M, prev_U
  }
}' | gzip > "$OUTPUT"