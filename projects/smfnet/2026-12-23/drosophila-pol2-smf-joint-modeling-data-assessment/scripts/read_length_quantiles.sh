#!/usr/bin/env bash
# Exact read-length quantiles and depth-by-window-width from a *_read_stats_*.bed.gz.
#
# Usage: read_length_quantiles.sh <LABEL> <read_stats.bed.gz>
#
# Restricted to the six usable dm6 chromosomes (chr2L chr2R chr3L chr3R chr4 chrX
# = 133,880,608 bp). Builds a 1 bp-resolution length histogram, so quantiles are
# exact rather than interpolated from buckets. "depth" at width W is the coverage
# contributed by reads >= W, i.e. sum(len for len >= W) / genome -- the quantity
# that limits how wide a training window can be.
set -euo pipefail
zcat "$2" | awk -F'\t' -v M="$1" '
 $1~/^chr(2L|2R|3L|3R|4|X)$/{ n++; L=$5; tot+=L; h[L]++; if(L>mx)mx=L }
 END{ G=133880608;
   printf "##%s\treads %d\tbases %.4e\tdepth %.0fx\tmean %.0f\tmax %d\n", M,n,tot,tot/G,tot/n,mx;
   split("1 5 10 25 50 75 90 95 99 99.9",q," "); qi=1; c=0;
   printf "##%s quantiles:", M;
   for(l=0; l<=mx; l++){ if(!(l in h)) continue; c+=h[l];
     while(qi<=10 && c >= n*q[qi]/100){ printf "  p%s=%d", q[qi], l; qi++ } }
   printf "\n";
   split("1024 2048 3072 4096 6144 8192 12288 16384 24576", w, " ");
   for(i=1;i<=9;i++){ rn=0; rb=0;
     for(l=w[i]; l<=mx; l++) if(l in h){ rn+=h[l]; rb+=h[l]*l }
     printf "W\t%s\t%d\t%d\t%.2f\t%.1f\n", M, w[i], rn, 100*rn/n, rb/G }
 }'
