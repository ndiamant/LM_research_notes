---
title: Downloaded cardioid BPNet peak sets from mitra to Sherlock scratch
date: 2026-12-18
project: cardioid
agent: Claude Code (claude-opus-5-5)
status: draft
sources:
  - https://mitra.stanford.edu/kundaje/ryanzhao/cardioid/peaks/
tags: [data, download, peaks, narrowPeak, cardioid, sherlock]
---

# Summary

Downloaded all 59 `*_peaks_bpnet.narrowPeak` files from Ryan Zhao's public
cardioid directory on mitra into `$SCRATCH/cardioid_peaks/peaks/` on Sherlock
(368 MB, 9.64 M peaks). Every file matches the server's byte size, and one was
also compared byte for byte. `Ci_2_peaks_bpnet.narrowPeak` has one corrupt
record, and the corruption is in the source file as well.

# Key Points

- Location: `$SCRATCH/cardioid_peaks/peaks/` (`/scratch/users/diamant/...`).
  `$SCRATCH` is purged after 90 days without modification. Move the files to
  `$OAK` if they need to be kept.
- Files: 28 `Ci_*` samples (Ci_0–29, missing 9 and 15), 2 `Combin_*`
  (30, 31) and 29 `Myocd_*` samples (Myocd_0–29 with 15 split into 15-0 and
  15-1, missing 7 and 24). Each file was last modified on the server on
  2024-06-22.
- Format: 10-column narrowPeak with fixed 1000 bp peaks. Only chrom, start,
  end and summit offset (500) are filled in; name, score, strand, signal,
  p and q values are all `.`. So these are BPNet-style peak/region lists
  with no peak strengths.
- Genome: chr1–22, X, Y, which points to human (probably hg38, but that is an
  inference; the directory does not say).
- What `Ci`, `Myocd` and `Combin` mean, and what the numbers index, is not
  documented in the directory. Ask Ryan Zhao.

# Details

The source is a flat Apache listing with no subdirectories, so a recursive
`wget` was enough. The job ran on a compute node inside an interactive Slurm
allocation (job 56243625, host sh04-03n07), not on a login node.

```bash
mkdir -p $SCRATCH/cardioid_peaks && cd $SCRATCH/cardioid_peaks
wget -q -r -np -nH --cut-dirs=3 -R "index.html*" -e robots=off \
     https://mitra.stanford.edu/kundaje/ryanzhao/cardioid/peaks/
```

Verification:

```bash
cd $SCRATCH/cardioid_peaks/peaks
# every local size equals the server Content-Length (0 mismatches)
for f in *.narrowPeak; do
  r=$(curl -sI https://mitra.stanford.edu/kundaje/ryanzhao/cardioid/peaks/$f \
      | grep -i content-length | tr -dc 0-9)
  [ "$r" = "$(stat -c %s $f)" ] || echo MISMATCH $f
done
sha256sum *.narrowPeak > ../SHA256SUMS   # $SCRATCH/cardioid_peaks/SHA256SUMS
awk '$3-$2!=1000' *.narrowPeak | wc -l   # 1 malformed record
```

`du -sh` reports 213 MB because Lustre compresses on disk. The apparent size
is 368 MB.

**Corrupt record in `Ci_2`.** Line 22605 of `Ci_2_peaks_bpnet.narrowPeak` is
`chr10<TAB>43361900<TAB>433` followed by about 131 k NUL bytes and no other
fields. The next line jumps to `chr10 87622312`. A `cmp` against a fresh
`curl` of the server copy shows the two files are identical, so the
corruption is in the source file. It looks like a truncated or failed write
when the file was made. The chr10 peaks between about 43.36 Mb and
87.62 Mb are probably missing from this sample (an inference). Drop or
repair that line before using the file with tools that parse BED strictly.

# Related Notes

None yet. This is the first note in the `cardioid` project.

# Open Questions

- What do the `Ci`, `Myocd` and `Combin` prefixes and numbers stand for
  (cell types, conditions, time points, clusters)?
- Which genome build is this? (hg38 is assumed, not checked.)
- Should a corrected `Ci_2` be requested from the author?

# Sources

- https://mitra.stanford.edu/kundaje/ryanzhao/cardioid/peaks/ (accessed
  2026-12-18)
