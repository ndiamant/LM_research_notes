# Cardioid

## Notes

- 2026-12-19: [Revised cardioid candidate regions (control-only non-overlapping 500 bp consensus, n_sets >= 10 active / >= 2 exclude, contiguous flank null audit, day 3.5 harvest confirmation) and launch of 100-epoch from-scratch conditional SMFNet — cross-listed in smfnet](../smfnet/2026-12-19/cardioid-ci-regions-and-scratch-training.md)
- 2026-12-18: [What the 59 peak sets are (Ci = CRISPRi control, Myocd = MYOCD KD, numbers = cell-state clusters shared by both conditions), a 654k-element consensus merge, inferred cluster cell states, and a molecule-level probe in the 002_1/002_3 Fiber-seq showing even single-set peaks are open in a real minority of molecules (about 20x their flank null) rather than being noise; recommended SMFNet candidate regions are all 59 merged at n_sets >= 2 (434,804 elements), and a matched Ci_k/Myocd_k reproducibility filter is useless](2026-12-18/cardioid-peak-sets-structure-and-fiberseq-match.md)
- 2026-12-18: [Downloaded the 59 cardioid BPNet peak sets (Ci, Combin, Myocd; 1 kb narrowPeak with coordinates only) from mitra to Sherlock `$SCRATCH`; sizes verified, one source-side corrupt record in Ci_2](2026-12-18/cardioid-bpnet-peaks-download.md)
