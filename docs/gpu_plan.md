# GPU paper: planning notes, 2026-12-26

Status: planning and reconnaissance only. The GPU port of SBWT/HKS will be done by Anastasia Diseth and
Klara Sladecova. No GPU code is written here.

## Decided
- Order: (1) HKS methods paper, which does not mention GPUs; (2) GPU paper; (3) probabilistic labels, own paper.
- GPU paper: fast lookup and fast relabelling, motivated by mining cancer short reads (idea from Floris Barthel).
- CUDA only, at least for now.
- Not in it: probabilistic labels, recursive optimisation.

## Facts that shape it
- Labels are stored apart from the k-mer index, so relabelling needs no index rebuild. Priming for a k is one scan.
- Human index with s = 63: about 10.4 GiB. Without the LCS array, using a suffix-group bit vector: about 7.1 GiB (estimate).
- CPU today: about 84 Mb/s on 32 threads, so about 18 min for a 30x human genome. The batched lookup in
  "Batch, Prefetch, Skip, Orient, Squeeze" should improve this and is the CPU baseline to beat.
- turso has A100, H200 and V100 nodes.

## Prior work
- H. Kahkonen, MSc thesis, Helsinki: SBWT k-mer membership on GPUs. Code: github.com/epicharri/sbwt_gpu.
  The repository page gives no numbers. The thesis itself still has to be read.
- F. Kurpicz and M. Paris, arXiv 2610.33889 (October 2026): BWT construction on a GPU by prefix-free parsing.
  RTX 3090, 24 GB. Input limited to 4 GiB. Does not cover k-mer sets or the SBWT. Reports about 20.4 bytes of device
  memory per character for libcubwt, so about 127 GB for human on both strands (6.2 G characters).
- Multi-GPU suffix array of a human genome in 3.44 s on a DGX-1 (doi 10.1145/3307681.3325961).

## Open questions
1. What did the thesis measure, and on what hardware? Is its code a starting point?
2. Starting point: the batched code in the sbwt crate, or a fresh design? (left open)
3. Does streaming search with left contraction suit a GPU, or is it better to look up many reads independently?
4. Which step of the input path is the limit: disk, gzip decompression, parsing and packing, or transfer to the GPU?
   Expected: gzip, which is serial within a file. Measure each step before promising a speed-up.
5. Which cancer read sets are open access, and which tumours have matched long reads as truth?
6. Is construction in scope, or only lookup, priming and relabelling?
