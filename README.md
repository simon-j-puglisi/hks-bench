# hks-bench

Benchmarks for the HKS methods paper, run on turso.

## Cliffy repstats
1. Login node: `bash scripts/fetch_cliffy.sh` (ends with `FETCH_DONE`)
2. Login node: `bash scripts/submit_repstats.sh` (ends with `SUBMITTED`)

## Fallback experiment (k = 63 to 31 on HG002)
1. Login node: `bash -l scripts/fetch_hks.sh` (ends with `HKS_FETCH_DONE`)
2. Login node: `bash scripts/submit_fallback.sh` (ends with `SUBMITTED`)

Summary: `~/proj/hks-bench-runs/fallback/summary.tsv`.

## Microbial experiment (HumGut, against Kraken2)
Needs HKS built (above). Login node: `bash scripts/submit_micro.sh pilot`. Design and expectations: `docs/microbial.md`.
Test: `bash tests/run_micro.sh HKS_BINARY KRAKEN_DIR`.

Data: `~/proj/hks-bench-data`. Tools: `~/proj/hks-bench-tools`. Results and logs: `~/proj/hks-bench-runs`.
Local test of the whole chain: `bash tests/run_local.sh`. After any script change: `bash scripts/stamp_version.sh`.
