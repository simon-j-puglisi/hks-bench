# hks-bench

Benchmarks for the HKS methods paper, run on turso.

## Cliffy repstats
1. Login node: `bash scripts/fetch_cliffy.sh` (ends with `FETCH_DONE`)
2. Login node: `bash scripts/submit_repstats.sh` (ends with `SUBMITTED`)

Data: `~/proj/hks-bench-data`. Tools: `~/proj/hks-bench-tools`. Results and logs: `~/proj/hks-bench-runs`.
Local test of the whole chain: `bash tests/run_local.sh`. After any script change: `bash scripts/stamp_version.sh`.
