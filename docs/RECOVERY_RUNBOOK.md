# Recovery Runbook

## 1. Interrupted Acceptance or Validation Run

1. Acceptance runs never overwrite existing non-empty directories. If a run fails partway, inspect `artifacts/runs/<RUN_ID>/COMMANDS.jsonl` and remove the incomplete folder or choose a fresh `RUN_ID`:
   ```sh
   rm -rf artifacts/runs/<FAILED_ID>
   make acceptance RUN_ID=<NEW_ID> PROFILE=full
   ```
2. Clean up orphaned negative-control scratch directories (`.neg-controls-*`) if a process was killed with `SIGKILL`.

## 2. Verifier Rejections (`crosscap-verify`)

- **Source commit mismatch**: Ensure all code edits are committed before running `PROFILE=full`, or omit `--expected-commit` only for diagnostic inspection.
- **Dirty tree rejection**: Commit or stash modified tracked files before `make acceptance PROFILE=full`.
- **Semantic rejection (`NC01..NC07` or real data)**: Inspect the `gate` and `reason` reported on `stderr`. Never alter `ToleranceProfile` thresholds after observing a failure.

## 3. Port Collision on Live Lab Server

If `make lab PORT=8420` fails with `Address already in use`:
```sh
make lab PORT=8421
```

## 4. Storage Budget Recovery

Monitor project size (`du -sh .`) against the 5,000,000,000-byte ceiling. If `target/` or old `artifacts/runs/` accumulate, run `make clean` or prune superseded diagnostic runs while preserving verified release bundles.
