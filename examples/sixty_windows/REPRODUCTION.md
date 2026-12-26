# Reproduction protocol

Use the directory containing this file. For a public comparison, work in a new directory for each run. Record the **companion** Git revision or distribution SHA-256 separately from the **atlas** revision below. Python 3.12 is the reference environment for notebook generation.

## Local calculation

Run the [notebook](K3_One_Surface_Sixty_Windows.ipynb) unchanged, or run the CLI. The notebook carries the scientific source and build manifest. The CLI additionally supplies an external reader. Neither requires network access in offline mode.

```bash
python3 -m arithmon_k3 run --mode offline --out local
python3 -m arithmon_k3 audit local/*.zip
python3 tools/check_release.py local/*.zip
```

For a notebook receipt, replace the path with the downloaded ZIP and use the exact notebook used for the run.

```bash
python3 tools/check_release.py receipt.zip --notebook K3_One_Surface_Sixty_Windows.ipynb
```

The check compares scientific code cells with the distributed manifest. Keep a clean copy of the distribution. Editable settings, explanatory text and saved outputs are outside that cell hash. Compare the whole notebook with its distributed SHA-256 for byte identity. A receipt records declared provenance and cannot authenticate who ran the computation.

## Replaying the atlas

Git and network access are required for the default source. For local reproduction from an existing clone, append `--repo-source /absolute/path/to/K3` pointing to a repository containing the pinned revision. The script creates an isolated checkout of that revision and checks the verifier digest. No failure falls back to another mode.

```bash
python3 -m pip install -r requirements-atlas.txt
python3 -m arithmon_k3 run --mode quick --out integrity
python3 tools/check_release.py integrity/*.zip
python3 -m arithmon_k3 run --mode atlas --out coverage
python3 tools/check_release.py coverage/*.zip
python3 -I tools/check_polydisk_radii.py coverage/polydisk_radii.csv
```

| Mode | Additional work beyond local geometry |
|---|---|
| offline | None |
| quick | Checks public files, including three digest-only certificates. No atlas replay or coverage recomputation. |
| atlas | Runs five replays with 39 checks and 17 negative controls. Recomputes 71,807,792 coverage boxes and compares ten fields. Three certificates remain digest-only. |

Both atlas modes report five declared stale pins. Read the log before citing the result. Auditing an existing archive checks the recorded log and recomputes local geometry. Only a new full run recomputes coverage.

## Comparing two runs

Compare the same mode and profile against the expected result digest in [claims.json](claims.json). Keep both ZIPs, external digests, UTC timestamps, software versions and exit statuses. ZIP digests may differ even when the mathematical results match. Report a same-author repeat separately from a third-party replication. A partial run supplies no result for a larger domain. The optional `--charts-only` CLI omits the two branch tests and is excluded from release comparisons.

Package version `1.0.0rc3`, proposed tag `v1.0.0-rc3`, receipt format `arithmon.k3.receipt/1`. Read earlier formats with their original distributions. Keep historical receipts byte-for-byte unchanged.
