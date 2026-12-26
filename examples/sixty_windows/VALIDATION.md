# Validation and limits

Run these commands from a disposable checkout. Rebuilding replaces the notebook and manifest.

```bash
python3 build_notebook.py
python3 -m unittest discover -s tests -v
python3 -O -m unittest discover -s tests -v
python3 -m arithmon_k3 run --mode offline --out sample
python3 tools/check_release.py sample/*.zip
python3 -m pip install -r requirements-atlas.txt
python3 tools/test_polydisk_checker.py sample/polydisk_radii.csv
```

The standard-library tests include corrupted mathematical values with regenerated checksums, altered diagrams, notebook cell mutations, inconsistent mode declarations, unsafe archive layouts and contradictory verifier logs. Synthetic logs exercise parsing only.

The independent table reader solves the three linear equations for normalized squared coordinates with SymPy. For each of 60 charts, three radicands, two endpoints and two faces it tests strict polynomial positivity on a closed interval. Endpoints are tested explicitly, and rational root counting detects interior tangencies. It checks the entire set of failing radicands at the upper endpoint. The tests reject shifted intervals, altered indices, missing and extra rows, a double root and a boundary root. Both implementations rely on the same [mathematical reduction](POLYDISK_RADII.md).

The optional mpmath script illustrates complex witnesses numerically. It does not enter the exact verdict. Source hashes and timestamps do not prove that the claimed environment was used. Obtain the distribution digest independently before relying on its reference values.
