"""Run from this directory or pass the exported table as a command-line argument."""
import sys
from pathlib import Path
from check_polydisk_radii import check, positive, T, Poly

raw = Path(sys.argv[1]).read_bytes()
check(raw)
rows = raw.splitlines(keepends=True)
if positive(Poly(T**2, T)) or positive(Poly(1-T, T)):
    raise RuntimeError("Missed double or endpoint root")
for case in (raw.replace(b"68216,68217", b"68217,68218"),
             raw.replace(b"68216,68217", b"68215,68216"),
             b"".join(rows[:-1]), raw + rows[-1],
             raw.replace(b"5317,5318,0", b"5317,5318,1")):
    if case == raw:
        raise RuntimeError("Mutation had no effect")
    try:
        check(case)
    except ValueError:
        continue
    raise RuntimeError("Accepted incorrect table")
print("Five malformed tables and two nonpositive polynomials rejected")
