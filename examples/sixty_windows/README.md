# One Surface, Sixty Windows

**Arithmon · K3 coordinate geometry · 1.0.0rc3 · pre-release**

How far can we vary two complex coordinates before one of the square roots defining a chart must branch? Keep the same point on the surface, and change only the coordinates used to describe it.

[Open the notebook](K3_One_Surface_Sixty_Windows.ipynb) · [Français](RESUME_FR.md) · [Scope](CLAIMS.md) · [Reproduce the calculation](REPRODUCTION.md) · [Validation](VALIDATION.md) · [MIT](LICENSE)

## Start with one chart

Open the notebook in Jupyter or upload it to Colab. Run all cells in a fresh Python 3.11+ kernel. The default experiment uses the standard library only. It needs no account, downloads or mounted storage when run locally. Save the receipt ZIP before closing a temporary runtime.

Set `SELECTED_S = (3, 4, 5)` and change `SELECTED_G` from 0 to 2. At the first gauge the elementary triangle estimate already reaches the last safe step. At the second it misses a step. Return to the default chart and see why stopping at radius one would hide the first zero.

| Solved indices | Gauge | Triangle estimate | Last safe step | First disk with a zero |
|---|---:|---:|---:|---:|
| 3, 4, 5 | 0 | 261 | 261 | 262 |
| 3, 4, 5 | 2 | 281 | 282 | 283 |
| 1, 2, 4 | 3 | 35553 | 68216 | 68217 |

Divide each entry by 65536. The continuous critical radius lies strictly above the safe endpoint and at or below the next one. These are relative coordinate radii at one point. They give no intrinsic distance or global metric error bound.

## Reproduce the calculation from a terminal

Run from the directory containing this file.

```bash
python3 -m arithmon_k3 run --mode offline --out out
python3 -m arithmon_k3 audit out/*.zip
```

A second implementation checks the exported table directly by rational linear algebra and root counting, without importing the notebook package.

```bash
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
python3 -P tools/check_polydisk_radii.py out/polydisk_radii.csv
```

The optional atlas experiment replays a [pinned publication](https://github.com/Arithmon/K3/tree/5099b353ced04e9d3736ac0be3c874a8af998937). Its coverage calculation and the local branch experiment answer different questions. Three atlas artifacts are checked by digest only. This release contains no global Ricci-flat metric certificate.

## Mathematical notes

[Real-part bounds](REAL_PART_BOUNDS.md) derive the short-radius criterion. [Polydisk radii](POLYDISK_RADII.md) give the two-face argument for the entire grid. The [machine-readable reference](claims.json) records the expected results, separate from the observations in each receipt.
