# Quantitative permanental dominance for real rank at most two

Six exact rational Gram certificates reach all six strong targets. The unmodified checker returned Grade A, L4, 100/100. The result concerns the fixed real rank-at-most-two suite, not the general complex conjecture or optimality of the constants.

Run from this directory with Python 3.10 or newer, standard library only:

```sh
python3 verify.py
shasum -a 256 -c SHA256SUMS
```

`python3 verify.py --generate` reconstructs and checks the certificates before replacing `submission/proof.json`. Only generation uses floating point. To replay the official verdict, run `python3 "$CHECKER" submission` with `CHECKER` pointing to the original `tests/check.py`. Only `submission/` is judge input.

`Proof.md` gives the argument. `log.md` records the construction and checks. `check_output.txt` contains the exact official checker output.
