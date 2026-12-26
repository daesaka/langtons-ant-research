# Cyclic-frame Langton ant | reproducibility archive

26 December 2026. Companion to T. daesaka, *Exact Highway Periods and Transient Times in a Cyclic-Frame Generalization of Langton's Ant*. This repository contains the verification sources, cached exact integer sets, data, logs, and reproduction instructions. No proof program or computational result has been modified from the reviewed package. The manuscript TeX is supplied only for the appendix cross-check; the article PDF and private editorial materials are not included.

This is the reproducibility package for the article. The proof code and numerical data are unchanged; the manuscript copy supplied for the appendix audit uses the updated author name and repository URL. The paper licence and the software licence are separate; no software licence is specified here.

## Download the complete reproducibility package

The repository provides the source code for browsing and the complete `langton_nd_verification.zip` archive (including all cached integer relations, per-dimension CSV files, logs and checksums). Download or clone the repository, then extract the archive into a fresh directory before executing the reproduction protocol. The archive alone is self-contained.

```sh
unzip langton_nd_verification.zip -d verification
cd verification
sha256sum -c SHA256SUMS
```

## Files in the complete archive

- langton_nd_reviewed.tex contains the manuscript source used by audit_appendix.py.
- SHA256SUMS records SHA-256 hashes of all files in this archive. On Linux check them with sha256sum -c SHA256SUMS.
- nd_symbolic/ and independent_small.py contain the original verification code. No proof program has been changed. nd_symbolic/cache451/ contains the rebuilt coordinate sets and relations.
- nd_symbolic/finite_results.csv and independent_small.csv contain the rerun outputs. Both agree byte for byte with the earlier outputs. logs/finite_cases/ contains individual rerun rows. logs/ contains the symbolic rebuild and auxiliary results.
- audit_appendix.py checks the two printed lists against the Python and C++ definitions. It also checks the length and sign calculations and selected symbolic prefix maps against direct frame updates. The parser expects the supplied TeX formatting.
- audit_no_phase.py uses the cached coordinate partitions and the same ISL library to recompute predecessor relations with the time filter disabled in a temporary copy. Its equality tests check both inclusions. These are cross-checks within the same computational framework.
- exploratory/ holds the original low-dimensional exploratory programs and data, separate from the main theorem.

## Reproduction

Use Linux with Python 3.9 or later, libisl.so.23 and GNU g++ with C++17. This run used Python 3.12.16, ISL 0.27 with GMP and GCC 14.2.0. Keep Python assertions enabled. Run from a freshly extracted copy, at the directory containing this README. Allow sufficient time for the finite sweep and the cache-free symbolic calculation.

```sh
set -eu
unset PYTHONOPTIMIZE
NMIN=21 python3 nd_symbolic/bounds.py
NMIN=21 python3 nd_symbolic/verify_symbolic.py
NMIN=451 python3 nd_symbolic/tail.py check
python3 independent_small.py
python3 audit_appendix.py
g++ -O3 -std=c++17 nd_symbolic/short_verify.cpp -o short_verify
for n in 10 $(seq 12 450); do ./short_verify "$n"; done
```

For a cache-free reconstruction in a fresh copy, continue as follows. The phase-free check uses the rebuilt coordinate partitions, takes additional time and leaves them unchanged.

```sh
set -eu
unset PYTHONOPTIMIZE
mv nd_symbolic/cache451 nd_symbolic/cache451.saved
for d in $(seq 0 5); do NMIN=451 python3 nd_symbolic/tail.py lag "$d"; done
for k in $(seq 0 6); do NMIN=451 python3 nd_symbolic/tail.py trans "$k"; done
NMIN=451 python3 nd_symbolic/tail.py check
python3 audit_no_phase.py
```

Expect 27 transient checks, eight successful 58-stage blocks, 440 certified finite dimensions (1,785,824,132 steps), 17 auxiliary small cases and 13 groups of 58 equal predecessor maps. The ISL checks range over all integer parameter values above the stated lower bounds. The finite and symbolic computations share assumptions and depend on the verification programs and arithmetic libraries.

## Additional runs during review

The four boundary checks are outside the main finite sweep and represent the four possible values of gcd(n,10). The file logs/boundary.csv has the same column order as nd_symbolic/finite_results.csv, with no header. The final three exploratory searches test finite observation windows and cannot disprove eventual highway formation.

```sh
set -eu
for n in 451 452 455 460; do ./short_verify "$n"; done
g++ -O3 -std=c++17 exploratory/langton_nd_verify.cpp -o lowverify
g++ -O3 -std=c++17 exploratory/langton_nd.cpp -o lowrun
./lowverify 3 192 108
./lowverify 6 4143 228
./lowverify 7 303 17290
./lowverify 9 105804 740106
./lowverify 11 1133 252032
for n in 4 5 8; do ./lowrun "$n" 12000000; done
```
