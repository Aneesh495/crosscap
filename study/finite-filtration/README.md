# Finite simplicial filtration study

This standalone mathematical tool works over artificial integer vertex labels
and exact integer birth levels. A line contains the birth level followed by one
to three distinct vertex labels (0 through 255). Every nonempty face must be
listed, born no later than the simplex. At most 64 cells and 16384 input bytes
are accepted. Blank lines and full-line comments beginning with # are ignored.

Compile without Cargo dependencies from the repository root:

```sh
rustc --edition=2021 -O study/finite-filtration/main.rs -o finite-filtration
./finite-filtration barcode 1 < study/finite-filtration/fixtures/delayed-triangle.txt
./finite-filtration rank 1 2 3 < study/finite-filtration/fixtures/delayed-triangle.txt
./finite-filtration table 0 < study/finite-filtration/fixtures/delayed-triangle.txt
bash study/finite-filtration/verify.sh
```

- rank returns the exact rank of the inclusion-induced homology map, over F2.
- barcode emits tab-separated half-open intervals and their multiplicities.
  An infinite interval has the death label inf.
- table emits upper-triangular ranks for each pair of observed filtration levels.

The delayed triangle has an H1 interval [2, 4). The second fixture is the
boundary of a tetrahedron, with H2 born at level 3. The native code is shared
with the topology crate, not a second implementation. Neither geometry nor
physics is required. Invalid input or unsupported dimensions return a nonzero
status without a partial report. The abstract complex dimension is at most two.

## Source kit

From a Git checkout, run `bash study/finite-filtration/verify-package.sh`.
The gate checks the nine tracked inputs against their exact Git blobs,
compiles the native standalone test suite and CLI both in the source
tree and in a completely separate extraction, and compares three
source archives byte for byte. The resulting source-only artifact is
`artifacts/finite-filtration-source.tar.gz`. It contains no executable,
geometric model, browser assets or network service.
