# libfci

`libfci` is a compact determinant full-CI solver library developed by Gerald
Knizia, 2010-2012, and packaged as a small C ABI for active-space embedding
workflows.

The original standalone driver accepted FCIDUMP-style Hamiltonians. The library
interface bypasses file I/O and accepts dense active-space one- and
two-electron matrices using CP2K's FCIDUMP conventions.

The exported C entry point is `libfci_solve`. A compatibility wrapper named
`cp2k_fci_solve` is also exported for older CP2K integration experiments.

## Build

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=/path/to/install
cmake --build build
cmake --install build
```

OpenMP is enabled by default. It can be disabled with `-DLIBFCI_USE_OPENMP=OFF`.

## Zero-temperature ensemble embedding

Configure with `-DLIBFCI_ENABLE_ENSEMBLE=ON` for the optional ensemble solver.
It requires the Eigen 3 headers at build time (set `EIGEN3_INCLUDE_DIR`
if necessary) and LAPACK. Run `ctest --test-dir build` to test the C API.
This option is for small, partially filled spaces with real spatial orbitals.
Use `libfci_ensemble_create_blocks` to choose the spin sector:

- RKS singlets use one spin-summed density and one spatial ERI block.
- UKS uses separate alpha and beta densities and aa, ab and bb ERI blocks.
  The determinant space fixes both electron counts, not total spin.
- High-spin ROKS uses separate one-body fields and densities with a common
  spatial ERI block. The Hamiltonian and response are projected onto S = Ms
  even when the fields differ. General low-spin ROKS is not supported.

A restarted multiroot Davidson solver expands the requested block until it
resolves a state outside the ground-state window or exhausts the selected
sector. The projected density response is solved by
preconditioned conjugate gradients. Neither step builds the full CI matrix.
The determinant basis still grows combinatorially. The sparse spin
transformation, trial subspace and transition densities require additional
storage.

Create one `libfci_ensemble` per fixed basis and ERI tensor. At each step pass
the current one-body field, its input density and inactive energy. Rebuild
the field at the returned trial density without further mixing. Only a
verified result has a physical output density and confirmed statistical
weights. Then destroy the context. See `include/libfci.h` and
`tests/ensemble.cpp`. The energy window controls which states may mix.
It is independent of the variance threshold of `libfci_solve`.
