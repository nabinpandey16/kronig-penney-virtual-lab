# Validation record

Executed Node.js v24.24.0: `node test-model.js` passed **339,201 assertions**.

## Transfer-matrix benchmark

Default a=0.50 nm, V₀=5 eV, b/a=0.30, m=m_e, first five bands:

| Band | Minimum (eV) | Maximum (eV) | Width (eV) | Next gap (eV) |
|---:|---:|---:|---:|---:|
| 1 | 1.019760895 | 1.685675485 | 0.665914590 | 2.215893254 |
| 2 | 3.901568739 | 6.674076883 | 2.772508144 | 1.883888684 |
| 3 | 8.557965567 | 14.778341404 | 6.220375837 | 0.728397707 |
| 4 | 15.506739111 | 25.478175224 | 9.971436114 | 0.282949399 |
| 5 | 25.761124623 | 38.817094663 | 13.055970039 | not computed |

- First gap vanishes exactly for the analytical V₀=0 branch.
- At V₀=0.002 eV, gap 1 = 0.00103001810 eV, weak-limit prediction = 0.00103007243 eV.
- Across 72 parameter combinations (3 periods × 4 barrier heights × 3 fractions × 2 masses), maximum sampled dispersion trace residual 1.009×10⁻⁹; maximum normalized Bloch endpoint residual 2.428×10⁻¹⁰.
- Doubling the 1400-point √(E/C) band-edge grid changes the tested edges by at most 1.137×10⁻¹³ eV.
- Default cell wavefunction integral 0.9999999999999981; five-band DOS integral 10.000000000000021 states/cell, spin included.
- T=0, 2 electrons/cell: midpoint chemical potential 2.793622112 eV. Thermal occupancy closure tested at 25, 300 and 1000 K.
- Sweep at fixed default geometry: first width drops from the free value to 0.186095817 eV at V₀=15 eV, gap 1 reaches 4.694140555 eV. Weak-potential gap at that point is 7.725543222 eV; divergence is expected beyond the weak limit.

## Independent plane-wave comparison

Executed `OPENBLAS_NUM_THREADS=1 python validate-plane-wave.py` with NumPy 2.3.5. Diagonalizes a separately implemented reciprocal-space Hamiltonian for 100 eigenvalues (four cases × five k values × five bands); the rectangular potential is translated to its centre, leaving eigenvalues unchanged.

| Case | max absolute error vs exact transfer matrix, cutoff ±30 (eV) | cutoff ±100 (eV) |
|---|---:|---:|
| Default | 9.1794×10⁻⁶ | 2.6349×10⁻⁷ |
| Weak | 3.3926×10⁻⁸ | 9.5869×10⁻¹⁰ |
| Strong | 6.0325×10⁻⁵ | 1.6181×10⁻⁶ |
| Free | 0 | 0 |

The finite Fourier basis converges toward the transfer-matrix results. This is independent numerical benchmarking, not comparison against experimental electronic band measurements.

## Frontend

- JavaScript syntax checks passed.
- Static DOM audit: all 72 declared IDs unique; all literal DOM references in the code resolved.
- Live GitHub Pages deployment confirmed successful. Desktop Chrome smoke checks: default first gap 2.2159 eV, first width 0.6659 eV and chemical potential 2.7936 eV; free preset gap 0.0000 eV and touching-band feedback; strong preset gap 7.0904 eV and width 0.1055 eV. Strong preset first-band zone-edge state showed unit norm, Bloch residual 9.63×10⁻¹⁶, zero velocity and curvature mass −5.5317 m_e. The phase animation control started and stopped (one browser input timed out while the animation did start). Thermal filling at 300 K updated. Default sweep returned gap 4.6941 eV and width 0.1861 eV at 15 eV. Notebook recording and quiz feedback worked. Seven CSV/Markdown export controls each produced a completed download event. Eleven MathML equations present on the theory page. No application-console errors in the inspected logs; desktop layout visually checked. Mobile responsiveness is designed in CSS but has not been device-tested.
- Native MathML and standalone LaTeX source supplied. The standalone TeX compilation environment lacks its pdflatex format, so compilation not verified.

## Caveats

The finite-dimensional basis convergence test is not a proof of arbitrary parameter accuracy. The covariance or statistical uncertainty of experimental measurements is not relevant to these deterministic ideal-model computations. Numerical curvature near a degeneracy or extremely narrow band can be unreliable; thermal integration is truncated to computed bands; DOS is histogram-based. No real material property is claimed.
