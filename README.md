# BandLab — Kronig–Penney and Electronic Band Structure Virtual Laboratory

An interactive undergraduate solid-state physics lab in Nabin Pandey's Virtual Physics Laboratories series. Developed with AI assistance; all energies and wavefunctions are **computed idealized model values**, not measured material data.

**Live laboratory:** https://nabinpandey16.github.io/kronig-penney-virtual-lab/

## Quick start

Open `index.html` in a modern browser, or serve the directory with `python -m http.server 8000`. The lab runs entirely in the browser, without a server or online runtime dependencies. Native MathML renders equations; `equations.tex` gives the fuller derivation.

## Student investigations

1. **Band formation.** Start with the default 0.50 nm, 5 eV barrier, b/a=0.30 and m=m_e. Inspect the shaded forbidden intervals and E(k) curves. Set V₀=0 with the free-electron preset; folded parabolas touch and the gaps close. Toggle the free reference. Restore the finite periodic barrier and compare.
2. **Brillouin zone and allowed energies.** Move the energy probe along F(E); the model allows real k exactly where |F(E)|≤1. Select a point on a band, then compare q=ka from −π to π. The energy is even in k for this real, static potential.
3. **Bloch states and curvature.** Select different bands and k values. Inspect probability density, real/imaginary ψ or periodic u_k across cells. Animate an illustrative phase rotation, not physical time. Compare first/second band at the zone boundary: same translation phase but different spatial density. Inspect group velocity and curvature-derived mass; the input particle mass is independent of the effective mass.
4. **Barrier and lattice geometry.** Change period, width, height and mass. Click Calculate bands to apply custom controls. Preset choices calculate automatically. Use the barrier sweep to compare the first three gaps and first bandwidth at fixed geometry with the weak-potential estimate.
5. **Band filling.** Choose electrons/cell, including spin degeneracy, and compare zero-temperature partial filling vs a fully filled band with a gap. Modify temperature for approximate Fermi–Dirac filling of the computed bands. Neither temperature nor electron count modifies the one-particle potential.
6. **Data and assessment.** Record runs and export calculated band edges, dispersion, Bloch state, DOS, sweep, notebook CSV and Markdown reports. The practice questions test physics concepts and don't claim to reproduce official exam questions.

## Physics model and numerical methods

The Hamiltonian is one-dimensional, infinite, static and periodic, with a zero-potential well of width a−b and rectangular barrier V₀ of width b. The cell length a is in nm, energy in eV, input mass in m_e. Define C=ℏ²/(2ma²), q=ka and dimensionless position t=x/a. The constants used are ℏ²/(2m_e)=0.0380998212 eV nm², ℏ=6.582119569×10⁻¹⁶ eV s and k_B=8.617333262×10⁻⁵ eV/K.

- The state vector is (ψ, aψ′). On a constant-potential segment of length l in units of a, z=(E−V)/C, T=[[c,s],[-zs,c]], with c=cos(√z· l), s=sin(√z· l)/√z for z≥0 and real hyperbolic analogues below the barrier. Continuous small-argument limits avoid singularities at E=0 and E=V₀.
- The full transfer matrix M=T_barrier T_well has determinant 1. Its eigenvalue e^{iq} gives F(E)=Tr(M)/2=cos(q). The ordinary finite rectangular-barrier dispersion follows exactly from the transfer matrix, including E>V₀. No delta-function approximation is used for the main solver.
- **Band-edge search:** use the reflection-symmetric half-cell transfer H from a well centre to barrier centre. Roots of H21, H12, H11, H22 are the separated NN, DD, ND, DN boundary conditions respectively. NN and DD extend periodically (q=0); ND and DN extend antiperiodically (q=π). Separately scan each endpoint function on a uniform √(E/C) grid of 1400 points up to C((n+2)π)²+V₀, bracket each sign change, refine by bisection, sort with multiplicities, then pair adjacent edges. Independent boundary-condition roots are more robust than simply detecting samples where |F|≤1, especially when bands become narrow. The finite search is benchmarked by doubling its grid; it is not a formal guarantee over every continuous parameter combination.
- Solve F(E)=cos q by bracketing within each band. Exact free case V₀=0 uses sorted folded free-electron parabolas, preserving closed gaps.
- **Wavefunction:** use a complex eigenvector of M(E) at e^{iq}, propagate segment-by-segment, fix an arbitrary global phase and normalize via trapezoidal quadrature of |ψ|² over one period. Show either density, complex ψ, or u_k=ψ exp(−ikx). At Bloch degeneracies the displayed eigenstate is one representative state, not unique. Check a normalized Bloch endpoint residual including ψ and aψ′. Infinite states have per-cell normalization, not finite total normalization.
- **Dispersion and DOS:** 121 sampled nonnegative q values per band for mirror-symmetric curves, 240 midpoint q values per band for the 145-bin histogram, spin ×2. The latter approximates sharp one-dimensional van Hove peaks, not a continuum formula at exact band edges. The integral over a modeled band is two states per cell. Occupancy overlay uses the bin-center Fermi weight.
- **Group velocity and effective mass:** use centered finite difference h=0.004 in q, E(q) extended by periodic folding; v=(a/ℏ)dE/dq, m*/m_e=2(ℏ²/2m_e)/(a²d²E/dq²). Undefined near folded crossings, closed gaps, or tiny curvature; numerical derivative estimates can lose accuracy in extreme narrow bands and near avoided crossings.
- **Band filling:** at 0 K use exact ordered band filling, midpoint μ for a completely occupied band followed by a gap, and the appropriate q for a partial band. At T>0 solve a finite-band Fermi–Dirac population integral using 100 midpoint k samples per band; highest computed band is not used as a fully occupied target. Thick gaps can create near-plateaus in the numerical occupation; μ estimates may be ill-conditioned when the temperature is very low. This is not a many-body or self-consistent calculation.
- **Weak-potential gap:** comparison uses 2 V₀ |sin(π f)|/π, the first reciprocal Fourier coefficient of the rectangular barrier. It is first-order perturbation theory; the full transfer matrix is the baseline at all allowed slider settings.

## Validation and reproducibility

Run `node test-model.js` (Node.js v24.24.0 used). The test suite covers free-electron folding, closed gaps, the weak-potential perturbative limit, independent half-grid convergence, transfer determinant and trace consistency, dispersion symmetry, Bloch endpoint continuity and normalization, limiting segment matrices, velocity/curvature, DOS and filling.

Run `python validate-plane-wave.py` with NumPy (version 2.3.5 used) and Node installed. It constructs an independent real symmetric reciprocal-space Hamiltonian with matrix elements V₀ f sinc[f(j−l)] and diagonal C(q+2πj)², equivalent to a translated symmetric barrier. It compares 100 energies across four regimes at plane-wave cutoffs ±30 and ±100. No dependency is required for using the lab itself. Actual results appear in [VALIDATION.md](VALIDATION.md).

## Scientific limitations

No real lattice or material-specific electronic structure is fitted. The model omits electron-electron interaction, spin-orbit coupling, 3D bands, lattice vibrations, disorder, finite crystal boundaries, scattering, many-body effects and realistic transport. An empty/full band picture can provide a band-theory intuition, but does not determine measured conductivity or a semiconductor/insulator classification. At high temperature missing higher bands may bias μ. The trace plot visually clips F(E) at ±4 and samples a finite grid, so exceptionally narrow bands may be visually sub-pixel; the table and dispersion root solver retain their numerical intervals. All exported numbers are deterministic model results, not experiments. No data are sent off-device.

## Sources

- R. de L. Kronig and W. G. Penney (1931), *Quantum mechanics of electrons in crystal lattices*, Proc. R. Soc. A 130, 499–513. DOI: [10.1098/rspa.1931.0019](https://doi.org/10.1098/rspa.1931.0019).
- University of Tasmania, [Solid State Physics: Semiconductors](https://ssp.utasphys.cloud.edu.au/legacy/Semi1.pdf), finite barrier dispersion and thin-barrier limit.
- UC Davis, [Solid State Physics lecture notes](https://vishiklab.faculty.ucdavis.edu/wp-content/uploads/sites/394/2020/09/LectureNotesCompiled.pdf), Bloch theorem, nearly-free electrons, zone boundary and gaps.
- OpenStax, [University Physics volume 3, 9.4 Band Theory of Solids](https://openstax.org/books/university-physics-volume-3/pages/9-4-band-theory-of-solids), band filling and qualitative electrical properties.

## Attribution

Nabin Pandey — virtual physics laboratory series and educational project. AI-assisted development with ChatGPT using the Nabin Physics Tutor and Scientific Analysis workflows. Research sources are cited, numerical models and validation code are provided for independent review. No claim of experimental validation or individual material prediction is made.
