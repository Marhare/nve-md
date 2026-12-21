# Microcanonical (NVE) Molecular Dynamics of a Lennard-Jones Fluid

A modular Fortran 95 and Python study of the equilibrium thermodynamics, fluid structure, and self-diffusion dynamics of a classical Lennard-Jones fluid (reduced Argon units) in the microcanonical ($NVE$) ensemble.

The project emphasizes **statistical-mechanics rigor**—exact microcanonical response-function estimators, cross-ensemble consistency checks, block averaging, jackknife error propagation, and cancellation diagnostics—alongside a clean, portable Fortran 95/OpenMP simulation core and FFT/Numba post-processing pipeline.

## Physical Model and Simulation Setup

Particles interact via the pair Lennard-Jones potential in reduced units ($\sigma = \varepsilon = m = k_B = 1$):

$$V(r) = 4\left(r^{-12} - r^{-6}\right),$$

truncated at the spherical cutoff $r_c = L/2$ under periodic boundary conditions with the minimum-image convention. Assuming a uniform fluid beyond the cutoff ($g(r > r_c) \approx 1$), standard analytical long-range corrections are included for the potential energy and its first two volume derivatives ($D_1 = \sum_{i<j} r_{ij} v'_{ij}$, $D_2 = \sum_{i<j} r_{ij}^2 v''_{ij}$).

Production parameters (`parametros.dat`):

| Parameter | Value | Description |
| :--- | :---: | :--- |
| $N$ | $500$ | Particles (initialized on an FCC lattice, perturbation `alte = 0.2`) |
| $\rho$ | $0.5$ | Reduced number density ($L = 10.0$, $V = 1000.0$, $r_c = 5.0$) |
| $E_{\mathrm{tot}}$ | $-585$ | Target total energy |
| $\Delta t$ | $10^{-4}$ | Velocity-Verlet time step |
| Production | $5 \times 10^6$ steps | $10$ contiguous blocks of $5 \times 10^5$ steps ($50\,\tau$ each; $500\,\tau$ total) |
| Degrees of freedom | $f = 3(N - 1) = 1497$ | Zero total center-of-mass momentum ($\max|\mathbf{v}_{\mathrm{CM}}| = 1.70 \times 10^{-14}$) |

Prior to production, equilibration is monitored through total energy conservation, the translational order parameter $\lambda$, velocity distributions, and Boltzmann's $H$-function. In production, the total energy remains conserved at $\langle E_{\mathrm{tot}} \rangle = -584.9731 \pm 0.0011$ (block standard deviation $3.42 \times 10^{-3}$).

## Equilibrium Thermodynamics and Statistical Error Analysis

Static observables and second-order response functions are evaluated using the Pearson–Halicioglu–Tiller (PHT) microcanonical fluctuation formalism from the block-averaged microscopic quantities $\langle K \rangle$, $\langle K^{-1} \rangle$, $\langle D_1 \rangle$, $\langle D_1 K^{-1} \rangle$, $\langle D_1^2 K^{-1} \rangle$, and $\langle D_2 \rangle$. Uncertainties are computed via both **leave-one-out jackknife** over global averages and **standard error across 10 blocks**:

| Observable | Global ± Jackknife | Rel. Error | Block Mean ± SE | Rel. Error |
| :--- | :---: | :---: | :---: | :---: |
| $T$ | $1.44999 \pm 0.00061$ | $0.04\%$ | $1.44999 \pm 0.00061$ | $0.04\%$ |
| $P$ | $0.34601 \pm 0.00136$ | $0.39\%$ | $0.34601 \pm 0.00136$ | $0.39\%$ |
| $c_V = C_V/N$ | $1.91737 \pm 0.01357$ | $0.71\%$ | $1.91525 \pm 0.01325$ | $0.69\%$ |
| $\alpha_E$ | $-0.59591 \pm 0.01058$ | $1.78\%$ | $-0.59624 \pm 0.01020$ | $1.71\%$ |
| $\Gamma$ (Grüneisen) | $1.40624 \pm 0.02000$ | $1.42\%$ | $1.40902 \pm 0.01919$ | $1.36\%$ |
| $\kappa_S^{-1}$ | $3.7046 \pm 0.1901$ | $5.13\%$ | $3.7163 \pm 0.1886$ | $5.07\%$ |
| $\kappa_S$ | $0.2699 \pm 0.0139$ | $5.16\%$ | $0.2753 \pm 0.0138$ | $5.00\%$ |
| $\kappa_T^{-1}$ | $0.9557 \pm 0.2610$ | $27.31\%$ | $0.9519 \pm 0.2605$ | $27.36\%$ |
| $\kappa_T$ | $1.046 \pm 0.298$ | $28.45\%$ | $1.695 \pm 1.180$ | $69.62\%$ |
| $\alpha_P$ | $1.411 \pm 0.426$ | $30.19\%$ | $2.301 \pm 1.675$ | $72.82\%$ |
| $c_P$ | $7.43 \pm 1.77$ | $23.86\%$ | $10.97 \pm 6.91$ | $62.95\%$ |

Key statistical and physical checks:
- **Cross-check with Lebowitz–Percus–Verlet (LPV):** $C_V^{\mathrm{PHT}} = 958.69$ ($c_V = 1.9174$) agrees with $C_V^{\mathrm{LPV}} = 958.65$ ($c_V = 1.9173$), and the compressibility factor is $Z = P/(\rho T) = 0.4773$.
- **Why correlated error propagation matters:** $\mathrm{corr}(\langle K \rangle, \langle K^{-1} \rangle) = -0.99985$. Ignoring this correlation in naive Gaussian propagation yields $\sigma_{\mathrm{naive}}(c_V) = 1.0974$—overestimating the true jackknife uncertainty ($0.0136$) by a factor of $\sim 80$.
- **Cancellation and near-zero crossings:** $\kappa_T^{-1} = \kappa_S^{-1} - T\rho c_V \Gamma^2$ cancels two strongly correlated terms ($3.7046$ vs $2.7489$, $\mathrm{corr} = -0.7204$). In block 3, $\kappa_{T,3}^{-1}$ slightly crosses zero ($-0.230$), producing heavy tails in naive block averages of the inverted quantities ($\kappa_T, \alpha_P, c_P$), whereas global estimators with jackknife uncertainties remain well behaved.

![Static thermodynamics and block analysis](figures/fig2_static_blocks.png)

## Fluid Structure and Transport Dynamics

Unwrapped particle positions are stored continuously (no wrapping into $[0, L)$) so that displacements are free of periodic jumps, while minimum-image wrapping is applied only to pairwise distances.

### Radial Distribution Function $g(r)$
The pair correlation function exhibits liquid-like shell structure decaying smoothly to $g(r > 4.0) = 0.9991 \pm 0.0009$:
- 1st maximum: $r = 1.125$, $g(r) = 1.9005$
- 1st minimum: $r = 1.675$, $g(r) = 0.8621$ (first-shell coordination number $n_c = 9.405$)
- 2nd maximum: $r = 2.175$, $g(r) = 1.0685$; 3rd maximum: $r = 3.225$, $g(r) = 1.0087$

![Radial distribution function and coordination number](figures/fig3_rdf.png)

### Mean-Square Displacement, VACF, and Self-Diffusion
The mean-square displacement $\mathrm{MSD}(t)$ transitions cleanly from the short-time ballistic regime ($\mathrm{MSD}(t) \simeq C_{vv}(0)t^2$, with $C_{vv}(0) = 4.341260$ matching $3\frac{N-1}{N}T = 4.341261$) to the linear diffusive regime ($\mathrm{MSD}(t) \simeq 6Dt + b$). The normalized velocity autocorrelation function $C_{vv}(t)/C_{vv}(0)$ decays to $1/e$ at $t \approx 0.17\,\tau$ and oscillates around zero for $t \geq 5\,\tau$ (tail mean $-1.36 \times 10^{-5}$, std $2.54 \times 10^{-3}$).

![Mean-square displacement regimes and Einstein fit](figures/fig4_msd.png)

![Velocity autocorrelation function decay and long-time tail](figures/fig5_vacf.png)

Evaluating self-diffusion independently across 10 disjoint $50\,\tau$ trajectory blocks (fitting window $[5, 15]\,\tau$) yields exact consistency between the Einstein and Green–Kubo relations:
- **Einstein:** $D_E = 0.3219 \pm 0.0026$
- **Green–Kubo:** $D_{\mathrm{GK}} = 0.3219 \pm 0.0024$
- **Compatibility:** $z = |D_E - D_{\mathrm{GK}}| / \sqrt{\sigma_E^2 + \sigma_{\mathrm{GK}}^2} = 0.0011$

![Self-diffusion convergence and block consistency](figures/fig6_diffusion.png)

## Computational Architecture and Numerical Verification

While the physical results above are independent of the implementation details, the codebase is structured for clarity, reproducibility, and straightforward extension to other ensembles (e.g., NVT via Nosé thermostat / Gear predictor-corrector, or NPT with a fluctuating box volume):

- **Modular state representation (`src/system_types.f95`):** encapsulates particle coordinates, velocities, and accelerations in allocatable derived types (`t_particles`, `t_box`), separating physical state from the force kernel (`potential_LJ`) and integrator (`verlet_NVE`).
- **Race-free OpenMP + SIMD force kernel (`src/LJ_potential_openmp.f95`):** replaces the sequential upper-triangular Newton's-third-law loop with a symmetric outer loop over $i$ (zero shared writes on $j \neq i$, no atomics), split inner loops to avoid double counting scalar observables, branchless cutoff masking, padded contiguous coordinate buffers, and an FMA-safe vectorizable minimum-image expression.
- **Verified numerical equivalence (`ifx 2026.2.0`, `/O3 /QxHost /Qopenmp /Qfma-`):** against the original sequential loop over 50,000 evaluations ($N = 500$, 3 repeats), maximum discrepancies across thread counts remain strictly at floating-point reduction noise: $|\Delta E_{\mathrm{pot}}| \le 4.55 \times 10^{-12}$, $|\Delta D_1| \le 7.22 \times 10^{-15}$, $|\Delta D_2| \le 1.56 \times 10^{-17}$, and $\max|\Delta a| \le 1.28 \times 10^{-13}$. At 8 threads, kernel throughput reaches $8463\,\mathrm{eval/s}$ ($2.76\times$ vs original serial; $3.58\times$ vs 1-thread symmetric), and a full $5 \times 10^6$-step production run (`data/rendimiento.dat`, 6 threads) completes in $452\,\mathrm{s}$ ($\sim 11\,123\,\mathrm{steps/s}$).
- **Fast trajectory analysis (`analysis/dynamic_analysis.py`):** computes exact MSD and VACF in $\mathcal{O}(M \log M)$ using real FFTs (agreeing with direct sums to $\le 5.9 \times 10^{-14}$) and parallelizes the RDF histogram across frames with Numba ($5.91\times$ speedup at 8 threads).

![Lennard-Jones kernel scaling and production throughput](figures/fig1_performance.png)

## Repository Structure

```text
nve-md/
├── src/                      # Modular Fortran 95 + OpenMP simulation source
├── analysis/                 # Python statistical, dynamic, and benchmark scripts
│   ├── static_analysis.py
│   ├── dynamic_analysis.py
│   ├── performance_analysis.py
│   └── bench_lj.f95
├── data/                     # Lightweight processed outputs & benchmark JSON (~2.1 MB)
├── figures/                  # Generated English figures embedded in this README
├── parametros.dat            # Production simulation parameters
├── Makefile                  # Portable gfortran build (with documented ifx flags)
└── requirements.txt          # Python analysis dependencies
```

## Reproducibility

### 1. Regenerate figures and summary tables (no large binary required)
```bash
pip install -r requirements.txt
python analysis/static_analysis.py
python analysis/dynamic_analysis.py
python analysis/performance_analysis.py
```

### 2. Compile and run the Fortran simulation
With `gfortran` (Linux, macOS, or Windows/MinGW):
```bash
make
./nve_md
```
Or with Intel Fortran (`ifx`):
```bash
ifx /O3 /QxHost /heap-arrays0 /Qopenmp /Qfma- /fpp /extfor:f95 /free \
    src/precision.f95 src/system_types.f95 src/common_variables.f95 \
    src/random.f95 src/correcion_velocidades.f95 src/inicializacion_red.f95 \
    src/LJ_potential_openmp.f95 src/verlet_NVE.f95 src/equilibration.f95 \
    src/productor.f95 src/simulacion.f95 /Fe:nve_md.exe
```
Note: disable FMA contraction (`-ffp-contract=off` / `/Qfma-`) to preserve exact IEEE rounding symmetry in the branchless minimum-image convention at $|dx| = L/2$.

If a local binary trajectory `rv.bin` is generated by running `nve_md`, pass `--recompute --data-dir <dir>` to `analysis/dynamic_analysis.py` to recompute $g(r)$, $\mathrm{MSD}(t)$, and $C_{vv}(t)$ from scratch.

## License

MIT License — see [LICENSE](LICENSE).
