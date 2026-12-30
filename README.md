# Prevalent Exponential Stabilization and Schrodinger Observability Without Geometric Control in All Dimensions

Qian Peng and Peiwei Wu

December 28, 2026

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Expanded LaTeX source](main.tex) · [First-release PDF](main.pdf) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Versions

The [first public release](https://doi.org/10.5281/zenodo.25723738) treats strictly negative curvature and smooth damping. The version and date fields identify that release. The expanded source here is unpublished. The retained PDF is the original 23-page paper and does not include the extensions below. Typeset the expanded source separately before distributing a matching PDF.

## Main results in the expanded source

Fix a closed connected smooth manifold of dimension $d\ge 2$ admitting a metric with Anosov geodesic flow. Theorem 1 gives one Borel exceptional set in that open class. It is null for every fixed translate and positive scaling of a single law of smooth tensors, and for a conformal law at each fixed background metric and positive scale. For each metric outside this set all the following conclusions hold simultaneously. Constants can depend on the metric and the chosen data.

- Every nonzero nonnegative damping $a\in H^{d/2+\beta}$, $\beta>0$, gives exponential decay of the wave energy norm from $(H^{1+s}/\mathbb C)\times H^s$ for every $s>0$. Squaring the bounds in (5) gives energy estimates. Only constant displacements are removed.
- Sharp real-frequency bounds depend on geometric control (GCC). With GCC the energy semigroup decays exponentially without loss and the generator resolvent is bounded on the imaginary axis. Without GCC the semigroup has norm one at each time and the resolvent has order $\log r$ at **every** sufficiently large frequency $r$. The norm from data with $s$ powers of logarithmic regularity then has order $(1+t)^{-s}$.
- For smooth damping every closed high-frequency strip of half-width strictly below $-P_{\rm top}(-\varphi^u-a)/2$ is free of spectrum. Here $\varphi^u$ is the instantaneous unstable log Jacobian. Part (ii) specifies the pressure and approximation conditions for finite regularity. Low frequencies can narrow the global gap.
- Every nonempty open set gives Schrödinger observation and exact $L^2$ control in every positive time. If observation misses a ball, the exponents in the short-time bounds still differ by a factor of order $\log(2/T)$.
- The proof recovers the known prevalent equidistribution of unit quasimodes with residual $o(h/|\log h|)$ for $-h^2\Delta_g-1$. Section 9 exhibits the obstruction at $O(h/|\log h|)$.

Prevalence does not decide membership for a prescribed metric. Section 10 gives the strip and decay statements for a prescribed Hölder damping with a possibly coefficient-dependent exceptional set. For a bounded nonnegative damping bounded below by a positive constant on some open set, including its characteristic function, Proposition 3 gives weaker bounds. It makes no claim of sharpness.

## Reading the proof

Sections 2–5 derive the weighted propagation estimate. The [negative-curvature paper](https://doi.org/10.5281/zenodo.25721601) and the [Anosov extension](https://github.com/zxcipo753/prevalent-full-ruelle-entropy-anosov-flows-cusps-and-scar-curve/tree/v1.0.0) give the conservative background. The two-mode example in Section 1.3 shows why an abstract conservative estimate can lose a second logarithm. The proof here estimates attenuated rays, uses one exceptional set for the Sobolev class, and averages over the final propagation time to reduce the dimension term to $d-1$.

Sections 6–8 derive the quasimode, wave and control estimates. The low-frequency argument uses a time filter and Plancherel without a count of eigenvalues. A circle Fourier multiplier in Section 8.4 shows that the short-time exponent is sharp for the two abstract estimates used there. The corresponding question for the Laplace operator on these manifolds remains undecided by this example. Section 9 distinguishes fixed-width windows on general closed manifolds from prescribed frequencies for Anosov metrics. The lower bounds there need no genericity.

## Reproduction

The manifest covers this README, both metadata files, the expanded source, the first-release PDF and the companion script. From this directory run the following commands with Python 3.8 or later.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The script uses only the Python standard library. A successful run reports 5,274 finite checks in 38 groups. These include exact arithmetic for sampling, selected transport and exponent identities, a finite covering model, and numerical tests for time filters, spectral splitting and control. No numerical output is a hypothesis of the proofs.

The bibliography is embedded. To typeset the expanded source while preserving the archived PDF, use a separate output directory on a machine with Tectonic.

~~~sh
mkdir -p build
tectonic --outdir build main.tex
~~~
