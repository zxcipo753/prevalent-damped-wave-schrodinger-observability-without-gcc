# Prevalent Exponential Stabilization and Schrodinger Observability Without Geometric Control in All Dimensions

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669)  
December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Main result

Fix a closed connected smooth manifold of dimension $d\ge 2$ admitting a metric of strictly negative sectional curvature. Theorem 1 gives a single Borel Haar-null exceptional set in the space of smooth symmetric two-tensors. Every smooth strictly negatively curved metric outside this set has the following properties simultaneously. The constants may depend on the metric and the observation or damping.

- For every smooth $a\ge 0$ with $a\not\equiv 0$, the equation $u_{tt}-\Delta_g u+a u_t=0$ has exponential energy decay from $H^{1+s}\times H^s$ for every $s>0$. The estimates in (5) bound the energy norm. Squaring them gives energy bounds.
- Uniform exponential decay at $s=0$ is equivalent to the geometric control condition (GCC). Every unit-speed geodesic must meet the set where $a>0$ within a common finite time. If GCC fails, the norm of the energy semigroup is one at every time, and the real-frequency resolvent orders in Theorem 1(ii) are sharp along a sequence.
- Every nonempty open set gives Schrödinger observability and exact $L^2$ control in every positive time. The small-time upper and lower exponents in (7) and the paragraph following it differ by a logarithmic factor when the observation misses a ball.
- All semiclassical measures of unit quasimodes with residual $\|(-h^2\Delta_g-1)u_h\|_2=o(h/|\log h|)$ equal normalized Liouville measure. Section 9 explains the obstruction at the larger width $O(h/|\log h|)$.

Prevalence leaves membership of a prescribed metric undecided. Section 10 treats characteristic functions of open sets as bounded damping coefficients and gives a weaker, stretched exponential estimate. The paper makes no optimality claim for that estimate or for the width of the smooth high-frequency strip.

## Reading the proof

Sections 2–5 derive the weighted propagation estimate. The proof incorporates damping along each ray before averaging over local metric variations. The two-mode example in Section 1.3 explains why an abstract conservative estimate alone can lose a second logarithm. Section 4.4 constructs one exceptional set for the entire family of smooth dampings.

Sections 6–8 pass from propagation to the quasimode estimate, the wave resolvent and energy decay, and the finite-time control bounds. The [full-entropy paper](https://doi.org/10.5281/zenodo.25721601) is cited for the origin of the method. The estimates needed here are derived in the manuscript.

## Reproduction

Verify the six distributed files before rebuilding. The manifest covers the hidden metadata file as well as the manuscript, source, script, citation and this README. Recompiling may change the PDF timestamp and checksum.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

The bibliography is embedded in the source. Run the following commands from this directory with Tectonic and Python 3.8 or later.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The script uses only the Python standard library. A successful run reports 4,480 finite checks in 28 groups. The numbers in the output refer to the equations or subsections in the manuscript.

| Part of the argument | Scope of the checks |
| --- | --- |
| Transport and cancellation | Hyperbolic Jacobi factors, a flat transport solution, the integration-by-parts recurrence, finite polynomials and neighborhood sums |
| Pressure and wave estimates | A finite symbolic model, sample exponent inequalities, pencil scaling, a two-dimensional spectral split and scalar convolution |
| Observation and control | Time filters, sample absorption bounds, the heat-weight optimization and numerical quadrature of a two-mode control Gramian |
| Sharpness | Tube identities and residuals, a discrete Plancherel model, the two-mode obstruction and constant damping roots |

The geometric counting, long-time remainders, conditional probability bounds, infinite-dimensional limits and PDE conclusions rely on the analytic proofs. The checks provide no formal certification of those claims.
