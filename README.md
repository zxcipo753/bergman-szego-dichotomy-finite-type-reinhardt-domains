# The Bergman and Szegő projections on finite-type Reinhardt domains

Peiwei Wu and Qian Peng  
Preprint v1.0.0 · December 28, 2026  
Correspondence to Qian Peng (<qianpeng@student.unimelb.edu.au>)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [GitHub repository](https://github.com/zxcipo753/bergman-szego-dichotomy-finite-type-reinhardt-domains)

## Main results

On a smooth bounded pseudoconvex Reinhardt domain of finite D'Angelo
$1$-type, the Bergman projection in volume and the Szegő projection in
Euclidean surface area have the same $L^p$ range. It is either
$(1,\infty)$ or $\{2\}$. Integration against the absolute value of the
Bergman kernel has this same $L^p$ range.

For each orthogonal projection, the range on $W^{s,p}$ equals the
$L^p$ range at every fixed $s\ge 0$. On the type-eight family

$$
\Omega=\{(z_1,z_2,W)\in\mathbb C^2\times\mathbb C^{n-2}:
 |z_1|^8+|z_2|^8+|z_1z_2^2|^2+\|W\|^2<1\},\qquad n\ge3,
$$

the sharp loss is $|1/2-1/p|/8$ derivatives for both orthogonal projections.
The estimate holds at equality. For example, at $p=4$ both projections
map $W^{s+1/32,4}$ to $W^{s,4}$ for every $s\ge0$.

## Reading guide

| Sections | Results |
| --- | --- |
| I and II | Interior tests for both projections, including a domain with one weak boundary point, and necessary Sobolev estimates |
| III.1–III.5 | The character norm, the limiting cone criterion, the finite decision for regular algebraic polynomial data, and summation in volume and on the boundary |
| III.6–III.8 | The linear test for positive monomial sums, a pair with identical supports and different ranges, and a Hartogs moment criterion |
| IV | The absolute volume estimate below maximum type six in complex dimension three without symmetry |
| V and VI | Full range in dimensions one and two, and the first possible failure under Reinhardt symmetry at type eight in dimension three and type six in higher dimensions |
| VII and VIII | Estimates for the Neumann and canonical solution operators, the sharp loss on $\Omega$, and preservation of Sobolev order |

The general type-six problem in dimension three without Reinhardt
symmetry remains open. The boundary proof estimates absolute values
within individual frequency bands and uses a square function to sum
the bands.

## Reproduce the checks

Run the following commands from the directory containing this file.
The verification script uses Python 3.8 or newer and only the standard
library. It runs offline and writes its results to standard output.

~~~sh
python3 -I -B verify.py
~~~

A successful run exits with status 0. The exact computations include
1,440 interpolation cases, 31 rational brackets for the signed example,
576 decisions for a single mixed monomial, 5,130 linear objective
evaluations across 106 supports, and 1,008 fixed-index moment losses.

At $p=4$ the script also compares two quadrature grids for the character
$z_2 W_1^N$ in dimension three. The surface integral includes the Euclidean
gradient factor. The coarea column omits that factor.

| Frequency | Volume | Coarea | Euclidean area |
| --- | ---: | ---: | ---: |
| $2^8$ | 1.2427089 | 1.0919715 | 1.0918721 |
| $2^{32}$ | 1.3765352 | 1.2077481 | 1.2077481 |
| $2^{64}$ | 1.8009317 | 1.5801062 | 1.5801062 |
| $2^{96}$ | 2.6087078 | 2.2888350 | 2.2888350 |

The finite tests cover specific algebraic identities, examples and
scalings. The linear test in the script assumes one pure ball normal.
The general quantifier-elimination argument and the uniform operator
estimates are proved in the paper. Agreement between the quadrature
grids gives a numerical consistency check.

## Verify and rebuild

Check the distributed files before rebuilding. The manifest covers
`CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and `verify.py`.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

The paper has an embedded bibliography. To rebuild it with Tectonic
and a populated local TeX cache, use a separate output directory.

~~~sh
mkdir -p build
SOURCE_DATE_EPOCH=1798459200 tectonic --only-cached --outdir build main.tex
~~~

The distributed PDF was built with Tectonic 0.17.0. A different engine,
font set or TeX bundle can change the PDF checksum.

## Citation

Peiwei Wu and Qian Peng. *The Bergman and Szegő projections on finite-type
Reinhardt domains*. Version 1.0.0, December 28, 2026.
Machine-readable metadata are available in [CITATION.cff](CITATION.cff)
and [.zenodo.json](.zenodo.json).
