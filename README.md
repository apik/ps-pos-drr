# ps-pos-drr

Example implementation for bounding phase-space integrals using positivity
constraints and dimensional recurrence relations. The solver is contained in
`ps-pos-drr.cpp`.

## Build and run

Requires Linux, make, a C++17 compiler, FLINT 3 (including Arb), and SoPlex
built with Boost, GMP and MPFR support. Library paths and linker flags can be
adjusted in the Makefile. Mathematica is not required.

```sh
make
./ps-pos-drr ggH -r 8 -s 12 -n 3 -e 2
./ps-pos-drr ps5 -r 6 -s 10 -n 3 -e 2
```

`make` builds `./ps-pos-drr`. Each run prints lower and upper bounds on the
coefficients of the integrals at the reference dimension.

| Option | Meaning | Default |
| --- | --- | --- |
| `-r`, `--dim-ref` | Reference dimension | 6 |
| `-s`, `--dim-start` | First dimension for positivity constraints | 10 |
| `-n`, `--dim-steps` | Number of dimensions, spaced by 2 | 3 |
| `-e`, `--epord` | Highest epsilon order, inclusive | 2 |
| `-p`, `--prec` | Working precision in decimal digits | 100 |
| `-t`, `--time-limit` | Time limit in seconds per SoPlex solve | 60 |
| `-o`, `--output` | Mathematica output filename | no file |
| `-q`, `--quiet` | Suppress progress messages | off |
| `-h`, `--help` | Show help | |

The first positivity dimension must be at least the reference dimension and
have the same parity. For example, `-s 12 -n 3` uses D=12,14,16.
Increasing `-p` improves numerical precision; increasing `-n` adds constraints
that may tighten the bounds. The time limit applies to each coupled-block
solve, not to the whole calculation.

## Method and input

All expansions use `d = D - 2 ep`. The input directory contains three files:

- `M`: the dimensional recurrence matrix for a column vector g,
  with `g(d+2) = M(d) g(d)` and `g1(d) = 1`.
- `C`: reductions of additional positive integrals, `h(d) = C(d) g(d)`.
- `P`: the prefactor defining the auxiliary normalization

$$
X_D(\epsilon)=\frac{P(D-2\epsilon)}{P(D)}g(D-2\epsilon).
$$

Thus X1 is known analytically. The constraints require nonnegative expansion
coefficients of both X and the additional integrals at the selected dimensions.
The input matrices must already use a normalization with this property.

Unknowns are sorted by the DRR dependency graph and expansion order. Scalar
stages are solved directly; coupled blocks use SoPlex. Completed stages are
replaced by their interval bounds. This discards correlations between stages,
so the bounds can be wider than those from a simultaneous solution. Additional
D points do not necessarily determine every coefficient uniquely.

### M and C

Supply unexpanded rational functions of `d` as nested Mathematica-style lists:

```mathematica
{{1, 0}, {(d-4)/(2*d-6), 1/(d-2)}}
```

M is square, with first row `{1,0,...,0}`. C has the same number of columns.
Use integer literals, explicit multiplication, parentheses, and `+ - * / ^`
with integer powers. Whitespace and backslash-newline continuations are
accepted; assignments, comments and functions are not. Entries must be finite
at every dimension where they are evaluated, including intermediate DRR steps.

### P

The first line is `prefactor 1`. Subsequent lines describe factors of P:

| Record | Factor |
| --- | --- |
| `power BASE A B` | `BASE^(A*d+B)` |
| `gamma A B N` | `Gamma(A*d+B)^N` |

A and B are rational numbers, written as integers or fractions. BASE is a
positive rational, `Pi`, or `E`. For gamma factors, `2*A` and N must be integers.
Gamma arguments must be positive at the reference dimension, and the shift
ratios must be finite and nonzero at the dimensions used. Blank lines and
`#` comments are allowed. Constants independent of d cancel in X.

For example, `P(d)=2^(d/2)*Gamma(d-2)/Gamma(2*d-4)` is entered as:

```text
prefactor 1
power 2 1/2 0
gamma 1 -2 1
gamma 2 -4 -1
```

## Examples

The supplied M matrices come from the references below, expressed in the
normalization g1=1. C contains additional reductions prepared for these examples.
Both prefactors normalize the Gram determinant by its maximum.

### ggH

Ten soft triple-real master integrals for gluon-fusion Higgs production,
ordered F1,...,F10, in **positive-denominator normalization**. M is 10-by-10
and C is 15-by-10.

The DRR comes from C. Anastasiou, C. Duhr, F. Dulat and B. Mistlberger,
[Soft triple-real radiation for Higgs production at N3LO](https://arxiv.org/abs/1302.4379),
JHEP 07 (2013) 003.

The prefactor in [ggH/P](ggH/P), up to a d-independent constant, is

$$
P(d)=5832^{(d-6)/2}2^{d/2}
\frac{\Gamma(d/2-1)^4\Gamma(d-4)}{\Gamma(3d-6)}.
$$

The example command uses reference D=8 and
positivity constraints from D=12; the supplied C has a pole at D=10.

### ps5

Thirty-one massless one-to-five phase-space master integrals, ordered
RRRR[1],...,RRRR[31], with `g_i=RRRR[i]/RRRR[1]`. RRRR[1] is the phase-space
volume. M is 31-by-31 and C is 138-by-31.

The DRR comes from O. Gituliar, V. Magerya and A. Pikelner,
[Five-Particle Phase-Space Integrals in QCD](https://arxiv.org/abs/1803.09084),
JHEP 06 (2018) 099, and its ancillary recurrence data.

The prefactor in [ps5/P](ps5/P), up to a d-independent constant, is

$$
P(d)=800000^{(d-6)/2}
\frac{\Gamma(d/2-1)^5\prod_{k=1}^{4}\Gamma((d-k)/2)}
{\Gamma(2d-4)\Gamma(5d/2-5)}.
$$

The prefactor includes normalization by the maximum Gram determinant,
`Delta_max=1/800000`.

## Mathematica output

Add `-o X.wl` to save the result:

```sh
./ps-pos-drr ggH -r 8 -s 12 -n 3 -e 2 -o X.wl
```

The file contains `{Dref, {X1, ..., XN}}`. X1 is an analytic expression for
`P(Dref-2 ep)/P(Dref)`. The other entries are truncated series whose
coefficients are `Around[(L+U)/2, Abs[U-L]/2]`, where L and U are the bounds.
Numbers are printed with digits appropriate to their uncertainty, with outward
rounding to preserve the intervals. Existing output files are overwritten.

To obtain the g normalization:

```mathematica
{dref, X} = Get["X.wl"];
g = (Series[#/First[X], {ep, 0, 2}] &) /@ X;
g[[1]] = 1;
```

Replace 2 with the expansion order used. The exported intervals contain no
correlation information; subsequent `Around` arithmetic propagates uncertainties.

## License

[MIT](LICENSE). Please cite the corresponding reference when using an example.
