# An explicit mass formula for ordinary square isogeny classes of abelian surfaces

KΛRMA Research · Release v1.0.1, 2026-12-26 · MIT License

This package contains the manuscript *Principally polarized abelian surfaces and genus-2 curves in ordinary square isogeny classes: an explicit mass formula for every conductor* and an exact-integer verification script for the following formula. Let $q=p^a$, let $p\nmid t$ and $t^2<4q$, and write $t^2-4q=D=D_0f^2$ with $D_0$ fundamental. Put $H_0=2h(D_0)/w(D_0)$ and $s_r(\ell^k)=\ell^{rk}+(1-\chi(\ell))\sum_{b<k}\ell^{rb}$, extended multiplicatively. Then the weighted numbers of principally polarized abelian surfaces ($T$) and of smooth genus-2 curves ($J$) over $\mathbf F_q$ with Weil polynomial $(X^2-tX+q)^2$ are

$$T=\frac{H_0}{48}\bigl(|D|\,s_1(f)-s_3(f)\bigr),\qquad J=T-\frac{H_0^2s_1(f)^2}{8},$$

for every conductor $f$.

## Contents

| file | content |
|---|---|
| `MANUSCRIPT.md` | manuscript (Markdown with TeX math) |
| `MANUSCRIPT.tex` | the same manuscript as a LaTeX source |
| `MANUSCRIPT.pdf` | typeset manuscript |
| `SUMMARY_KO.md` | summary in Korean |
| `verify.py` | exact-integer verification script |
| `data/samples.tsv` | 21 fixed parameter sets $(q,t)$ with $D_0$, $f$, $T$, $J$ |
| `data/local_factors.tsv` | local factors $(A+\epsilon B)/2$ for $\ell\in\{2,3,5,7\}$, $k\le5$ |
| `data/curve_census.tsv` | elliptic mass, $T$ and $J$ for all ordinary classes over $\mathbf F_3,\mathbf F_5,\mathbf F_7$ |
| `SHA256SUMS.txt` | SHA-256 of the source and data files |
| `LICENSE` | MIT licence text |

The SHA-256 of `MANUSCRIPT.pdf` is

```text
95b58a4c6f2fe148482b250dadaf9e80ec07ca4864cdfde35db6678ca188e8e6
```

## Results and sources

The manuscript proves the local computations and the global assembly. It uses the classical inputs listed in its Section 1.2: Deligne's equivalence and Howe's polarization dictionary, the local and global classification of hermitian forms, the Tamagawa number of the unitary group, the class number formula, and the Torelli theorem for genus-2 curves. Section 10 relates the result to prior work.

## Verification

Independent pure-integer verification (`verify.py`) reproduces the formulas for $T$ and $J$, the local factors and the finite local lemmas at every tested parameter. It includes a direct count of all elliptic and genus-2 curves over $\mathbf F_3$, $\mathbf F_5$ and $\mathbf F_7$.

The script requires Python 3.8 or later and nothing else. It uses integers and pairs of integers only. It makes no network access, writes no files, and reads only the files listed in `SHA256SUMS.txt`, by name.

```
python3 verify.py                # last line: FloatOps=0 BAD=0 EXIT=0
python3 verify.py --force-fail   # 24 planted faults, each REJECTED; last line ends with EXIT=1
python3 verify.py --list-faults
python3 verify.py --fault NAME
```

A normal run performs 39,879 checks in a few seconds. Section 9 of the manuscript lists the check groups.
