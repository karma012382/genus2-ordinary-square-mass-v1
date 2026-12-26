# genus2-ordinary-square-mass-v1

Release v1.0.0, 2026-12-26.

Author: KΛRMA Research. Licence: MIT.

This package contains a manuscript and an exact-integer verification script for the following formula. Let $q=p^a$, let $p\nmid t$ and $t^2<4q$, and write $t^2-4q=D=D_0f^2$ with $D_0$ fundamental. Put $H_0=2h(D_0)/w(D_0)$ and $s_r(\ell^k)=\ell^{rk}+(1-\chi(\ell))\sum_{b<k}\ell^{rb}$, extended multiplicatively. Then the weighted numbers of principally polarized abelian surfaces ($T$) and of smooth genus-2 curves ($J$) over $\mathbf F_q$ with Weil polynomial $(X^2-tX+q)^2$ are

$$T=\frac{H_0}{48}\bigl(|D|\,s_1(f)-s_3(f)\bigr),\qquad J=T-\frac{H_0^2s_1(f)^2}{8},$$

for every conductor $f$.

## Contents

| file | content |
|---|---|
| `MANUSCRIPT.md` | manuscript (Markdown with TeX math) |
| `MANUSCRIPT.tex` | the same manuscript as a LaTeX source |
| `SUMMARY_KO.md` | summary in Korean |
| `verify.py` | exact-integer verification script |
| `data/samples.tsv` | 21 fixed parameter sets $(q,t)$ with $D_0$, $f$, $T$, $J$ |
| `data/local_factors.tsv` | local factors $(A+\epsilon B)/2$ for $\ell\in\{2,3,5,7\}$, $k\le5$ |
| `data/curve_census.tsv` | elliptic mass, $T$ and $J$ for all ordinary classes over $\mathbf F_3,\mathbf F_5,\mathbf F_7$ |
| `SHA256SUMS.txt` | SHA-256 of every other file |
| `LICENSE` | MIT licence text |

## Verification

Requires Python 3.8 or later and nothing else. The script uses integers and pairs of integers only. It makes no network access, writes no files, and reads only the files listed above, by name.

```
python3 verify.py                # last line: FloatOps=0 BAD=0 EXIT=0
python3 verify.py --force-fail   # 24 planted faults, each REJECTED; last line ends with EXIT=1
python3 verify.py --list-faults
python3 verify.py --fault NAME
```

A normal run performs 39,879 checks in a few seconds. Section 9 of the manuscript lists the check groups.

## Scope

The manuscript proves the local computations and the global assembly. It quotes the classical inputs listed in its Section 1.2: Deligne's equivalence and Howe's polarization dictionary, the local and global classification of hermitian forms, the Tamagawa number of the unitary group, the class number formula, and the Torelli theorem for genus-2 curves. The script checks the closed formulas and the finite local lemmas at fixed parameters only. It does not replace the proof or the quoted results. Section 10 of the manuscript gives the attribution to prior work and lists the sources that were not consulted.
