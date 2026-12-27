# An explicit mass formula for ordinary square isogeny classes of abelian surfaces

Kangsu Kim · KΛRMA Research · ORCID 0009-0003-3133-8151 · KARMA082@proton.me · Release v1.0.3, 2026-12-27 · MIT License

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
| `data/curve_census.tsv` | $M_E$ (weighted number of elliptic curves), $J$ and reconstructed $T$ for all ordinary classes over $\mathbf F_3,\mathbf F_5,\mathbf F_7$ |
| `SHA256SUMS.txt` | SHA-256 of every other release file, including the PDF |
| `.gitattributes` | preserve file bytes on Git checkout |
| `CITATION.cff` | citation metadata |
| `LICENSE` | MIT licence text |

The SHA-256 of `MANUSCRIPT.pdf` is

```text
a5080b5d3aa9fc08ea02a7dc90549a576afffb146a5f8f99dcc8bdb1495db1a9
```

## Results and sources

At each prime dividing the conductor, Proposition 4.5 sums the masses of self-dual rank-two lattices over the non-maximal order $\mathbf Z_\ell+\ell^k\mathcal O_\ell$ for $k\ge1$, including ramification at 2. Section 7 combines the signed terms $s_3(\ell^k)$ over admissible hermitian planes.

[Howe (2022)](https://doi.org/10.5802/ahl.133), Theorem 1.1 and Corollary 1.2, counts isomorphism classes in simple ordinary strata with fixed endomorphism ring under norm and order hypotheses. Proposition 2.3 includes maximal CM orders among the convenient orders. Here $\mathrm{End}^0_{\mathbf F_q}(A)=M_2(K)$ and $R_f$ acts by scalars. [Achter and Howe](https://arxiv.org/abs/1510.00481), Proposition 3.2, bound an unweighted count across ordinary traces for fixed $q$. We weight a single class at fixed $t$.

Howe's proof of Theorem 6.1 uses (6.1) to obtain the unweighted elliptic product for $D_0\notin\{-3,-4\}$. The elliptic mass $M_E$ divides each stratum count by its own unit group order (6 or 4 at the exceptional maximal orders, 2 otherwise). The product polarization gives the decomposable mass $M_E^2/2$.

[Marseglia (2019)](https://doi.org/10.1007/s40993-019-0174-x) describes the isomorphism classes of abelian varieties isogenous to a power of an ordinary variety with square-free Weil polynomial, and their polarizations, by modules over an order.

[Achter, Altuğ, Garcia and Gordon (2023), Theorem A](https://doi.org/10.2140/ant.2023.17.1239), express the weighted size of a principally polarized isogeny class with commutative endomorphism ring as a product of local factors when the variety is ordinary or the base field is prime. In the square class the endomorphism ring is an order in $M_2(K)$, and Theorem 1.2 gives the weighted size in closed form.

For $f=1$ both formulas follow from earlier results. Section 10.1 combines the [Kirschmer–Narbonne–Ritzenthaler–Robert correspondence](https://arxiv.org/abs/2004.08315) with [Jürgens–Zimmermann genus masses](https://arxiv.org/abs/1512.03297v2), local signs, the product calculation and Torelli. [Howe–Nart–Ritzenthaler, Theorem 2.3](https://arxiv.org/abs/math/0607515) already implies $J=0$ exactly for $D=-3,-4,-7$.

## Verification

Over $\mathbf F_3,\mathbf F_5,\mathbf F_7$, the census counts elliptic and genus-2 curves to obtain $M_E$ and $J$ directly. It reconstructs $T=J+M_E^2/2$ for the 22 ordinary classes. Sections 2–8 prove the formula for all parameters from the inputs in Section 1.2.

The script requires Python 3.8 or later and nothing else. It uses integers and pairs of integers only. It makes no network access, writes no files, and reads the manifest and a fixed list of files. It ignores `.git` and `.gitattributes`. Run `sha256sum -c SHA256SUMS.txt` in the release directory to check all entries, including `.gitattributes`.

```
python3 verify.py                # last line: FloatOps=0 BAD=0 EXIT=0
python3 verify.py --force-fail   # 24 planted faults, each REJECTED; last line ends with EXIT=1
python3 verify.py --list-faults
python3 verify.py --fault NAME
```

A normal run performs 39,882 checks in eight groups and takes a few seconds. They include the local factors at 266 parameter cells with $\ell\le13$ and $k\le6$. Section 9 of the manuscript lists the groups.

## AI-assisted research disclosure

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
