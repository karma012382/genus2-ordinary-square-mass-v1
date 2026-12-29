# Principally polarized abelian surfaces and genus-2 curves in ordinary square isogeny classes: an explicit mass formula for every conductor

Kangsu Kim · KΛRMA Research · ORCID 0009-0003-3133-8151 · KARMA082@proton.me

Release v1.0.3, 2026-12-27. Licence: MIT.

## Abstract

Let $q=p^a$ and let $t$ be an integer with $p\nmid t$ and $t^2<4q$. Write $t^2-4q=D_0f^2$ with $D_0$ a fundamental discriminant. We compute the weighted number $T$ of principally polarized abelian surfaces over $\mathbf F_q$ with Weil polynomial $(X^2-tX+q)^2$, and the weighted number $J$ of smooth genus-2 curves over $\mathbf F_q$ whose Jacobian has this Weil polynomial. For every conductor $f$,

```math
T=\frac{H_0}{48}\bigl(|D|\,s_1(f)-s_3(f)\bigr),\qquad J=T-\frac{H_0^2\,s_1(f)^2}{8},
```

where $D=t^2-4q$, $H_0=2h(D_0)/w(D_0)$, and $s_r$ is an explicit multiplicative function. We evaluate the local masses of self-dual rank-two lattices over the non-maximal orders $\mathbf Z_\ell+\ell^k\mathcal O_\ell$ for $k\ge1$, including ramification at 2. Summing over the admissible hermitian planes gives the global formula. For $f=1$ both masses follow from earlier lattice mass formulas and the elliptic product calculation. An exact-integer script counts curves over $\mathbf F_3$, $\mathbf F_5$ and $\mathbf F_7$ and reconstructs the surface mass.

## 1. Introduction

### 1.1 Statement

Throughout, $q=p^a$ is a prime power and $t\in\mathbf Z$ satisfies $p\nmid t$ and $t^2<4q$. The polynomial $X^2-tX+q$ is then the Weil polynomial of an isogeny class of ordinary elliptic curves over $\mathbf F_q$, and $(X^2-tX+q)^2$ is the Weil polynomial of the isogeny class of $E\times E$ for any curve $E$ in it. Put

```math
D=t^2-4q=D_0f^2,
```

where $D_0<0$ is the discriminant of the imaginary quadratic field $K=\mathbf Q(\sqrt D)$ and $f\ge1$. Let $\mathcal O$ be the ring of integers of $K$, $w=|\mathcal O^\times|$, $h=h(D_0)$ the class number, $\chi=\left(\frac{D_0}{\cdot}\right)$ the Kronecker character and

```math
H_0=\frac{2h}{w}.
```

For $r\ge1$ define a multiplicative function of $f$ by

```math
s_r(\ell^k)=\ell^{rk}+\bigl(1-\chi(\ell)\bigr)\sum_{b=0}^{k-1}\ell^{rb}\qquad(\ell\ \text{prime},\ k\ge0),
```

so that $s_r(1)=1$ and the empty sum is $0$.

**Definition 1.1.** $T=T(q,t)$ is the sum, over the $\mathbf F_q$-isomorphism classes of principally polarized abelian surfaces $(A,\lambda)$ over $\mathbf F_q$ with Weil polynomial $(X^2-tX+q)^2$, of $1/|\mathrm{Aut}(A,\lambda)|$. $J=J(q,t)$ is the sum, over the $\mathbf F_q$-isomorphism classes of smooth projective geometrically integral curves $C/\mathbf F_q$ of genus 2 whose Jacobian has Weil polynomial $(X^2-tX+q)^2$, of $1/|\mathrm{Aut}_{\mathbf F_q}(C)|$.

**Theorem 1.2.** For every $q$, $t$ as above,

```math
T=\frac{H_0}{48}\bigl(|D|\,s_1(f)-s_3(f)\bigr),\qquad J=T-\frac{H_0^2\,s_1(f)^2}{8}.
```

**Corollary 1.3 (maximal scalar order).** If $f=1$, so $R_f=\mathcal O_K$, then $T=H_0(|D_0|-1)/48$ and $J=H_0(|D_0|-1-6H_0)/48$.

**Proposition 1.4 (elliptic mass).** The weighted number $M_E$ of elliptic curves over $\mathbf F_q$ with trace $t$ is $\sum_{g\mid f}h(R_g)/|R_g^\times|=H_0\,s_1(f)/2$, where $R_g=\mathbf Z+g\mathcal O$.

Proposition 1.4 is classical. For $D_0\notin\{-3,-4\}$ see also the proof of [How22, Theorem 6.1]. Section 8 treats all unit groups and shows that the decomposable mass is half the square of the elliptic mass $M_E$. Thus the known maximal-order inputs for $T$ in Section 10.1 also give Corollary 1.3 for $J$ by Torelli.

**Example 1.5.** For $(q,t)=(7,1)$ one has $D=-27$, $D_0=-3$, $f=3$, $H_0=1/3$, $s_1(3)=4$, $s_3(3)=28$, hence $T=5/9$ and $J=1/3$. A direct count of all genus-2 curves over $\mathbf F_7$ gives the same value of $J$ (Section 9). Further values are in Appendix B.

### 1.2 What is proved here and what is quoted

The local computations (Sections 3 to 6) and the global assembly (Sections 7 and 8) are proved in this text. The following results are quoted.

- (Q1) Deligne's equivalence between ordinary abelian varieties over $\mathbf F_q$ and Deligne modules [Del69], and Howe's description of polarizations on Deligne modules [How95, Sections 4 and 13].
- (Q2) The classification of non-degenerate hermitian spaces over local fields by dimension and determinant [Jac62], and Landherr's theorem: a hermitian space over a number field is determined by its localizations, and local data come from a global space exactly when the product formula for the norm residue symbols of the determinant holds [Lan35]; see also [Gro21, Theorem 3.1] for the statement in the form used here.
- (Q3) The Tamagawa number $\tau(U(V))=2$ of the unitary group of a hermitian space over an imaginary quadratic field, with the Tamagawa measure normalized by the convergence factors $L_\ell=(1-\chi(\ell)\ell^{-1})^{-1}$ and the global factor $L(1,\chi)^{-1}$ [GY00, (10.9)], [KR14, Section 8, (8.1)].
- (Q4) Dirichlet's class number formula $L(1,\chi)=\pi H_0/\sqrt{|D_0|}$ and $\zeta(2)=\pi^2/6$.
- (Q5) The classification of principally polarized abelian surfaces over a field as Jacobians of smooth genus-2 curves, products of two elliptic curves with the product polarization, or restrictions of scalars from a quadratic extension, together with the Torelli theorem for genus-2 curves with descent of automorphisms [How95, Section 13]. See also [AH17, Section 11.2] and its reference to González, Guàrdia and Rotger [GGR05, Theorem 3.1] for the three cases.
- (Q6) The class number formula for imaginary quadratic orders [Cox89, Theorem 7.24], used in Section 8 only in the form of a short derivation that we include.

Section 9 tests the closed formulas at fixed parameters by exact integer computation.

### 1.3 Relation to prior work

The correspondence between principally polarized varieties in the isogeny class of $E^g$ and unimodular hermitian lattices over the orders containing $\mathbf Z[\pi]$ is due to Kirschmer, Narbonne, Ritzenthaler and Robert [KNRR22], who also give the dyadic unit norm groups used in Lemma 4.3 and an algorithm that reaches non-maximal orders through sublattices of lattices over the maximal order. Genus masses for unimodular lattices over the maximal order, including the dyadic genera and their parity, are in Jürgens and Zimmermann [JZ], who rely on the local densities of Gan and Yu [GY00]; the dyadic ramified densities are due to Cho [Cho16, Cho18]. Combining these with the dictionary gives Corollary 1.3 for $T$. Narbonne's thesis [Nar22, Section 1.2] contains explicit masses for $D=-15$ and for $D=-56$ that agree with Corollary 1.3. The structure of the subtraction that produces $J$ from $T$ is the same as in the supersingular formula of Ibukiyama, Katsura and Oort [IKO86].

Howe [How22, Theorem 1.1 and Corollary 1.2] counts isomorphism classes of principally polarized varieties in a stratum of a simple ordinary isogeny class with a prescribed endomorphism ring. The hypotheses include a convenient order and a surjective norm on class groups. Maximal orders in CM fields and many non-maximal orders are convenient [How22, Proposition 2.3 and Corollary 3.2]. The elliptic specialization enters Section 8.1. In our square class every surface is isogenous to $E^2$ and has rational endomorphism algebra $M_2(K)$. The order $R_f$ acts by scalars.

Marseglia [Mar19] describes the isomorphism classes of abelian varieties isogenous to a power of an ordinary variety, and their polarizations, by modules over an order. Achter, Altuğ, Garcia and Gordon [AAGG23, Theorem A] express the automorphism-weighted size of a principally polarized isogeny class as a product of local factors when the endomorphism ring is commutative. For the square class the endomorphism ring is an order in $M_2(K)$, and Theorem 1.2 gives the weighted size in closed form.

Achter and Howe [AH17, Proposition 3.2 and Section 7] bound the number $X_q$ of ordinary split isotypic principally polarized surfaces up to isomorphism, summed over traces at fixed $q$. Here $T(q,t)$ weights one such class at a fixed elliptic trace $t$ by reciprocal automorphism orders.

## 2. Hermitian lattices attached to the isogeny class

Let $\pi$ be a root of $X^2-tX+q$ in $K$ and $\bar\pi=t-\pi$ its conjugate. The order $\mathbf Z[\pi]=\mathbf Z[\pi,\bar\pi]$ has discriminant $t^2-4q=D_0f^2$, so $\mathbf Z[\pi]=R_f:=\mathbf Z+f\mathcal O$.

**2.1 Deligne modules.** By (Q1), the category of abelian surfaces over $\mathbf F_q$ in our isogeny class is equivalent to the category of $R_f$-lattices in $K^2$, that is, finitely generated $R_f$-submodules $L\subset K^2$ with $L\otimes\mathbf Q=K^2$, with $\pi$ acting as Frobenius. Every such $L$ satisfies Deligne's conditions: the action of $\pi$ is semisimple with characteristic polynomial $(X^2-tX+q)^2$, the reduction $X(X-t)$ of $X^2-tX+q$ modulo $p$ has the two distinct roots $0$ and $t$, so exactly half of the eigenvalues are $p$-adic units, and $q/\pi=\bar\pi\in R_f$. Morphisms of surfaces correspond to $R_f$-linear maps, so isomorphisms correspond to elements of $\mathrm{GL}_2(K)$ carrying one lattice onto the other.

In particular, for the surface corresponding to $L$,

```math
\mathrm{End}_{\mathbf F_q}(A)=\mathrm{End}_{R_f}(L),\qquad \mathrm{End}^0_{\mathbf F_q}(A)=\mathrm{End}_K(K^2)=M_2(K).
```

Indeed, commuting with $\pi$ over $\mathbf Q$ is equivalent to $K$-linearity. The sum includes lattices stable under larger scalar orders when $f>1$.

**2.2 Polarizations.** Write $\mathcal O=\mathbf Z[\omega]$ with $\omega^2=T_0\omega-n$, put $\delta=\omega-\bar\omega$ and $\theta=\delta^{-1}$. Fix the embedding $\iota:K\to\mathbf C$ determined by the CM type of the isogeny class and replace $\omega$ by $\bar\omega$ if necessary, so that $\mathrm{Im}\,\iota(\delta)>0$. For a hermitian form $h$ on $K^2$, linear in the first variable, put

```math
E_h(x,y)=\mathrm{Tr}_{K/\mathbf Q}\bigl(\theta\,h(x,y)\bigr).
```

**Lemma 2.1.** (a) $E_h$ is alternating and $E_h(ax,y)=E_h(x,\bar ay)$ for $a\in K$. Conversely, every alternating $\mathbf Q$-bilinear form $E$ on $K^2$ with $E(ax,y)=E(x,\bar ay)$ equals $E_h$ for a unique hermitian $h$. (b) For $z=s+u\omega$ with $s,u\in\mathbf Q$ one has $\mathrm{Tr}_{K/\mathbf Q}(\theta z)=u$; thus $E_h$ takes the $\omega$-coefficient of $h$. (c) If $M$ is an $\mathcal O$-lattice, its dual $M^\#=\{z:E_h(z,M)\subset\mathbf Z\}$ equals $\{z:h(z,M)\subset\mathcal O\}$.

*Proof.* (b) We have $\delta^2=T_0^2-4n$ and $\theta=\delta/\delta^2$. A direct expansion gives $\delta z=(-2un-T_0s)+(2s+T_0u)\omega$, whose trace is $u(T_0^2-4n)$; dividing by $\delta^2$ gives $u$. (a) Since $\bar\theta=-\theta$ and $h(y,x)=\overline{h(x,y)}$, we get $E_h(y,x)=-E_h(x,y)$, and $h(ax,y)=a\,h(x,y)$, $h(x,\bar ay)=a\,h(x,y)$ give the adjoint relation. Conversely, for fixed $x,y$ the map $a\mapsto E(ax,y)$ is $\mathbf Q$-linear on $K$, so there is a unique $h(x,y)\in K$ with $E(ax,y)=\mathrm{Tr}(a\theta h(x,y))$ for all $a$, because the trace form is non-degenerate. Linearity of $h$ in $x$ is clear; the adjoint relation gives $h(x,ay)=\bar a\,h(x,y)$, and alternation together with $\bar\theta=-\theta$ gives $h(y,x)=\overline{h(x,y)}$. (c) For $m\in M$ and $a\in\mathcal O$ we have $\bar am\in M$ and $E_h(z,\bar am)=\mathrm{Tr}(a\theta h(z,m))$. Hence $E_h(z,M)\subset\mathbf Z$ if and only if $\theta h(z,m)$ lies in the trace dual of $\mathcal O$ for all $m$. Since $\mathcal O=\mathbf Z[\omega]$, the trace dual is $\delta^{-1}\mathcal O=\theta\mathcal O$, and the condition becomes $h(z,M)\subset\mathcal O$. $\square$

By [How95, (4.5)-(4.9), p. 2370] and (Q1), a polarization of the surface attached to $L$ is an alternating form $b=\mathrm{Tr}\circ S$ on $L$ with $S$ skew-hermitian and $\mathrm{Im}\,\iota(S(x,x))\le0$, non-degenerate on $L\otimes\mathbf Q$. With $S=\theta h$ we have $\iota(\theta)\in i\mathbf R_{<0}$, so this condition says exactly that $h$ is positive definite; note $E_h(\delta x,x)=2h(x,x)$. (The opposite ordering convention for $b$ replaces $E_h$ by $-E_h$ and does not change the count.) The polarization is principal if and only if $L=L^\#$ for $E_h$. An isomorphism of polarized surfaces is a $K$-linear isometry carrying one lattice onto the other.

**Corollary 2.2.** $T$ is the sum, over the isometry classes of pairs $(V,L)$ with $V$ a positive definite hermitian $K$-plane and $L\subset V$ a self-dual $R_f$-lattice, of $1/|U(L)|$, where $U(L)$ is the finite group of isometries of $V$ preserving $L$.

This is the correspondence of [KNRR22, Corollary 3.6], written for the alternating form $E_h$. We do not require $L$ to be free over $R_f$, nor $R_f$ to be its multiplier ring.

## 3. Local lattice types

Fix a prime $\ell$. In Sections 3 to 6 we work over $\mathbf Z_\ell$ and keep the notation $K$, $\mathcal O$ for $K\otimes\mathbf Q_\ell$ and $\mathcal O\otimes\mathbf Z_\ell=\mathbf Z_\ell[\omega]$. Put $x=\chi(\ell)\in\{1,-1,0\}$ (split, inert, ramified), $d=v_\ell(D_0)$, $k=v_\ell(f)$ and $R_i=\mathbf Z_\ell+\ell^i\mathcal O$, so that $R_f\otimes\mathbf Z_\ell=R_k$.

**Lemma 3.1 (types).** Let $L$ be an $R_k$-lattice in $K^2$ and $M=\mathcal OL$. There are an $\mathcal O$-basis $(u,v)$ of $M$ and integers $0\le i\le j\le k$ with $L=R_iu\oplus R_jv$. The pair $(i,j)$ is determined by $L$, and conversely each $R_iu\oplus R_jv$ with $i,j\le k$ is an $R_k$-lattice.

*Proof.* $M$ is free of rank 2 over the semi-local principal ideal ring $\mathcal O$. Let $\mathfrak r$ be the Jacobson radical of $\mathcal O$ and $\bar L$ the image of $L$ in $M/\mathfrak rM$; it is an $\mathbf F_\ell$-subspace with $\mathcal O\bar L=M/\mathfrak rM$. We choose $u,v\in L$ whose images form a basis of $M/\mathfrak rM$; by Nakayama's lemma $(u,v)$ is then an $\mathcal O$-basis of $M$. If $\mathcal O$ is local with residue field $\kappa$, take $u$ with $\bar u\ne0$; since $\kappa\bar L$ is 2-dimensional, $\bar L\not\subset\kappa\bar u$, and we take $v$ with $\bar v\notin\kappa\bar u$. If $\ell$ splits, $M/\mathfrak rM=\mathbf F_\ell^2\times\mathbf F_\ell^2$ and both projections $\pi_1,\pi_2$ map $\bar L$ onto $\mathbf F_\ell^2$. A vector space is not the union of two proper subspaces, so there is $u\in L$ with $\pi_1(\bar u)\ne0\ne\pi_2(\bar u)$, and then $v\in L$ with $\pi_m(\bar v)\notin\mathbf F_\ell\pi_m(\bar u)$ for $m=1,2$, since each condition fails only on a proper subspace of $\bar L$.

Put $L_0=\mathbf Z_\ell u\oplus\mathbf Z_\ell v\subset L$. Then $M=L_0\oplus\omega L_0$, and since $L\supset L_0$ we get $L=L_0\oplus\omega N$ with $N=\{y\in L_0:\omega y\in L\}$. Stability under $\ell^k\omega$ gives $\ell^kL_0\subset N\subset L_0$. By the elementary divisor theorem there is a basis $(u',v')$ of $L_0$, obtained from $(u,v)$ by an element of $\mathrm{GL}_2(\mathbf Z_\ell)\subset\mathrm{GL}_2(\mathcal O)$, with $N=\ell^i\mathbf Z_\ell u'\oplus\ell^j\mathbf Z_\ell v'$ and $0\le i\le j\le k$. Then $L=R_iu'\oplus R_jv'$. The quotient $M/L\cong\mathbf Z/\ell^i\oplus\mathbf Z/\ell^j$ determines $(i,j)$. $\square$

**Lemma 3.2 (endomorphisms).** Let $L=R_iu\oplus R_jv$ with $i\le j$ and write endomorphisms of $K^2$ as matrices with respect to $(u,v)$, with $g(u)=g_{11}u+g_{21}v$ and $g(v)=g_{12}u+g_{22}v$. Then $\mathrm{End}(L)$ consists of the matrices with $g_{11},g_{12}\in R_i$, $g_{21}\in\ell^{j-i}R_i$, $g_{22}\in R_j$. For the additive Haar measure on $M_2(\mathcal O)$ of total mass 1, its volume is $\ell^{-i-3j}$. An endomorphism lies in $\mathrm{Aut}(L)$ if and only if its determinant is a unit of $\mathcal O$.

*Proof.* The conditions on $g_{11}$, $g_{12}$ and $g_{22}$ follow from $1\in R_j\subset R_i$. For $g_{21}$ we need $\{z\in\mathcal O:zR_i\subset R_j\}=\ell^{j-i}R_i$. Write $z=s+u\omega$. Then $z\in R_j$ means $\ell^j\mid u$, and $\ell^i\omega z=-\ell^iun+\ell^i(s+uT_0)\omega\in R_j$ means $\ell^{j-i}\mid s+uT_0$, hence $\ell^{j-i}\mid s$. So $z\in\ell^{j-i}\mathbf Z_\ell+\ell^j\mathcal O=\ell^{j-i}R_i$, and the converse is clear. The volumes of $R_i$, $\ell^{j-i}R_i$ and $R_j$ are $\ell^{-i}$, $\ell^{-2(j-i)-i}$ and $\ell^{-j}$, with product $\ell^{-i}\cdot\ell^{-i}\cdot\ell^{i-2j}\cdot\ell^{-j}=\ell^{-i-3j}$. Every automorphism of $L$ preserves $M=\mathcal OL$ and so lies in $\mathrm{GL}_2(\mathcal O)$. Conversely, if $g\in\mathrm{End}(L)\cap\mathrm{GL}_2(\mathcal O)$, then $g$ preserves $M$ and the index $[M:gL]=[M:L]$, so $gL\subset L$ forces $gL=L$. $\square$

**Gram coordinates.** For $L=R_iu\oplus R_jv$ and a hermitian form $h$ write

```math
h(u,u)=\ell^{-i}a,\qquad h(v,v)=\ell^{-j}b,\qquad h(u,v)=\ell^{-i}w,\qquad w=c+\ell^ie\,\omega,
```

with $a,b,c,e\in\mathbf Q_\ell$; every hermitian form has unique such coordinates. Put

```math
\Delta=ab-\ell^{j-i}N(w)=\ell^{i+j}\det H,\qquad N(w)=c^2+T_0\ell^ice+n\ell^{2i}e^2,
```

where $H$ is the Gram matrix of $h$ in the basis $(u,v)$.

**Lemma 3.3 (integrality criterion).** $L$ is self-dual for $E_h$ if and only if $a,b,c,e\in\mathbf Z_\ell$ and $\Delta\in\mathbf Z_\ell^\times$.

*Proof.* Use the $\mathbf Z_\ell$-basis $(e_1,e_2,e_3,e_4)=(u,\ell^i\omega u,v,\ell^j\omega v)$ of $L$ and put $p_{rs}=E_h(e_r,e_s)$. By Lemma 2.1(b), $E_h$ is the $\omega$-coefficient of $h$, and $h(\alpha y,\beta y')=\alpha\bar\beta\,h(y,y')$. Using $\bar\omega=T_0-\omega$ and $\omega\bar\omega=n$ one finds

```math
(p_{12},p_{13},p_{14},p_{23},p_{24},p_{34})=\bigl(-a,\ e,\ -\ell^{j-i}c,\ c+\ell^iT_0e,\ \ell^{i+j}ne,\ -b\bigr).
```

For instance $p_{23}$ is the $\omega$-coefficient of $\omega w=c\omega+\ell^ie(T_0\omega-n)$, and $p_{14}$ is $\ell^{j-i}$ times the $\omega$-coefficient of $(T_0-\omega)w$, which is $-c$. The lattice is self-dual if and only if the matrix $P=(p_{rs})$ lies in $\mathrm{GL}_4(\mathbf Z_\ell)$, that is, its entries are integral and $\det P$ is a unit; for an integral matrix with unit determinant the adjugate gives an integral inverse. If the six entries are integral, then $a=-p_{12}$, $b=-p_{34}$, $e=p_{13}$ and

```math
c=p_{23}-\ell^iT_0\,p_{13}
```

are integral. Conversely, if $a,b,c,e$ are integral, all six entries are integral because $j\ge i$. Finally

```math
\mathrm{Pf}(P)=p_{12}p_{34}-p_{13}p_{24}+p_{14}p_{23}=ab-\ell^{i+j}ne^2-\ell^{j-i}c(c+\ell^iT_0e)=\Delta,
```

and $\det P=\mathrm{Pf}(P)^2$. $\square$

**Remark 3.4.** The integrality of $(a,b,c,e)$ is not implied by the unit condition on $\Delta$. For $i=j=0$ and $H=\mathrm{diag}(\ell^{-1},\ell)$ we have $\Delta=1$ but $p_{12}=-\ell^{-1}\notin\mathbf Z_\ell$. Likewise the coordinate $c$ is recovered from the Gram entries as $p_{23}-\ell^iT_0p_{13}$, not as $p_{23}$, whenever $T_0\ne0$.

## 4. Local densities

**4.1 Measures.** Let $dg_0$ and $dH$ be the additive Haar measures on $M_2(K)$ and on the hermitian $2\times2$ matrices $\mathrm{Herm}_2(K)$, normalized by $\mathrm{vol}(M_2(\mathcal O))=1$ and $\mathrm{vol}(\mathrm{Herm}_2(\mathcal O))=1$; on $\mathrm{Herm}_2$ the coordinates are the two diagonal entries in $\mathbf Q_\ell$ and the off-diagonal entry in $K$. Put

```math
dg=|N\det g|^{-2}\,dg_0,\qquad dY=|\det H|^{-2}\,dH.
```

$dg$ is a Haar measure on $\mathrm{GL}_2(K)$. The map $H\mapsto g^*Hg$ multiplies $dH$ by $|N\det g|^2$: for diagonal $g=\mathrm{diag}(\lambda,\mu)$ the three coordinates are multiplied by $N\lambda$, $N\mu$ and $\bar\lambda\mu$; elementary unipotent matrices act by unipotent triangular maps; and the transposition of coordinates preserves $dH$. The split case is the same, componentwise. Since $\det(g^*Hg)=N(\det g)\det H$, the measure $dY$ is invariant. Let $\mu=dg/dY$ be the quotient measure on the unitary group $U(V)$ of a hermitian plane $V$, defined by the orbit map $g\mapsto g^*H_Vg$ from $\mathrm{GL}_2(K)$ onto the set of Gram matrices of $V$.

The Gram matrix of $h$ in the basis $(gu,gv)$ is $g^{\mathrm T}H\bar g=(\bar g)^*H(\bar g)$. All lattices $R_iu\oplus R_jv$ and their automorphism groups are stable under the conjugation of $K$, so replacing $g$ by $\bar g$ does not change any of the volumes below.

**4.2 The local mass.** For a hermitian plane $V$ over $K$, let $S_k(V)$ be the set of self-dual $R_k$-lattices in $V$ and

```math
F(V)=\sum_{L\in U(V)\backslash S_k(V)}\frac{1}{\mu(\mathrm{Stab}_{U(V)}L)}.
```

Fix a type $(i,j)$, the standard lattice $L_{ij}=R_ie_1\oplus R_je_2$ of $K^2$, its stabilizer $K_{ij}=\mathrm{Aut}(L_{ij})$ in $\mathrm{GL}_2(K)$ and the set $X_{ij}(V)$ of Gram matrices of $V$ for which $L_{ij}$ is self-dual (Lemma 3.3). The image of a coset $gK_{ij}$ under the orbit map is a subset of $X_{ij}(V)$, the images of different $U(V)$-orbits are disjoint, and every element of $X_{ij}(V)$ is attained. Two elements $gk,gk'$ have the same image if and only if $gk'k^{-1}g^{-1}\in U(V)\cap gK_{ij}g^{-1}=\mathrm{Stab}(gL_{ij})$. Integrating along the fibres therefore gives $\mathrm{vol}_{dY}(\text{image of }gK_{ij})=\mathrm{vol}_{dg}(K_{ij})/\mu(\mathrm{Stab}(gL_{ij}))$. Summing over orbits,

```math
F(V)=\sum_{0\le i\le j\le k}\frac{\mathrm{vol}_{dY}(X_{ij}(V))}{\mathrm{vol}_{dg}(K_{ij})}.\tag{4.1}
```

Each $X_{ij}(V)$ is compact and each image is open, so there are finitely many orbits.

**4.3 Densities.** Let $(a,b,c,e)$ be distributed by Haar measure on $\mathbf Z_\ell^4$. Let $\rho_{ij}$ be the probability that $\Delta\in\mathbf Z_\ell^\times$, and let $\alpha_{ij}$ be the proportion, for the additive measure, of $\mathrm{End}(L_{ij})$ formed by elements with unit determinant. In the coordinates of Lemma 3.3, $dH=\ell^{2i+j}\,da\,db\,dc\,de$, and $|\det H|^{-2}=\ell^{-2(i+j)}$ on $X_{ij}$. By Lemma 3.2, $\mathrm{vol}_{dg}(K_{ij})=\alpha_{ij}\ell^{-i-3j}$.

Put $h_1=1-\ell^{-1}$, $v=1-\ell^{-2}$ and $z=1-x\ell^{-1}$.

**Lemma 4.1.**

| type | $\rho_{ij}$ | $\alpha_{ij}$ |
|---|---|---|
| $i=j=0$ | $h_1(1-x\ell^{-2})$ | $\rho_{00}\,v\,z$ |
| $0<i=j$ | $h_1$ | $h_1v$ |
| $i<j$ | $h_1^2$ | $h_1^2z$ if $i=0$, $h_1^2$ if $i>0$ |

*Proof.* Reduce modulo $\ell$. The number of $(a,b)\in\mathbf F_\ell^2$ with $ab=r$ is $\ell-1+\ell[r=0]$. For $i=j=0$, $w$ runs over $\mathcal O/\ell\mathcal O$, and the number of residues of norm $0$ is $2\ell-1$, $1$, $\ell$ in the split, inert and ramified cases, that is, $\ell+x(\ell-1)$. Hence the number of $(a,b,w)$ with $\Delta\equiv0$ is $\ell^2(\ell-1)+\ell(\ell+x(\ell-1))=\ell^3+x\ell(\ell-1)$, and $\rho_{00}=1-\ell^{-1}-x(\ell-1)\ell^{-3}=h_1(1-x\ell^{-2})$. For $0<i=j$, $N(w)\equiv c^2$, and the number of $(a,b,c)$ with $ab=c^2$ is $(2\ell-1)+(\ell-1)^2=\ell^2$, so $\rho=h_1$. For $i<j$, $\Delta\equiv ab$ and $\rho=h_1^2$.

For $\alpha$: if $i=j=0$ the endomorphism ring is $M_2(\mathcal O)$ and $\alpha_{00}=|\mathrm{GL}_2(\mathcal O/\ell)|/|M_2(\mathcal O/\ell)|$, with $\mathcal O/\ell$ equal to $\mathbf F_\ell^2$, $\mathbf F_{\ell^2}$ or $\mathbf F_\ell[\epsilon]/(\epsilon^2)$. This equals $(h_1v)^2$, $(1-\ell^{-2})(1-\ell^{-4})$ or $h_1v$, which is $\rho_{00}vz$ in each case. If $0<i=j$, every entry is congruent modulo $\ell\mathcal O$ to an element of $\mathbf Z_\ell$, so the determinant is a unit exactly when the reduction lies in $\mathrm{GL}_2(\mathbf F_\ell)$; this gives $h_1v$. If $i<j$, then $g_{21}\in\ell\mathcal O$, so the determinant is a unit exactly when $g_{11}$ and $g_{22}$ are units. The proportion of units is $h_1$ in $R_m$ for $m\ge1$ and $|(\mathcal O/\ell)^\times|/\ell^2=h_1\,z$ in $R_0=\mathcal O$. $\square$

**4.4 Local signs.** If $\ell$ is not split, a hermitian plane $V$ over the field $K$ is determined up to isometry by $\det V\in\mathbf Q_\ell^\times/N(K^\times)$ [Jac62]. Let $\eta$ be the norm residue character of $K/\mathbf Q_\ell$ and put $\epsilon(V)=\eta(-\det V)$. A diagonal plane $\langle\alpha,\beta\rangle$ is isotropic if and only if $-\beta/\alpha$ is a norm, that is, if and only if $\epsilon=+1$. Write $V_\pm$ for the two planes. If $\ell$ splits, there is one plane, and we put $\epsilon=+1$.

In the inert case, $N(\mathcal O^\times)=\mathbf Z_\ell^\times$: the norm $\mathbf F_{\ell^2}^\times\to\mathbf F_\ell^\times$ is onto, and a congruence $N(y)\equiv u\pmod{\ell^{r+1}}$ is lifted through $N(1+\ell^ry')\equiv1+\ell^r\mathrm{Tr}(y')$ and the surjectivity of the trace. Norms have even valuation, so $\eta(\ell)=-1$. In the odd ramified case, $N(\mathcal O^\times)=(\mathbf Z_\ell^\times)^2$: residues of norms are squares, because conjugation is trivial on the residue field, and squares of units lift by Hensel's lemma.

**Lemma 4.2 (odd ramified and unramified signs).** For $\ell$ odd ramified, $\eta(u)=\left(\frac{u}{\ell}\right)$ for $u\in\mathbf Z_\ell^\times$. For $\ell$ inert, $\eta(u\ell^m)=(-1)^m$.

**Lemma 4.3 (dyadic unit norm groups).** The ramified quadratic extensions of $\mathbf Q_2$ are $K=\mathbf Q_2(\omega)$, $\omega^2=-n$, for $n\in\{1,5,2,10,6,14\}$. Then $\mathcal O=\mathbf Z_2[\omega]$, $d=2$ for odd $n$ and $d=3$ for even $n$, and $N(\mathcal O^\times)$ is the set of units whose residue modulo 8 lies in

```math
\{1,5\}\ (n=1,5),\qquad\{1,3\}\ (n=2,10),\qquad\{1,7\}\ (n=6,14).
```

In particular $5$ is a norm when $d=2$ and a non-norm in both families with $d=3$; $3$ is a non-norm when $d=2$; and $N(\mathcal O^\times)=1+4\mathbf Z_2$ when $d=2$.

*Proof.* An odd 2-adic integer is a square if and only if it is $1$ modulo $8$: if $y^2\equiv u\pmod{2^r}$ with $r\ge3$, then $(y+2^{r-1}y')^2\equiv y^2+2^ry'\pmod{2^{r+1}}$. Hence $\mathbf Q_2^\times/(\mathbf Q_2^\times)^2$ has the eight classes of $1,3,5,7,2,6,10,14$. The class of $5$ gives the unramified extension (the polynomial $X^2-X-1$ of discriminant 5 is irreducible modulo 2), and the classes of $-n$ for the six listed $n$ are the remaining six. For even $n$ the polynomial $X^2+n$ is Eisenstein; for odd $n$ the element $1+\omega$ is a root of the Eisenstein polynomial $X^2-2X+1+n$. So $\mathcal O=\mathbf Z_2[\omega]$ and $d=v_2(-4n)$. Now $N(x_0+y_0\omega)=x_0^2+ny_0^2$. For odd $n$ this is odd exactly when $x_0$, $y_0$ have different parity, and the values modulo 8 are $1+4n(y_0/2)^2$ or $x_0^2+n$, which lie in $\{1,5\}$; both occur, at $(1,0)$ and $(1,2)$. For even $n$ the norm is odd exactly when $x_0$ is odd, and it is $1$ or $1+n$ modulo $8$ according as $y_0$ is even or odd; both occur, at $(1,0)$ and $(1,1)$. Since $N(\mathcal O^\times)$ is a group containing $1+8\mathbf Z_2$, it is the full preimage of these residues. $\square$

**Lemma 4.4 (conditional mean of the sign).** Fix the type $(i,j)$ and a non-split $\ell$, and let $(a,b,c,e)$ be Haar-distributed on $\mathbf Z_\ell^4$ conditioned on $\Delta\in\mathbf Z_\ell^\times$. The plane with Gram matrix $H$ has sign $\epsilon=\eta(-\det H)$, and

```math
\bar\epsilon_{ij}:=\mathbf E[\epsilon]=x^{j-i}\,\ell^{-d}\qquad(0^0=1).
```

In the split case $\epsilon=1$ and the formula holds with $x=1$, $d=0$.

*Proof.* We have $-\det H=-\ell^{-i-j}\Delta$. If $\ell$ is inert, $\eta$ is trivial on units and $\epsilon=(-1)^{i+j}=x^{j-i}$. Let $\ell$ be ramified.

If $i<j$, then $\Delta=ab-\ell^{j-i}N(w)$ is a unit only if $a$ is a unit; for fixed $a\in\mathbf Z_\ell^\times$, $c$ and $e$, the map $b\mapsto\Delta$ is an affine bijection of $\mathbf Z_\ell$ preserving Haar measure. Conditioned on being a unit, $\Delta$ is therefore uniform on $\mathbf Z_\ell^\times$, and the mean of $\eta(-\Delta)$ is $0$ because $\eta$ is non-trivial on units. Multiplying by the constant $\eta(\ell^{-i-j})$ keeps the mean $0=x^{j-i}\ell^{-d}$.

If $i=j$, then $\ell^{-2i}=N(\ell^{-i})$ and $\epsilon=\eta(-\Delta)$ with $\Delta=ab-N(w)$, $w=c+\ell^ie\omega$. Fix $a$ and $w$ and let $m=v_\ell(a)\in\{0,1,\dots,\infty\}$.

- If $m=0$, then $b\mapsto\Delta$ is again an affine bijection, and the conditional mean is $0$.
- If $m\ge1$, then $\Delta$ is a unit if and only if $w\in\mathcal O^\times$, and $-\Delta=N(w)\,(1-ab/N(w))$ is uniformly distributed on the coset $N(w)(1+\ell^m\mathbf Z_\ell)$. Thus $\epsilon=\eta(1-ab/N(w))$.
  - If $1\le m<d$, which happens only for $\ell=2$ with $(d,m)=(2,1)$ or $d=3$, $m\in\{1,2\}$, multiplication by a non-norm unit in $1+2^m\mathbf Z_2$ preserves the coset and its measure and reverses $\eta$. Such units are $3$ for $d=2$ and $5$ for $d=3$, by Lemma 4.3. The mean is $0$.
  - If $m\ge d$, then $1+\ell^m\mathbf Z_\ell\subset1+\ell^d\mathbf Z_\ell\subset N(\mathcal O^\times)$ (for odd $\ell$ by Lemma 4.2; for $\ell=2$ by Lemma 4.3), so $\epsilon=+1$.

The event $\{m\ge d,\ w\in\mathcal O^\times\}$ has probability $\ell^{-d}(1-\ell^{-1})$, and $\rho_{ii}=h_1$ in the ramified case, including $i=0$. Hence $\bar\epsilon_{ii}=\ell^{-d}$. $\square$

**Proposition 4.5 (local factor).** Put $A=\ell^{d+2k}s_1(\ell^k)$ and $B=s_3(\ell^k)$, where $s_r(\ell^k)$ is computed with $x=\chi(\ell)$. Then

```math
F(V_\epsilon)=\frac{\ell^{-d}}{vz}\cdot\frac{A+\epsilon B}{2}.
```

In the split case $A=B=\ell^{3k}$; for unramified $\ell$ and $k=0$, $A=B=1$, so $F(V_-)=0$ in both cases.

*Proof.* By (4.1), Lemma 3.2 and Section 4.3,

```math
F(V_\epsilon)=\sum_{0\le i\le j\le k}\ell^{i+2j}\,\frac{\rho_{ij}}{\alpha_{ij}}\cdot\frac{1+\epsilon\bar\epsilon_{ij}}{2},
```

because $\mathrm{vol}_{dY}(X_{ij}(V_\epsilon))=\ell^{2i+j}\ell^{-2(i+j)}\rho_{ij}(1+\epsilon\bar\epsilon_{ij})/2$. Section 5 evaluates the sum. $\square$

We normalize by $L_\ell=(1-x\ell^{-1})^{-1}=z^{-1}$ and set

```math
\lambda'_\epsilon(\ell)=\frac{A+\epsilon B}{2},\qquad \frac{F(V_\epsilon)}{L_\ell}=(1-\ell^{-2})^{-1}\,\ell^{-d}\,\lambda'_\epsilon(\ell).\tag{4.2}
```

At every $\ell\nmid D_0f$ we have $\lambda'_+=1$ and $\lambda'_-=0$. For $k\ge1$ the computation sums the local masses over all types $0\le i\le j\le k$. The signed part of this sum gives $s_3(\ell^k)$, including at ramified dyadic places.

## 5. Column sums: proof of Proposition 4.5

Put $W_{ij}=vz\,\ell^{i+2j}\rho_{ij}/\alpha_{ij}$. Lemma 4.1 gives

```math
W_{00}=1,\qquad W_{0j}=v\ell^{2j}\ (j>0),\qquad W_{ij}=vz\,\ell^{i+2j}\ (0<i<j),\qquad W_{jj}=z\ell^{3j}\ (j>0),
```

and $F(V_\epsilon)=\frac{\ell^{-d}}{vz}\cdot\frac{\ell^d\sum W_{ij}+\epsilon\sum W_{ij}x^{j-i}}{2}$, the sums running over $0\le i\le j\le k$. It remains to show

```math
\sum_{0\le i\le j\le k}W_{ij}=\ell^{2k}s_1(\ell^k),\qquad\sum_{0\le i\le j\le k}W_{ij}\,x^{j-i}=s_3(\ell^k).
```

From the definition, $1+z\sum_{i=1}^m\ell^i=s_1(\ell^m)$, hence $s_1(\ell^j)=s_1(\ell^{j-1})+z\ell^j$. For $j\ge1$ the $j$-th column sum is

```math
\sum_{i=0}^jW_{ij}=\ell^{2j}\Bigl(v\bigl(1+z\sum_{i=1}^{j-1}\ell^i\bigr)+z\ell^j\Bigr)=\ell^{2j}\bigl(v\,s_1(\ell^{j-1})+z\ell^j\bigr)=\ell^{2j}s_1(\ell^j)-\ell^{2j-2}s_1(\ell^{j-1}),
```

and the sum over $j$ telescopes to $\ell^{2k}s_1(\ell^k)$, starting from $W_{00}=1=s_1(1)$.

For the weighted sum use $z\ell^i=\ell^i-x\ell^{i-1}$. For $j\ge1$,

```math
vz\sum_{i=1}^{j-1}\ell^ix^{j-i}=v\sum_{i=1}^{j-1}\bigl(\ell^ix^{j-i}-\ell^{i-1}x^{j-i+1}\bigr)=v\bigl(\ell^{j-1}x-x^j\bigr),
```

so the weighted $j$-th column sum is

```math
\ell^{2j}\bigl(vx^j+v(\ell^{j-1}x-x^j)+z\ell^j\bigr)=\ell^{2j}\bigl(vx\ell^{j-1}+z\ell^j\bigr)=\ell^{3j}-x\ell^{3j-3}=s_3(\ell^j)-s_3(\ell^{j-1}).
```

Telescoping from $W_{00}=1=s_3(1)$ gives $s_3(\ell^k)$. Multiplying the first sum by $\ell^d$ gives $A$. $\square$

## 6. The dyadic anisotropic plane

This section gives an independent description of the dyadic factor $F(V_-)$ at $k=0$. It is not used in the proof of Theorem 1.2; it isolates two points where care is needed: the normalization of the diagonal entry (Lemma 6.1), and the fact that the prime ideal of the quaternion order is self-dual only for $d=3$ (Proposition 6.3).

Let $K=\mathbf Q_2(\omega)$, $\omega^2=-n$, be one of the six fields of Lemma 4.3, and $\varpi$ a uniformizer ($\varpi=\omega$ for even $n$, $\varpi=1+\omega$ for odd $n$), so that $v_2(N\varpi)=1$ and $v_2(N(y))=v_K(y)$. Let $V^-$ be the anisotropic hermitian plane.

**Lemma 6.1 (unit normalization).** $V^-$ has an orthogonal basis with Gram matrix $\mathrm{diag}(1,c)$, where $c\in\mathbf Z_2^\times$ and $-c\notin N(K^\times)$; one may take $c=1$ for $d=2$ and $c=-5$ for $d=3$. For any two such units the standard lattices $\mathcal O^2$ are isometric. The standard lattice $\mathcal O^2$ of $\mathrm{diag}(1,c_0)$ is self-dual if and only if $c_0\in\mathbf Z_2^\times$.

*Proof.* The quaternary quadratic form $y\mapsto h(y,y)$ on $V^-$ is anisotropic, hence represents every element of $\mathbf Q_2^\times$; choose $y_1$ with $h(y_1,y_1)=1$ and $y_2\perp y_1$, so that the Gram matrix is $\mathrm{diag}(1,c_0)$ and $-c_0\notin N(K^\times)$ by Section 4.4. Replacing $y_2$ by $\varpi^{-m}y_2$ with $m=v_2(c_0)$ gives $c=c_0N(\varpi)^{-m}\in\mathbf Z_2^\times$ in the same norm class. If $c,c'$ are two admissible units, then $c'/c\in N(K^\times)\cap\mathbf Z_2^\times=N(\mathcal O^\times)$, say $c'=cN(u)$, and the basis change $\mathrm{diag}(1,u)\in\mathrm{GL}_2(\mathcal O)$ carries one standard lattice to the other. By Lemma 4.3, $-1\equiv7$ is a non-norm for $d=2$, and $-(-5)=5$ is a non-norm for $d=3$. The dual of $\mathcal O^2$ for $\mathrm{diag}(1,c_0)$ is $\mathcal O\oplus c_0^{-1}\mathcal O$ by Lemma 2.1(c). $\square$

For example, at $n=1$ the plane $\mathrm{diag}(1,4)$ is isometric to $V^-$ ($-4$ is a non-norm), but its standard lattice is not self-dual; the normalization must be made before the standard lattice is used.

From now on $V^-=(K^2,\mathrm{diag}(1,c))$ with $c$ as in Lemma 6.1. Put $\mathrm q(y)=h(y,y)=N(y_1)+cN(y_2)$ and

```math
\Lambda=\{y\in V^-:\mathrm q(y)\in\mathbf Z_2\},\qquad P=\{y:\mathrm q(y)\in2\mathbf Z_2\}.
```

**Lemma 6.2.** $\mathcal O^2\subset\Lambda\subset\frac12\mathcal O^2$.

*Proof.* The first inclusion is clear. Let $y\in\Lambda$ and $m=\min(v_K(y_1),v_K(y_2))$. If $v_K(y_1)\ne v_K(y_2)$, then $v_2(\mathrm q(y))=m$, since $c$ is a unit. If they are equal, $\mathrm q(y)=N(y_2)(N(y_1/y_2)+c)$, and $v_2(N(y_1/y_2)+c)\ge3$ would make $-c$ congruent modulo 8 to a unit norm, hence a norm by Lemma 4.3. So $v_2(\mathrm q(y))\le m+2$ in all cases, and $\mathrm q(y)\in\mathbf Z_2$ forces $m\ge-2$, that is, $y\in\varpi^{-2}\mathcal O^2=\frac12\mathcal O^2$. $\square$

**Proposition 6.3 (the quaternion order).** Let $B'=K\oplus Kj$ with $j^2=-c$ and $jz=\bar zj$, and identify $V^-$ with $B'$ by $(y_1,y_2)\mapsto y_1+y_2j$. Then $\mathrm q$ is the reduced norm, $h(y,y')=\mathrm{pr}_K(y\bar y')$, $B'$ is a division algebra, $\nu=v_2\circ\mathrm q$ is a valuation, $\Lambda$ is the maximal order and $P=\varpi\Lambda=\Lambda\varpi$ its maximal ideal, with $P^r=\{\nu\ge r\}$, $P^2=2\Lambda$ and $\Lambda/P\cong\mathbf F_4$. For the form $E_h$,

```math
\Lambda^\#=P^{\,d-1}\quad\text{and}\quad(P^r)^\#=P^{\,d-1-r}\quad(r\in\mathbf Z).
```

Hence for $d=2$: $\Lambda^\#=P$ and $P^\#=\Lambda\ne P$; for $d=3$: $\Lambda^\#=2\Lambda$ and $P^\#=P$.

*Proof.* With $\bar y=\bar y_1-y_2j$ one computes $y\bar y'=y_1\bar y_1'+cy_2\bar y_2'+(y_2y_1'-y_1y_2')j$, which gives the formula for $h$, and $\mathrm q(y)=y\bar y$ is multiplicative. Since $\mathrm q$ is anisotropic, $B'$ is a division algebra. If $\nu(y)\ge\nu(y')$ and $y'\ne0$, then $z=y y'^{-1}$ has $\mathrm q(z)\in\mathbf Z_2$; $z$ lies in the commutative field $\mathbf Q_2(z)$ of degree at most 2, in which it has integral norm and is therefore integral, so $\mathrm{trd}(z)\in\mathbf Z_2$ and $\mathrm q(1+z)=1+\mathrm{trd}(z)+\mathrm q(z)\in\mathbf Z_2$. Thus $\nu(y+y')\ge\nu(y')$, and $\nu$ is a valuation. $\Lambda$ is a ring, it is bounded because $\mathrm q$ does not vanish on the compact set of primitive vectors of $\mathcal O^2$, and it contains every integral element, so it is the maximal order. Since $\nu(\varpi)=1$ and $\nu(2)=2$, we get $P^r=\varpi^r\Lambda=\{\nu\ge r\}$ and $P^2=2\Lambda$; then $[\Lambda:P]^2=[\Lambda:2\Lambda]=16$, and the residue ring is a division ring of order 4, hence $\mathbf F_4$.

Since $E_h(y,y')=\mathrm{Tr}_{K/\mathbf Q_2}(\theta\,\mathrm{pr}_K(y\bar y'))=\mathrm{trd}(\theta y\bar y')$, it suffices to show that the dual of $\Lambda$ for $(y,y')\mapsto\mathrm{trd}(yy')$ is $P^{-1}$. If $\nu(y)\ge-1$ and $y'\in\Lambda$, then $z=yy'$ has $\nu(z)\ge-1$. If $\nu(z)\ge0$ its trace is integral. If $\nu(z)=-1$, then $z$ is not central (central elements have even $\nu$), $\mathbf Q_2(z)$ is a quadratic field in which $N(z)$ has odd valuation, so it is ramified and $z$ has valuation $-1$ there; the inverse different of a ramified quadratic extension of $\mathbf Q_2$ contains the inverse of a uniformizer, so $\mathrm{trd}(z)\in\mathbf Z_2$. Conversely, let $\nu(y)\le-2$. Lift a generator of $\mathbf F_4^\times$ to $u\in\Lambda$; the reduced characteristic polynomial of $u$ reduces to $X^2+X+1$, so $\mathrm{trd}(u)$ is odd. Then $y'=y^{-1}u/2$ lies in $\Lambda$ and $\mathrm{trd}(yy')=\mathrm{trd}(u)/2\notin\mathbf Z_2$. The same argument shows that the dual of $P^r$ is $P^{-1-r}$. Finally $\nu(\theta)=-v_2(N(2\omega))=-d$, so $\Lambda^\#=\theta^{-1}P^{-1}=P^{d-1}$ and $(P^r)^\#=P^{d-1-r}$. $\square$

**Proposition 6.4 (self-dual lattices of $V^-$).** Every self-dual $\mathcal O$-lattice $M$ of $V^-$ satisfies $\Lambda^\#\subset M\subset\Lambda$, and therefore $2\mathcal O^2\subset M\subset\frac12\mathcal O^2$. For $d=2$ there are exactly 3 such lattices, all odd (each contains a vector $y$ with $\mathrm q(y)$ a unit). For $d=3$ there are exactly 7: six odd lattices and the even lattice $P$.

*Proof.* $h(M,M)\subset\mathcal O$ gives $\mathrm q(M)\subset\mathbf Z_2$, so $M\subset\Lambda$ and $M=M^\#\supset\Lambda^\#$. By Lemma 6.2, $M\subset\frac12\mathcal O^2$, and dually $M\supset2\mathcal O^2$. The form $E_h$ induces a non-degenerate alternating pairing on the finite module $\Lambda/\Lambda^\#$ with values in $\mathbf Q_2/\mathbf Z_2$, and $M$ is self-dual if and only if $M/\Lambda^\#$ is an $\mathcal O$-submodule equal to its own orthogonal, that is, isotropic of order $[\Lambda:\Lambda^\#]^{1/2}$.

If $d=2$, $\Lambda/P$ is a 2-dimensional $\mathbf F_2$-space on which $\mathcal O$ acts through $\mathcal O/\varpi=\mathbf F_2$. Its three lines are isotropic because the pairing is alternating. Each line contains an element of $\Lambda\setminus P$, whose norm is a unit.

If $d=3$, $\Lambda$ is free of rank 2 over the discrete valuation ring $\mathcal O$, and $\Lambda/2\Lambda\cong R^2$ with $R=\mathcal O/2\mathcal O=\mathbf F_2[\epsilon]/(\epsilon^2)$. The submodules of order 4 are the six free lines $Ry$ with $y\notin\epsilon R^2$ (there are $16-4=12$ such $y$, two per line) and $\epsilon R^2=P/2\Lambda$. The lines are isotropic because $E_h(y,\omega y)=\mathrm{Tr}(\theta\bar\omega)\,\mathrm q(y)=-\mathrm q(y)\in\mathbf Z_2$. The module $P/2\Lambda$ is isotropic because $E_h(\omega y,\omega y')=nE_h(y,y')$ with $n$ even and $2E_h(\Lambda,\Lambda)\subset\mathbf Z_2$, which holds since $\Lambda^\#=2\Lambda$. The six lines are odd and $P$ is even. $\square$

**Remark 6.5 (consistency with Proposition 4.5).** At $k=0$, Proposition 4.5 gives $F(V^-)=\frac23(1-2^{-d})$, that is, $1/2$ for $d=2$ and $7/12$ for $d=3$. Since $U(V^-)$ is compact, $|S_0(V^-)|=\mu(U(V^-))\,F(V^-)$, so Proposition 6.4 gives $\mu(U(V^-))=6$ and $12$. In $V^+$ the even self-dual lattices form one orbit: a primitive isotropic vector has a partner with $h=1$, and its length can be removed because $\mathrm{Tr}(\mathcal O)=2\mathbf Z_2$. The proportion of even Gram matrices of type $00$ with positive sign is $1/8$ for $d=2$ and $3/32$ for $d=3$. (Here $a,b$ are even and $w$ is a unit; for $d=3$ the sign is negative exactly when $a\equiv b\equiv2\pmod4$, because then $-\Delta/N(w)\equiv5\pmod8$.) Dividing $\alpha_{00}=3/8$ by these volumes gives the stabilizer volume of the hyperbolic even lattice: $3$ and $4$. For $d=3$ the even lattice $P$ is $U(V^-)$-stable, and the ratio $4/12=1/3$ of the two even local masses agrees with the factor $1+\epsilon/2$ of the even dyadic genus in [JZ, (5)]. For $d=2$ there is no even self-dual lattice in $V^-$, in agreement with [JZ, Theorem 2.3]. The ratios $\mu(U(V^-))/\mu_{\mathrm{hyp}}$ are $2$ and $3$.

## 7. Global assembly: proof of the formula for T

**7.1 The mass of one hermitian plane.** Let $V$ be a positive definite hermitian $K$-plane and $U=U(V)$. Fix a rational Gram matrix $H_*$ of $V$ and use the global basis $1,\omega$ of $\mathcal O$ at every place. The differential forms underlying the measures of Section 4.1, $(N\det g)^{-2}dg_0$ on $\mathrm{GL}_2$ and $(\det H)^{-2}dH$ on $\mathrm{Herm}_2$, are invariant top-degree forms defined over $\mathbf Q$. In characteristic 0 the orbit map $g\mapsto g^*H_*g$ is a submersion: the tangent map $X\mapsto X^*H_*+H_*X$ is onto, since $X=H_*^{-1}Z/2$ is a preimage of $Z$. The quotient of the two forms along the fibres is therefore an invariant top-degree form on $U$ defined over $\mathbf Q$, and at each finite place it induces the measure $\mu$ of Section 4.1. A change of $H_*$ multiplies this form by a rational constant, which disappears by the product formula.

By (Q3), the Tamagawa measure is $d\tau=L(1,\chi)^{-1}\,d\mu_\infty\prod_\ell L_\ell\,d\mu_\ell$ and $\mathrm{vol}_\tau(U(\mathbf Q)\backslash U(\mathbf A))=2$. At almost all $\ell$ one has $k=d=0$, $H_*$ is integral and unimodular, and the standard lattice is self-dual. Conversely, a family of local self-dual lattices that is standard at almost all places is the localization of a unique global lattice, namely the intersection of the local lattices, by the Chinese remainder theorem applied between $m\mathcal O^2$ and $m^{-1}\mathcal O^2$ for a suitable integer $m$. Stability and self-duality are local conditions. The isometry classes of self-dual $R_f$-lattices in $V$ therefore correspond to the double cosets $U(\mathbf Q)\backslash U(\mathbf A_f)/\prod_\ell K_\ell$ over all families of local orbits, where $K_\ell$ is the stabilizer of the local lattice. Each representative has a finite automorphism group, $U(\mathbf R)$ is compact, and summing over all families gives

```math
\mathrm{Mass}_f(V):=\sum_{[L]}\frac{1}{|U(L)|}=\frac{2L(1,\chi)}{\mu_\infty(U(\mathbf R))}\prod_\ell\frac{F(V_\ell)}{L_\ell}.\tag{7.1}
```

**7.2 The archimedean volume.** Transport by $g\mapsto rg$ with $H_*=r^*r$ preserves $dg$, so we may compute at $H_*=I$. In the coordinates of the basis $1,\omega$ the additive measure on $\mathbf C$ is $b_0=2/\sqrt{|D_0|}$ times Lebesgue measure. Integrate $\varphi(H)=e^{-\mathrm{tr}H}(\det H)^2$ in two ways. On $\mathrm{GL}_2(\mathbf C)$, with $dg=|\det g|^{-4}dg_0$, we get $\int e^{-\mathrm{tr}(g^*g)}dg_0=(b_0\pi)^4$. On the positive cone, with $dY=(\det H)^{-2}dH$, we get $\int_{a,b>0}e^{-a-b}\,b_0\pi ab\,da\,db=b_0\pi$, since the admissible off-diagonal entries form a disc of area $\pi ab$. Hence

```math
\mu_\infty(U(\mathbf R))=b_0^3\pi^3=8\pi^3|D_0|^{-3/2}.
```

**7.3 The constant.** By (4.2), $\prod_\ell F(V_\ell)/L_\ell=\zeta(2)\,|D_0|^{-1}\prod_\ell\lambda'_{\epsilon_\ell}(\ell)$, because $\prod_\ell\ell^{-d_\ell}=|D_0|^{-1}$. With (Q4),

```math
\frac{2L(1,\chi)\,\zeta(2)}{|D_0|\,\mu_\infty(U(\mathbf R))}=\frac{2\cdot\pi H_0|D_0|^{-1/2}\cdot\pi^2/6}{|D_0|\cdot8\pi^3|D_0|^{-3/2}}=\frac{H_0}{24},
```

so that

```math
\mathrm{Mass}_f(V)=\frac{H_0}{24}\prod_\ell\lambda'_{\epsilon_\ell(V)}(\ell).
```

**7.4 The sum over planes.** By (Q2), a positive definite hermitian $K$-plane is determined by its local signs $\epsilon_\ell$. Since $\prod_v\eta_v(-1)=1$, the product formula for $\det V$ is equivalent to $\prod_v\epsilon_v=1$. At the real place $\det V>0$, so $-\det V$ is not a norm from $\mathbf C$ and $\epsilon_\infty=-1$. Hence the positive definite planes correspond bijectively to the sign vectors $(\epsilon_\ell)$ with $\epsilon_\ell=+1$ for almost all $\ell$, $\epsilon_\ell=+1$ at split $\ell$, and $\prod_\ell\epsilon_\ell=-1$. By Corollary 2.2, $T=\sum_V\mathrm{Mass}_f(V)$. Only the primes $\ell\mid D_0f$ matter, since elsewhere $\lambda'_-=0$ and $\lambda'_+=1$; at split primes dividing $f$ also $\lambda'_-=0$. Therefore

```math
\begin{aligned}\sum_{\prod\epsilon_\ell=-1}\ \prod_{\ell\mid D_0f}\lambda'_{\epsilon_\ell}(\ell)&=\frac12\Bigl(\prod_\ell(\lambda'_++\lambda'_-)-\prod_\ell(\lambda'_+-\lambda'_-)\Bigr)\\&=\frac12\Bigl(\prod_\ell A_\ell-\prod_\ell B_\ell\Bigr)=\frac12\bigl(|D_0|f^2s_1(f)-s_3(f)\bigr),\end{aligned}
```

and $T=\frac{H_0}{48}(|D|s_1(f)-s_3(f))$. $\square$

Thus the local signed terms from Proposition 4.5 at the non-maximal places $k\ge1$ combine to give $s_3(f)$ in the global formula.

## 8. Products of elliptic curves and Jacobians: proof of the formula for J

**8.1 Elliptic curves (Proposition 1.4).** By the rank-1 case of Section 2, elliptic curves over $\mathbf F_q$ with trace $t$ correspond to $R_f$-lattices $L\subset K$ up to multiplication by $K^\times$. The proof of Lemma 3.1 in rank 1 shows that every such lattice is locally principal over its multiplier ring $R_g$, $g\mid f$. Hence the classes are $\bigsqcup_{g\mid f}\mathrm{Pic}(R_g)$, with automorphism groups $R_g^\times$; every automorphism preserves the canonical principal polarization. The ideal classes of $R_g$ form $K^\times\backslash\mathbf A_{K,f}^\times/\widehat R_g^\times$, and comparing with $\mathcal O$ gives the classical formula

```math
\frac{h(R_g)}{|R_g^\times|}=\frac{h}{w}\prod_{\ell^i\parallel g}\ell^i\bigl(1-\chi(\ell)\ell^{-1}\bigr),
```

because the local index $[\mathcal O_\ell^\times:R_{g,\ell}^\times]$ is $\ell^i(1-\chi(\ell)\ell^{-1})$ (Lemma 4.1 in rank 1) [Cox89, Theorem 7.24]. Summing over $g\mid f$ gives $\frac hw\prod_\ell\bigl(1+(1-x\ell^{-1})\sum_{i=1}^k\ell^i\bigr)=\frac hw s_1(f)=\frac{H_0}{2}s_1(f)$.

For comparison, in dimension one the stratum count in [How22, Corollary 1.2] is $h(R_g)$. In the proof of [How22, Theorem 6.1, p. 696], Howe's $F$ is our $f$ and his divisor $f$ is our $g$. For $D_0\notin\{-3,-4\}$, summing his published equation (6.1) gives the unweighted product $\sum_{g\mid f}h(R_g)=h(D_0)s_1(f)$. Each unit group then has order 2, so $M_E$ is half this sum. For $D_0=-3$ and $-4$, the orders of the unit groups at $g=1$ are 6 and 4 respectively, while for $g>1$ they are 2. Dividing each stratum by its own unit group order gives the formula above in both exceptional cases.

**8.2 Decomposable surfaces.** By (Q5), a principally polarized abelian surface over $\mathbf F_q$ is a Jacobian, a product $E_1\times E_2$ with the product polarization, or the restriction of scalars of an elliptic curve over $\mathbf F_{q^2}$ with Frobenius exchanging the two geometric factors. In the last case the matrix of Frobenius on a Tate module is block-antidiagonal, so its trace is $0$; in our class the trace is $2t\neq0$. In a product, the elliptic curves $F\subset A$ with $F\cdot\Theta=1$ are exactly $E_1\times0$ and $0\times E_2$. Indeed, $F\cdot\Theta$ is the sum of the degrees of the two projections of $F$, so one projection is constant and the other has degree 1. Hence $\mathrm{Aut}(A,\Theta)$ permutes the two factors. Each factor is defined over $\mathbf F_q$ and has Weil polynomial $X^2-tX+q$, which is irreducible. Write $\lambda_i$ for the canonical polarizations and take all automorphisms over $\mathbf F_q$. The group $\mathrm{Aut}_{\mathbf F_q}(E_1\times E_2,\lambda_1\times\lambda_2)$ is $\mathrm{Aut}(E_1)\times\mathrm{Aut}(E_2)$ if $E_1\not\cong E_2$. For $E_1=E_2=E$ it is $(\mathrm{Aut}E)^2\rtimes C_2$, with $C_2$ interchanging the factors. Summing over unordered pairs gives

```math
\sum_{\{E_1,E_2\}}\frac{1}{|\mathrm{Aut}_{\mathbf F_q}(E_1\times E_2,\lambda_1\times\lambda_2)|}=\frac12\Bigl(\frac{H_0s_1(f)}{2}\Bigr)^2=\frac{H_0^2s_1(f)^2}{8}.
```

**8.3 Jacobians.** For a smooth genus-2 curve the hyperelliptic involution induces $-1$ on the Jacobian. Hence $\mathrm{Aut}(C)\to\mathrm{Aut}(\mathrm{Jac}\,C,\theta)$ is an isomorphism, and the remaining principally polarized surfaces are Jacobians of curves over $\mathbf F_q$, one curve for each surface [How95, Section 13]. Subtracting 8.2 from Theorem 1.2 for $T$ gives the formula for $J$. $\square$

## 9. Finite verification

The script `verify.py` uses only the Python standard library, integers and pairs of integers. A pass ends with the line `FloatOps=0 BAD=0 EXIT=0`. With `--force-fail` it runs 24 planted faults; each must be rejected, and the run then ends with `EXIT=1`. The script ignores Git metadata and checks the SHA-256 of each non-Git file listed in `SHA256SUMS.txt`. The checks are listed below; the counts refer to the present version (39,882 checks in total).

| group | content | checks |
|---|---|---|
| meta | file list and SHA-256 sums, line endings, table headers, the identifier set S01-S21, canonical order of the local table, input ranges ($p\nmid t$, $t^2<4q$, fundamental $D_0$, $D_0f^2=t^2-4q$) | 275 |
| closed | Theorem 1.2 at the 21 fixed samples, by cross-multiplication | 42 |
| local | Proposition 4.5: type-by-type sums against $(A\pm B)/2$ for $\ell\le13$, $k\le6$ and all splitting types (266 parameter cells), and the 156 rows of the local table | 644 |
| lemma | residue counts for Lemmas 4.1-4.4 in 16 local models ($\ell=2,3,5$), dyadic counts modulo 8 | 302 |
| pfaff | Lemma 3.3 on a rational grid: alternation, $\mathrm{Pf}=\Delta$, $\det=\mathrm{Pf}^2$, recovery of $(a,b,c,e)$, and the integrality criterion, for 7,680 Gram matrices; the counterexample of Remark 3.4 | 38,405 |
| dyadic | Lemma 4.3 tables, Lemma 6.1, Proposition 6.3 and Proposition 6.4 inside $\frac12\mathcal O^2/2\mathcal O^2$, and the volumes of Remark 6.5 | 77 |
| global | the constant $H_0/24$ as a monomial in $\pi$, $\lvert D_0\rvert^{1/2}$ and $H_0$; the signed sum of Section 7.4 at the 21 samples | 43 |
| census | all elliptic curves $y^2=x^3+a_2x^2+a_4x+a_6$ and all genus-2 curves $y^2=f(x)$ over $\mathbf F_3,\mathbf F_5,\mathbf F_7$: measured $M_E,J$ and reconstructed $T$ for all 22 ordinary classes $(X^2-tX+q)^2$ | 94 |

**The census.** For $q$ odd every genus-2 curve is $y^2=F(x,z)$ with $F$ a squarefree binary sextic form, and $\sum_C1/|\mathrm{Aut}\,C|=|\mathcal S|/|\mathrm{GL}_2(\mathbf F_q)|$ for any $\mathrm{GL}_2(\mathbf F_q)\times\mathbf F_q^\times$-stable set $\mathcal S$ of such forms, because the subgroup $\{(\lambda I,\lambda^3)\}$ acts trivially. The script counts the forms with $F(1,0)\neq0$ and uses the identity $|\mathcal S|=(q+1)\sum_{F\in\mathcal S,\,F(1,0)\ne0}(q+1-r(F))^{-1}$, where $r(F)$ is the number of rational roots. The identity follows by counting pairs $(F,P)$ with $P\in\mathbf P^1(\mathbf F_q)$ and $F(P)\ne0$. In an ordinary class $r(F)\le q$, since $r(F)=q+1$ forces trace $0$. Forms are further reduced to monic ones with vanishing $x^5$-coefficient when $p\nmid6$, using translations and scalars; the quadratic twist is counted directly. The total number of squarefree monic sextics, $q^6-q^5$, is also checked. Elliptic curves are counted as $\#\{(a_2,a_4,a_6)\}/(q(q-1))$. The point counts over $\mathbf F_q$ and $\mathbf F_{q^2}$ determine the Weil polynomial. The results are in Appendix B; all 22 classes agree with Theorem 1.2 and Proposition 1.4, including $f=2$ ($D=-16$ at $q=5$, $D=-12$ at $q=7$) and $f=3$ ($D=-27$ at $q=7$). The curve counts give $M_E$ and $J$ directly. The script reconstructs $T=J+M_E^2/2$ using Section 8.2.

**Range of the checks.** Independent pure-integer verification reproduces the closed formulas at all listed parameters and the finite local lemmas at all listed residue rings. The 22 classes test the combined effect of the global constant $H_0/24$ and the signs of Section 7.4. Theorem 1.2 is proved for all parameters in Sections 2 to 8 from the inputs (Q1)-(Q6).

## 10. Prior work and attribution

**10.1 Attribution.** Theorem and equation numbers for [GY00] and [JZ] follow the authors' manuscript and arXiv version 2, respectively.

- The lattice correspondence of Section 2 and Corollary 2.2 is [KNRR22, Corollary 3.6] (see also Lemmas 2.12 and 2.19, Proposition 2.13 and Algorithm 2 there); the relation $fM^\#\subset L\subset M$ for $M=\mathcal OL$ and the treatment of non-maximal orders through sublattices are theirs. The dyadic unit norm groups of Lemma 4.3 agree with [KNRR22, Lemma 2.19].
- For $f=1$, the genus masses and partial masses of unimodular hermitian lattices over the maximal order, including the dyadic odd and even genera, are in [JZ, Proposition 2.1, Corollary 2.2, Theorems 2.3 and 4.1, (4)-(6), Proposition 4.2], which rests on [GY00]. Combined with the correspondence of [KNRR22] and the local signs of Section 4.4, these results give Corollary 1.3 for $T$. In [JZ, v2, (5)] the norm-residue symbol subscript in the row for odd primes is printed as 2. Here each place $\ell$ is computed directly in Lemma 4.4, and the odd ramified unimodular factor $1+\epsilon/\ell$ follows from the orthogonal group orders in [GY00, (6.3.9), (7.3)].

  To see the sum explicitly, let $r$ count the ramified finite primes and put $d_\ell=v_\ell(D_0)$. The full genus mass in the proof of [JZ, Proposition 4.2] has common factor $2^{1-r}|D_0|H_0/48$ in rank two. At ramified 2 the odd genus contributes $3/4$. For $d_2=2$ the even contribution is $1/2$ for positive sign and zero otherwise. For $d_2=3$ it is $(1+\epsilon_2/2)/4$. Thus the combined local factor at every ramified prime is $1+\epsilon_\ell/\ell^{d_\ell}$. By Section 7.4 the sign sum is

```math
\sum_{\prod\epsilon_\ell=-1}\prod_{\ell\mid D_0}(1+\epsilon_\ell/\ell^{d_\ell})=2^{r-1}(1-|D_0|^{-1}).
```

  This gives $T$ in Corollary 1.3. Subtracting $H_0^2/8$ gives $J$.
- The local densities of Gan and Yu [GY00] concern lattices that are locally free over maximal orders; their list of dyadic cases (9.3) does not contain the ramified quadratic extensions, which are treated by Cho [Cho16, Theorem 5.2; Cho18]. The Tamagawa number $\tau=2$ is [GY00, (10.9)].
- Narbonne's thesis [Nar22, Section 1.2, pp. 56-63] gives the masses $1/8+1/8$ and $1/4+1/12$ of the two genera at $D=-15$ and the genus masses at $D=-56$; their sums agree with Corollary 1.3 ($T=7/12$ at $(q,t)=(4,1)$ and $T=55/12$ at $(23,6)$).
- The supersingular analogue is [IKO86, Theorems 2.10 and 2.15, (3.1)-(3.3), Proposition 3.1]. Their group $RA(C)$ is the automorphism group modulo the hyperelliptic involution, so the normalization differs from Definition 1.1 by a factor 2. The structure "surface mass minus half the square of the elliptic mass" is the same as in the present Section 8.
- Achter and Howe [AH17, Proposition 3.2 and Section 7] bound the number $X_q$ of ordinary split isotypic principally polarized surfaces up to isomorphism, summed over traces at fixed $q$. Here $T(q,t)$ weights one such class at a fixed elliptic trace $t$ by reciprocal automorphism orders. The simple ordinary strata of [How22, Theorem 1.1 and Corollary 1.2] have CM fields as rational endomorphism algebras. Proposition 2.3 there concerns maximal orders in those fields. Even for $f=1$ the square class has algebra $M_2(K)$.
- Hashimoto and Koseki [HK89b] compute class numbers of binary unimodular hermitian lattices over maximal orders; see also [HK89a]. Elstrodt, Grunewald and Mennicke [EGM87, (3.17), (3.18), (4.1)] give the mass of free binary hermitian forms over the maximal order.
- Class numbers of binary quaternion hermitian forms, which enter on the supersingular side, are the subject of Hashimoto and Ibukiyama [HI80, HI82], as cited in [IKO86].
- Over algebraically closed fields, Hayashida [Hay68] counted principal polarizations and genus-2 curves on $E\times E$ for $E$ with complex multiplication by a maximal order, and Kani [Kan26, Theorems 7 and 46] gives the number of genus-2 curves on a product surface $E\times E'$ with complex multiplication by arbitrary orders, in a compact form when the discriminant of the degree form is odd (Theorem 7). These count curves on one geometric surface without automorphism weights; Theorem 1.2 sums over all $\mathbf F_q$-isomorphism classes in an isogeny class with weights $1/|\mathrm{Aut}|$. Howe, Nart and Ritzenthaler [HNR09, Theorem 2.3] show that the class contains a Jacobian if and only if $t^2-4q\notin\{-3,-4,-7\}$. Since every curve has positive weight, their existence theorem already determines the three cases $J=0$.

**10.2 Preprints of 2026.** Three preprints of 2026, in the versions available on 2026-12-26, treat neighbouring questions.

- He, Li, Shi, Yang and Zhu [HLSYZ26] extend the functional equation of the local density polynomials $\mathrm{Den}(M,L,X)$ from self-dual to vertex lattices, in the orthogonal and in the hermitian case. They work with lattices over the maximal order $\mathcal O_E$ of $E$ split, inert or ramified, and the main theorem is stated for odd residue characteristic [HLSYZ26, Theorem 1.3.1]. Their densities are representation densities of $\mathcal O_E$-lattices. Section 4 of this paper treats lattices over the non-maximal orders $R_k=\mathbf Z_\ell+\ell^k\mathcal O$ through the sum over the types $(i,j)$, for every $\ell$ including $\ell=2$. For a self-dual $\mathcal O_E$-lattice their normalizing factor $\mathrm{Den}(M_0,M_0,X)$ is a classical self-representation density, the kind of quantity behind the case $k=0$ of Proposition 4.5.
- Lin, Xue and Yu [LXY26] study polarized superspecial abelian varieties over $\mathbf F_p$ with $\pi^2=-p$ and $\ker\lambda=\ker\pi$ through $\sqrt{-p}$-modular hermitian lattices over $\mathbf Z[\sqrt{-p}]$, which is a non-maximal (Bass) order when $p\equiv3\pmod4$. Building on lattice descriptions of Jordan et al. and of Ibukiyama, Karemaker and Yu, they determine when the set is non-empty and classify its genera. Their classes are supersingular ($t=0$) and their polarizations are not principal, whereas Theorem 1.2 concerns ordinary classes ($p\nmid t$) and principal polarizations. The common method is the use of hermitian lattices over a non-maximal imaginary quadratic order.
- Lin and Xue [LX26] prove a spinor type number formula for totally definite quaternion orders. It concerns quaternion orders and type numbers on the superspecial side.

## References

- [AAGG23] J. D. Achter, S. A. Altuğ, L. Garcia and J. Gordon (with an appendix by W.-W. Li and T. Rüd), Counting abelian varieties over finite fields via Frobenius densities, Algebra Number Theory 17 (2023), no. 7, 1239–1280. [doi:10.2140/ant.2023.17.1239](https://doi.org/10.2140/ant.2023.17.1239), [arXiv:1905.11603](https://arxiv.org/abs/1905.11603).
- [AH17] J. Achter and E. W. Howe, Split abelian surfaces over finite fields and reductions of genus-2 curves, Algebra Number Theory 11 (2017), 39-76; arXiv:1510.00481.
- [Cho16] S. Cho, Group schemes and local densities of ramified hermitian lattices in residue characteristic 2, Part I, Algebra Number Theory 10 (2016), 451-532; arXiv:1210.7894.
- [Cho18] S. Cho, Group schemes and local densities of ramified hermitian lattices in residue characteristic 2, Part II, Forum Math. 30 (2018), 1487-1520; arXiv:1806.00726.
- [Cox89] D. A. Cox, Primes of the form $x^2+ny^2$, Wiley, 1989.
- [Del69] P. Deligne, Variétés abéliennes ordinaires sur un corps fini, Invent. Math. 8 (1969), 238-243.
- [EGM87] J. Elstrodt, F. Grunewald and J. Mennicke, Zeta-functions of binary Hermitian forms and special values of Eisenstein series on three-dimensional hyperbolic space, Math. Ann. 277 (1987), 655-708.
- [GGR05] J. González, J. Guàrdia and V. Rotger, Abelian surfaces of $\mathrm{GL}_2$-type as Jacobians of curves, Acta Arith. 116 (2005), 263–287.
- [Gro21] B. H. Gross, Incoherent definite spaces and Shimura varieties, in: Relative Trace Formulas, Simons Symposia, Springer, 2021 (preprint version).
- [GY00] W. T. Gan and J.-K. Yu, Group schemes and local densities, Duke Math. J. 105 (2000), 497-524.
- [Hay68] T. Hayashida, A class number associated with the product of an elliptic curve with itself, J. Math. Soc. Japan 20 (1968), 26-43.
- [HI80] K. Hashimoto and T. Ibukiyama, On class numbers of positive definite binary quaternion hermitian forms, J. Fac. Sci. Univ. Tokyo Sect. IA Math. 27 (1980), 549-601.
- [HI82] K. Hashimoto and T. Ibukiyama, On class numbers of positive definite binary quaternion hermitian forms II, J. Fac. Sci. Univ. Tokyo Sect. IA Math. 28 (1982), 695-699.
- [HK89a] K. Hashimoto and H. Koseki, Class numbers of definite unimodular hermitian forms over the rings of imaginary quadratic fields, Tohoku Math. J. 41 (1989), 1-30.
- [HK89b] K. Hashimoto and H. Koseki, Class numbers of positive definite binary and ternary unimodular hermitian forms, Tohoku Math. J. 41 (1989), 171-216.
- [HLSYZ26] Q. He, C. Li, Y. Shi, T. Yang and B. Zhu, Functional equations for local density polynomials, intertwining operators and local gamma factors, arXiv:2612.15718v1 (2026).
- [HNR09] E. W. Howe, E. Nart and C. Ritzenthaler, Jacobians in isogeny classes of abelian surfaces over finite fields, Ann. Inst. Fourier 59 (2009), 239-289; arXiv:math/0607515.
- [How95] E. W. Howe, Principally polarized ordinary abelian varieties over finite fields, Trans. Amer. Math. Soc. 347 (1995), 2361-2401.
- [How22] E. W. Howe, Variations in the distribution of principally polarized abelian varieties among isogeny classes, Annales Henri Lebesgue 5 (2022), 677–702. [doi:10.5802/ahl.133](https://doi.org/10.5802/ahl.133), [arXiv:2005.14365](https://arxiv.org/abs/2005.14365).
- [IKO86] T. Ibukiyama, T. Katsura and F. Oort, Supersingular curves of genus two and class numbers, Compositio Math. 57 (1986), 127-152.
- [Jac62] R. Jacobowitz, Hermitian forms over local fields, Amer. J. Math. 84 (1962), 441-465.
- [JZ] M. Jürgens and M. C. Zimmermann, Steinitz classes and partial genera of unimodular lattices over imaginary-quadratic fields, arXiv:1512.03297v2; published in J. Number Theory (2017), doi:10.1016/j.jnt.2017.01.004.
- [Kan26] E. Kani, Curves of genus 2 on abelian surfaces, preprint (2023, revised July 2026).
- [KNRR22] M. Kirschmer, F. Narbonne, C. Ritzenthaler and D. Robert, Spanning the isogeny class of a power of an ordinary elliptic curve over a finite field. Application to the number of rational points of curves of genus $\le4$, Math. Comp. 91 (2022), 401-449; arXiv:2004.08315.
- [KR14] S. Kudla and M. Rapoport, Special cycles on unitary Shimura varieties II: global theory, J. reine angew. Math. 697 (2014).
- [Lan35] W. Landherr, Äquivalenz Hermitescher Formen über einem beliebigen algebraischen Zahlkörper, Abh. Math. Sem. Univ. Hamburg 11 (1935), 245-248.
- [LX26] Y. Lin and J. Xue, The spinor type number formula for totally definite quaternion orders, arXiv:2601.07171v1 (2026).
- [LXY26] Y. Lin, J. Xue and C.-F. Yu, Polarized superspecial abelian varieties over $\mathbf F_p$ via hermitian lattices, arXiv:2603.03721v1 (2026).
- [Mar19] S. Marseglia, Computing abelian varieties over finite fields isogenous to a power, Res. Number Theory 5 (2019), no. 4, Paper No. 35. [doi:10.1007/s40993-019-0174-x](https://doi.org/10.1007/s40993-019-0174-x), [arXiv:1808.03673](https://arxiv.org/abs/1808.03673).
- [Nar22] F. Narbonne, Produits polarisés de courbes elliptiques à multiplication complexe et applications aux courbes de petit genre, doctoral thesis, Université de Rennes 1, 2022.

## Appendix A. Local factors $\lambda'_\epsilon=(A+\epsilon B)/2$ (excerpt)

The file `data/local_factors.tsv` contains the full table: 156 rows, for $\ell\in\{2,3,5,7\}$, all splitting types, $0\le k\le5$ and $\epsilon=\pm1$. For $\ell=2$:

| $d$ | $\chi(2)$ | $k$ | $\lambda'_-$ | $\lambda'_+$ |
|---|---|---|---|---|
| 0 | $-1$ | 0 | 0 | 1 |
| 0 | $-1$ | 1 | 3 | 13 |
| 0 | $-1$ | 2 | 39 | 121 |
| 0 | $1$ | 0 | 0 | 1 |
| 0 | $1$ | 1 | 0 | 8 |
| 0 | $1$ | 2 | 0 | 64 |
| 2 | $0$ | 0 | 3/2 | 5/2 |
| 2 | $0$ | 1 | 39/2 | 57/2 |
| 2 | $0$ | 2 | 375/2 | 521/2 |
| 3 | $0$ | 0 | 7/2 | 9/2 |
| 3 | $0$ | 1 | 87/2 | 105/2 |
| 3 | $0$ | 2 | 823/2 | 969/2 |

## Appendix B. Curve census over $\mathbf F_3$, $\mathbf F_5$, $\mathbf F_7$

The curve counts give $M_E$ and $J$ directly. The script reconstructs $T=J+M_E^2/2$ using Section 8.2. The values agree with Proposition 1.4 and Theorem 1.2. The classes for $t$ and $-t$ are quadratic twists of each other and have the same values.

| $q$ | $\pm t$ | $D_0$ | $f$ | $M_E$ | $T$ | $J$ |
|---|---|---|---|---|---|---|
| 3 | 1 | $-11$ | 1 | 1/2 | 5/24 | 1/12 |
| 3 | 2 | $-8$ | 1 | 1/2 | 7/48 | 1/48 |
| 5 | 1 | $-19$ | 1 | 1/2 | 3/8 | 1/4 |
| 5 | 2 | $-4$ | 2 | 3/4 | 13/32 | 1/8 |
| 5 | 3 | $-11$ | 1 | 1/2 | 5/24 | 1/12 |
| 5 | 4 | $-4$ | 1 | 1/4 | 1/32 | 0 |
| 7 | 1 | $-3$ | 3 | 2/3 | 5/9 | 1/3 |
| 7 | 2 | $-24$ | 1 | 1 | 23/24 | 11/24 |
| 7 | 3 | $-19$ | 1 | 1/2 | 3/8 | 1/4 |
| 7 | 4 | $-3$ | 2 | 2/3 | 19/72 | 1/24 |
| 7 | 5 | $-3$ | 1 | 1/6 | 1/72 | 0 |

## AI-assisted research disclosure

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
