# Can a spin compass approach half contrast without losing its hyperfine scale?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions. Research note for review, 28 December 2026.

## Abstract

In a static radical pair, one electron sees only the external field. The other couples to any finite number of initially unpolarized spin halves. The electrons start in the singlet and the two product channels have equal rates. The observable is the difference in complete singlet yield upon reorienting a field of fixed magnitude.

One weak axial coupling can give contrast arbitrarily close to $1/2$ as the rate also goes to zero [1]. We ask if there is a **uniform gap** below $1/2$ whenever the total mean-square hyperfine field stays in a fixed compact subinterval of $(0,\infty)$. Neither the number of nuclear spins nor the lifetime is bounded.

We obtain a universal upper bound of $0.53249$ and prove the proposed gap for up to three nuclei, for arbitrarily many rank-one tensors, for sufficiently weak total coupling on a fixed band, and in the limit of many individually negligible couplings. Key ingredients are a fourth-moment formula, a test operator made from the sign of a nuclear field, and a Gaussian replacement estimate. The results are for independent review.

## Guide

Sections 1–3 give the model, the near-half example and general yield bounds. Sections 4–7 prove the moment and sign estimates and combine them. Sections 8–10 address small baths, rank-one couplings and diffuse baths. Sections 11–12 cover verification and related work.

\newpage

# 1. The uniform question

Take two electron spin halves with Pauli vectors $\sigma,\sigma'$ and $N\ge1$ nuclear spin halves with Pauli vectors $\tau_j$. Work in units of the positive electron Larmor frequency. For real $3$ by $3$ matrices $B_j$ define
$$
 b=\sum_{j=1}^N B_j\tau_j,\qquad
 H_n=\tfrac12\left[\sigma\cdot(n+b)+\sigma'\cdot n\right],
 \qquad |n|=1 .
$$
Each $B_j$ is **half** the usual dimensionless hyperfine tensor in spin-operator notation. We allow all real matrices. With no nuclear Zeeman term or internuclear interactions, right rotations can be absorbed by independent nuclear basis changes. Even a real matrix of negative determinant can be made symmetric by a proper right rotation, using a signed singular value decomposition.

There is no electron exchange or dipolar term, time-dependent control, or relaxation. Put $M=2^N$, $P=(I-\sigma\cdot\sigma')/4$ including nuclear identity. The initial density is $P/M$. With common rate $k>0$ define
$$
 \Phi(n)=\frac{k}{M}\int_0^\infty e^{-kt}
 \operatorname{Tr}(P e^{-itH_n}P e^{itH_n})\,dt,\quad
 \Delta=\max_{|n|=1}\Phi(n)-\min_{|n|=1}\Phi(n).
$$
These extrema exist by continuity. All parameters except direction are held fixed when taking the difference. Let
$$
 G_j=B_jB_j^\mathsf T,\quad G=\sum G_j,\quad
 h_j=\operatorname{tr}G_j,\qquad h=\sum h_j.
$$
Thus $h$ is the total mean-square hyperfine field relative to the squared external field, using the normalized nuclear trace.

**Question.** For every $0<l<u<\infty$, is there $\eta(l,u)>0$ such that $\Delta\le1/2-\eta(l,u)$ for every $N,k,\{B_j\}$ with $l\le h\le u$?

\newpage

# 2. Why the scale matters

For the same coupling axis the angular contrast can be completely different in the strong and weak coupling regimes. Here is the weak regime explicitly, using the static-field reduction of [1, equation (2)]. Take one $B=\operatorname{diag}(0,0,t)$, $t>0$. The active electron sees $n\pm t e_z$ with equal probabilities. With $g(x)=k^2/(k^2+x^2)$,
$$
 \Phi(e_z)=\tfrac12(1+g(t)).
$$
For $n=e_x$, put $w=\sqrt{1+t^2}$, $c=1/w$. The singlet return amplitude at time $s$ in either sector is
$$
 \cos(ws/2)\cos(s/2)+c\sin(ws/2)\sin(s/2)
 =\tfrac{1+c}{2}\cos((w-1)s/2)+\tfrac{1-c}{2}\cos((w+1)s/2).
$$
Indeed it is half the trace of the relative spin rotation. Square and integrate against the exponential density. If $t^2\ll k\ll t$ as $t\downarrow0$, the first cosine has mean square $(1+g(w-1))/2\to1$ and the second has vanishing coefficient. Thus the two yields tend to $1/2$ and one. Section 8 will also bound the full contrast from above.

By contrast, in the strong axial regime of [1, equation (3)] the profile approaches $(1+\cos^2\theta)/4$ when the fast frequencies average out. Here $\theta$ is the field inclination. The associated $1/4$ is not a general ceiling.

The question asks about stability, not attainment in one fixed model. A sequence with $h$ confined to a band and contrast tending to $1/2$ would already be a negative answer, even from below. So would a single finite instance reaching or exceeding $1/2$. A positive answer would in particular imply strict inequality in every nonzero finite instance.

\newpage

# 3. Two kinds of spectral information

Let $\mathcal L X=[H_n,X]$ on matrices with inner product $\langle X,Y\rangle=M^{-1}\operatorname{Tr}X^\dagger Y$. This operator is self-adjoint; its eigenvalues are energy differences. With $z=k^2$,
$$
 \Phi(n)=\langle P,g(\mathcal L)P\rangle,\qquad
 1-\Phi(n)=\langle \mathcal L P,(z+\mathcal L^2)^{-1}
                                      \mathcal L P\rangle .    \tag{1}
$$
Indeed the weights of opposite differences agree by Hermiticity, so exponential integration leaves the even Lorentzian. The weights sum to $\|P\|^2=1$. In particular each yield is nondecreasing with $k$ (the contrast need not be).

For a lower bound, put $H_A=\sigma\cdot(n+b)/2$ on the active electron and nuclei, and $L=[H_A,\cdot]$. Here use inner product $(X,Y)_A=\operatorname{Tr}(X^\dagger Y)/(2M)$. Choose a right-handed frame with third axis $n$ and set $U=(\sigma_x+i\sigma_y)/\sqrt2$ in it. Orthogonality of the identity, $\sigma'_n$ and the two normalized ladders on the free electron gives
$$
 4\Phi(n)=1+(\sigma_n,g(L)\sigma_n)_A+
                   2(U,g(L-1)U)_A.                            \tag{2}
$$
In fact $\sigma_x\sigma'_x+\sigma_y\sigma'_y$ is the sum of the two oppositely paired ladder products. The free lowering ladder shifts the gap by $-1$; the other term gives the same value by adjunction. The normalization uses $P$ divided by four in its Pauli expansion and full trace divided by $M$.

The longitudinal term contains at least the squared projection onto $2H_A$, a conserved operator. Its norm squared is $1+h$ and its inner product with $\sigma_n$ is one. The contribution is thus at least $1/(1+h)$.

\newpage

## The shifted ladder

We have $\|U\|_A=1$ and
$$
 \|(L-1)U\|_A^2=(h+n^\mathsf T G n)/2\le h .
$$
To check this, only $\sigma\cdot b/2$ contributes to the shifted commutator. For a real axis $e$, the corresponding squared commutator norm with $\sigma_e$ is $h-e^\mathsf T G e$ by the Pauli product and normalized trace. The two real-axis contributions average, since their commutator inner product is real. Apply Jensen to the spectral distribution of $(L-1)^2$ and the convex function $s\mapsto z/(z+s)$. From (2),
$$
 \boxed{\displaystyle\Phi(n)\ge\frac14+
                \frac{1}{4(1+h)}+\frac{z}{2(z+h)}.}           \tag{3}
$$
The last term will allow us to handle all reaction rates without assuming that contrast is largest in the infinite-lifetime limit.

## A loss estimate by testing

Equation (1) and Cauchy–Schwarz give, for every nonzero matrix $Y$,
$$
 1-\Phi(n)\ge
 \frac{|\langle Y,\mathcal L P\rangle|^2}
      {z\|Y\|^2+\|\mathcal L Y\|^2}.                          \tag{4}
$$
We will use two different tests. The first is the commutator itself. The second replaces one component of the effective field by its matrix sign. These tests are on the full quantum problem; no simultaneous classical values are assigned to noncommuting nuclear components.

\newpage

# 4. The fourth moment

Use the singlet and the three orthogonal triplets obtained by applying the first electron's Pauli matrices to it. With $\mathcal T$ denoting the normalized nuclear trace, the Hamiltonian takes the block form
$$
 H_n=\begin{pmatrix}0&V^\dagger\\ V&T\end{pmatrix},\qquad
 V=b/2,\qquad T=i(n+b/2)\times .
$$
The cross product acts by left multiplication in the displayed order. This follows from $\sigma_i\sigma_j=\delta_{ij}I+i\sum_k\epsilon_{ijk}\sigma_k$ and $\sigma'_i|S\rangle=-\sigma_i|S\rangle$. For triplet blocks sum the three diagonal traces, without a factor $1/3$.

Write $W=V^\dagger V$ and $m_j=\langle P,\mathcal L^j P\rangle$. Block multiplication gives
$$
 \mathcal L P=\begin{pmatrix}0&-V^\dagger\\V&0\end{pmatrix},
 \qquad
 \mathcal L^2 P=\begin{pmatrix}2W&V^\dagger T\\ TV&-2VV^\dagger\end{pmatrix}.
$$
Their squared norms are $m_2=2\mathcal T W=h/2$ and
$$
 m_4=8\mathcal T W^2+2\mathcal T (TV)^\dagger TV .
$$
First, $4W=hI+2\sum_{i<j}(B_i\tau_i)\cdot(B_j\tau_j)$. The terms on distinct unordered nuclear pairs are trace-orthogonal, and each single-nucleus squared length is scalar by the Pauli anticommutator. Thus
$$
 16\mathcal T W^2=h^2+4\sum_{i<j}\operatorname{tr}(G_iG_j).
$$

\newpage

## The genuinely quantum term

We have $TV=i n\times b/2+i b\times b/4$. In each component of $b\times b$ the two products combine into a commutator. Different nuclei commute. For one nucleus the commutator between two rows $v,w$ applied to its Pauli vector is $2i(v\times w)\cdot\tau_j$. Hence the squared norm of $b\times b$ is $4\sum_j e_2(G_j)$, using
$$
 e_2(G_j)=\tfrac12(h_j^2-\operatorname{tr}G_j^2),
$$
the sum of the three two-row Gram determinants. The mixed contribution vanishes: the two summands in $TV$ have respectively anti-Hermitian and Hermitian entries. Thus
$$
 2m_4=h-n^\mathsf T G n+h^2+
      4\sum_{i<j}\operatorname{tr}(G_iG_j)+\sum_j e_2(G_j).     \tag{5}
$$
**moments.py** checks this identity using full commutator matrices on eight rational examples, with one to four nuclei.

Assume $h>0$, since zero coupling gives constant yield one. Put
$$
 \rho=\frac{4\sum_{i<j}\operatorname{tr}(G_iG_j)+\sum_j e_2(G_j)}
             {h^2},\qquad p=\frac{\operatorname{tr}G^2}{h^2}.
$$
Choosing $Y=\mathcal L P$ in (4) proves
$$
 1-\Phi(n)\ge\frac{m_2^2}{z m_2+m_4}
       \ge\frac{h}{2(z+1+(1+\rho)h)} .                       \tag{6}
$$
The first quotient can be stronger when the direction is known; the last one is uniform.

\newpage

# 5. A test using the matrix sign

Let $e$ be a unit top eigenvector of $G$ and $g_*=\lambda_{\max}(G)/h$. Take the first axis along $e$. Put $X=b_1$ and $F=\operatorname{sgn}(X)$ with value $+1$ on zero, so $F$ is Hermitian, $F^2=I$, and $XF=FX=|X|$. In (4) use
$$
 Y=\begin{pmatrix}0&-U^\dagger\\U&0\end{pmatrix},
 \qquad U=(F,0,0)^\mathsf T.
$$
Here $\|Y\|^2=2$ and $\langle Y,\mathcal L P\rangle=\mathcal T |X|$. To compute the cost of this test,
$$
 \mathcal L Y=\begin{pmatrix}
 V^\dagger U+U^\dagger V & U^\dagger T\\
 TU & -VU^\dagger-UV^\dagger
 \end{pmatrix}.
$$
The top-left block is $|X|$ and has squared norm $g_* h$. In the lower-right block the first diagonal entry has the same squared norm; each of the other two components of $b$ enters twice with factor $1/2$ next to a unitary $F$. Hence the lower-right block contributes $g_* h+(1-g_*)h/2$.

The two off-diagonal blocks together contribute $2|n\times e|^2+(1-g_*)h/2$, since each transverse field component has zero trace and multiplication on the right by $F$ preserves Hilbert–Schmidt norm. Thus
$$
 1-\Phi(n)\ge
 \frac{g_* h R}{2(z+1)+(1+g_*)h},\qquad
 R=\frac{(\mathcal T|X|)^2}{g_*h}.                          \tag{7}
$$
This used no commutation between $F$ and either of the transverse components.

\newpage

## A short scalar estimate

Only the single component $X$ needs to be diagonalized. Its normalized trace law divided by $\sqrt{g_*h}$ is the distribution of
$$
 Z=\sum_j a_j \varepsilon_j,\quad
 a_j=\frac{|B_j^\mathsf T e|}{\sqrt{g_*h}},\quad
 \sum_j a_j^2=1
$$
with independent uniform signs. Hence $R=(\mathbb E|Z|)^2\ge1/2$, the sharp first absolute moment inequality for sign sums. Here is a direct proof.

Expand $f=|Z|$ in orthonormal products of the signs. It is invariant under global reversal, so all nonconstant terms have degree at least two. If $D_j f$ denotes half the difference under flipping sign $j$, then summing its squared norms counts each squared coefficient with multiplicity its degree. Thus
$$
 2\operatorname{Var}f\le\sum_j\mathbb E(D_j f)^2\le\sum_j a_j^2=1.
$$
Since $\mathbb E f^2=1$, the claim follows. Two equal coefficients give equality. We will sharpen this scalar inequality in the part of the three-nucleus range left open by (6).


## Interpretation

The direction $e$ is chosen from the couplings, not from the applied field. This matters for a contrast bound: whichever direction maximizes yield must still pay a loss detected by this operator. Formula (7) needs one one-dimensional sign average, not a diagonalization of the full spin Hamiltonian.

\newpage

# 6. Combining the estimates

The contrast is one minus the sum of the minimum yield and the minimum loss. Add (3) to either loss bound. The last term of (3) pays for all deterioration of (6) relative to $z=0$: indeed
$$
 \frac{z}{2(z+h)}
 \ge \frac{hz}{2(1+(1+\rho)h)(z+1+(1+\rho)h)}.
$$
For (7), write its right side as $g_*hR/[2(z+1+(1+g_*)h/2)]$. In detail, put $a=(1+g_*)/2$. The lost amount is $g_*Rhz/[2(1+ah)(z+1+ah)]$, bounded by the same term of (3) since $a^2\ge g_*\ge g_*R$ and $a\le1$.

Consequently the following two inequalities hold simultaneously:
$$
 \begin{aligned}
 \Delta &\le \tfrac34-\frac{1}{4(1+h)}
                         -\frac{h}{2(1+(1+\rho)h)},\\
 \Delta &\le \tfrac34-\frac{1}{4(1+h)}
                         -\frac{g_* R h}{2+(1+g_*)h}.
 \end{aligned}\tag{8}
$$
In particular the first gives
$$
 \tfrac12-\Delta\ge
 \frac{h[1+(1-\rho)h]}{4(1+h)(1+(1+\rho)h)} .                 \tag{9}
$$
If $\rho\le1$ this is uniformly positive on every band of the question. If $g_*R>1/2$, the second inequality in (8) gives strict separation for finite $h>0$, because its last term then exceeds $h/[4(1+h)]$.

\newpage

## A matrix inequality

Define $Q(D)=(5\operatorname{tr}D^2-(\operatorname{tr}D)^2)/2$ on real symmetric three by three matrices. This is positive definite by the trace Cauchy–Schwarz inequality. Expansion gives
$$
 \rho=2p-\sum_j Q(G_j)/h^2
       \le\left(2-\frac5{2N}\right)p+\frac1{2N} .              \tag{10}
$$
Here $\sum Q(G_j)\ge Q(G)/N$ by convexity. In particular $\rho\le2p\le2$, and whenever $h\le u<1$, (9) gives a gap at least
$$
 \frac{l(1-u)}{4(1+u)(1+3u)}
$$
for $h\ge l>0$. More generally, a family with contrast approaching or exceeding $1/2$ on a band must pass arbitrarily close to or into $\rho\ge1+1/h$. It has to be sufficiently concentrated in direction as well as sufficiently strong.

There is also no high-rate escape. Convexity applied to (1) and $m_2=h/2$ gives $\Phi(n)\ge z/(z+h/2)$. Combined with (6), for $z\ge h/2$ and $h$ in a fixed band this leaves a uniform gap: for $z\ge h$ the first estimate alone gives $\Delta\le1/3$, and over $h/2\le z\le h$ the positive loss in (6) is uniformly bounded away from zero.

\newpage

# 7. A bound for arbitrary bath size

**Theorem.** Under the hypotheses in Section 1, $\Delta<0.53249$.

If $g_*\le77/100$, then $p\le(77/100)^2+(23/100)^2$. For $g_*\le1/2$ simply use $p\le g_*$, and above $1/2$ use $p\le g_*^2+(1-g_*)^2$. Thus $1+\rho\le v=2.2916$. For this $v\ge2$,
$$
 \frac1{4(1+h)}+\frac{h}{2(1+vh)}
      \ge \frac1{2v},
$$
as $v(1+vh)\ge2(1+h)$. Formula (8) gives $\Delta\le3/4-1/(2v)<0.532$.

For $g_*\ge77/100$, use $R\ge1/2$ in the other bound and
$$
 \frac1{4(1+h)}+\frac{g_* h}{2(2+(1+g_*)h)}
                 \ge\frac{g_*}{2(1+g_*)}.
$$
Indeed the numerator after clearing positive denominators is proportional to $2(1-g_*)+(1-g_*)^2 h$. Hence $\Delta\le3/4-77/354<0.53249$.

## Why the estimates stop short

The two extremizing directions need not align with the axes picked by the estimates. The loss test (6) discards $n^\mathsf T G n$, while (7) allows $n$ perpendicular to $e$ and keeps only a single component of the nuclear field. Both are relaxations. For example many equal, collinear, rank-one fields with large total variance can make the fourth-moment estimate poor. Section 9 gives the gap for those models by different means. The bound above is not claimed sharp.

\newpage

# 8. One, two and three nuclei

For $N=1$, (10) gives $\rho\le(1-p)/2\le1/3$. For $N=2$ it gives $\rho\le 3p/4+1/4\le1$. Thus (9) suffices. With Section 2 this also proves that the unrestricted supremum for one or two nuclei is $1/2$, approached as the scale goes to zero.

For $N=3$ it remains to treat $\rho>1$. Then (10) gives $p>5/7$, hence $g_*>3/4$ (otherwise $p\le5/8$). Abbreviate $g=g_*$, $e'=1-g$ and $r=\sum a_j^4$ using the three normalized weights from Section 5.

In the decomposition along the top axis and its orthogonal complement, the first diagonal entry of $G_j/h$ is $t_j=g a_j^2$, and the remaining two diagonal entries sum to $b_j\ge0$. Since $\sum b_j=e'$,
$$
 Q(G_j/h)\ge 2t_j^2-t_j b_j .
$$
Indeed the lower block contributes at least $b_j^2/2$ to the trace of the square, and the off-block terms contribute nonnegatively. Using $p\le g^2+(e')^2$, we get
$$
 1<\rho\le 2g^2(1-r)+2(e')^2+g e',
 \qquad 1-2r>\frac{e'(g-e')}{g^2}.                          \tag{11}
$$
The latter follows by subtracting $(g+e')^2$. In particular $r<1/2$.

\newpage

## An absolute moment from a triangle

Put $p_0=a_1+a_2+a_3$, $x_i=p_0-2a_i$. By expansion,
$$
 p_0 x_1 x_2 x_3=1-2r>0 .
$$
As at most one $x_i$ can be negative, all three must be positive. The weights form a nondegenerate triangle. Averaging the eight sign sums in absolute value now gives $R=p_0^2/4$, since $x_1+x_2+x_3=p_0$. Also $\sum_{i<j}x_i x_j=p_0^2-2$, using $\sum a_i^2=1$.

By $\sum_i1/x_i\ge9/p_0$ and $p_0^2\le3$,
$$
 R-\tfrac12
   =\tfrac14 x_1 x_2 x_3\sum_i1/x_i
   \ge \tfrac34(1-2r).
$$
Combine with (11) and $g>3/4$: $3(g-e')\ge2g$, so $R-1/2>e'/(2g)$. Thus $gR>1/2$, as required in (8).

## Uniformity, including eigenvalue ties

For three nuclei use (9) on the closed part $\rho\le1+1/(2u)$, so the numerator's bracket is at least $1/2$. On the other closed part $\rho\ge1+1/(2u)$ the top eigenvalue is simple. In particular $a_j^2$ is continuous in the data, independently of the choice of sign for the eigenvector. The sign-average expression for $R$ is continuous even when some sums vanish. The matrices on a fixed band form a compact set, so (8) and $gR>1/2$ give a uniform positive gap there too. This avoids any assertion that the yield is continuous jointly in couplings and rate at $k=0$.

\newpage

# 9. Rank-one tensors at any size

Suppose each $B_j$ has rank at most one. The field directions for different nuclei need not coincide. Factor $B_j=v_j w_j^\mathsf T$ with $|w_j|=1$. The commuting observables $w_j\cdot\tau_j$ have independent sign distributions in the initial nuclear state. The yield is precisely the average of the deterministic-field yields with field
$$
 b_{\rm cl}=\sum v_j\varepsilon_j .
$$
Pair each realization with its negative. For that pair the averaged yield is the yield in a **single** rank-one model with vector $b_{\rm cl}$, hence contrast at most $1/2$, and strictly separated from $1/2$ on any fixed positive band of $|b_{\rm cl}|^2$. For a zero field contrast is zero. The contrast of the mixture is bounded by the average of contrasts because the two directions in a difference are common to all sectors.

To ensure uniform separation, put $Y=|b_{\rm cl}|^2$. Then $\mathbb E Y=h$ and
$$
 \mathbb E Y^2=h^2+4\sum_{i<j}(v_i\cdot v_j)^2\le3h^2.
$$
By Cauchy–Schwarz $\mathbb P(Y\ge h/2)\ge1/12$, and by Markov $\mathbb P(Y>24h)\le1/24$. Thus with probability at least $1/24$, $Y$ belongs to $[l/2,24u]$. One twenty-fourth of the single-nucleus gap on this enlarged band suffices.

The same reasoning works for a centred real Gaussian static field with covariance $G$: its fourth absolute moment is $h^2+2\operatorname{tr}G^2\le3h^2$. This observation is useful for the next result, but the exact static reduction of the quantum model in this section used the rank-one restriction.

\newpage

# 10. Many individually weak couplings

Consider any sequence on a fixed band with $\max_j h_j\to0$. The contrast stays uniformly separated from $1/2$ eventually, including when the rates vary. In particular a family violating the proposed gap cannot have all nuclear contributions vanish individually.

## Replacing one nucleus

Replace each $\tau_j$ in turn by an independent vector of three real standard normals $\xi_j$. Leave the site present as a spectator identity. For each direction the final model is the Gaussian static-field average of Section 9. Write $\Phi_{\rm Gauss}$ for this yield. For an absolute constant $C$,
$$
 \sup_n|\Phi(n)-\Phi_{\rm Gauss}(n)|
       \le C k^{-3}\sum_j h_j^{3/2}.                          \tag{12}
$$

Here are details of the comparison. Condition on the other Gaussian sites, and write $H=H_0+V$ where $H_0$ acts trivially on site $j$. In Liouville space the evolution is unitary for the trace inner product. Expand in the perturbation $\mathcal L_V$ through two insertions by iterating Duhamel's identity. The remainder with three insertions, leaving the exact evolution on one end, has norm at most
$$
 t^3\|\mathcal L_V\|^3/6\le t^3(2\|V\|_{\rm op})^3/6.
$$
This bound needs no control on the dimension or the other couplings. The singlet vector $P$ has unit norm in this space. In the terms through order two the trace over site $j$ contains at most two Pauli factors, since both $P$ and the intervening unperturbed evolutions act trivially there. The normalized traces of one and two factors are zero and $\delta_{ab}$, agreeing with the Gaussian moments in either order. Hence those terms cancel after averaging.

\newpage

The one-site perturbation has norm at most $3\sqrt{h_j}/2$ for Pauli matrices by the sum of absolute entries, and at most $\sqrt{h_j}|\xi_j|/2$ for Gaussian entries by the single-electron norm. Integrating and summing the remainders proves (12) with $C=27+\mathbb E|\xi_1|^3$. On a band the sum is at most $u\sqrt{\max h_j}$.

## Why a long lifetime is not a loophole here

For $k$ bounded below, (12) proves the claim by Section 9. Suppose instead a subsequence has $k\to0$. Take maximizing directions $n$ and pass to limits $n_*,G_*$ along a further subsequence. These exist by compactness, and $\operatorname{tr}G_*\ge l>0$. For every fixed $k_0>0$ the maximum yield has upper limit bounded by the Gaussian yield at $k_0,n_*,G_*$. Indeed use monotonicity of the **yield** to replace $k$ by $k_0$, then (12). Gaussian yields at fixed positive rate are continuous, including at singular covariances, by writing $b=G^{1/2}\xi$ and applying dominated convergence.

Send $k_0$ down to zero only in this limiting static calculation. For almost every $b$, $w=|n_*+b|$ is neither zero nor one. The exceptional sets are null on the positive-dimensional Gaussian support since the corresponding quadratic polynomials are not identically zero there. For $c=n_*\cdot(n_*+b)/w$, the cosine formula in Section 2 gives limiting yield $(1+c^2)/4\le1/2$: both nonzero cosine frequencies have distinct absolute values. Dominated convergence applies. Thus the upper limit of the contrast is at most $1/4$, using (3) for the minimum.

These two cases prove uniform separation for sufficiently small $\max h_j$ by contradiction: a violating sequence would have a subsequence with rates bounded below or tending to zero. The argument does not require the replacement error in (12) to be small at the actual vanishing rates.

\newpage

# 11. Verifying examples

A strict counterexample could be witnessed with finite rational data. Yields at positive rate are continuous and rational directions are dense on the sphere. The proposed statement also admits other ways to fail, such as a sequence approaching $1/2$ without crossing it; no finite list with lower bounds strictly below $1/2$ proves that failure.

## Residual certificate

Solve $(k+i\mathcal L)Y=kP$. Exponential integration gives $\Phi(n)=\langle P,Y\rangle$. For an approximate solution $Y_0$ with residual $R_0$, self-adjointness gives
$$
 |\Phi(n)-\Re\langle P,Y_0\rangle|
 \le\|Y-Y_0\|\le \frac{\|R_0\|}{k} .
$$
This uses the normalized matrix norm from Section 3, not operator norm. It remains valid at accidental degeneracies.

The data in **examples.json** use common denominator $d$ for $B_j,n,k$ and dyadic denominator $D=2^{\rm bits}$ for the real and imaginary parts of $Y_0$. Write $a=kd$, $R+iS=2dH_n$ and $A+iB=DY_0$. Store $P_2=2P$. The real and imaginary integer residuals scaled by $2dD$ are
$$
 \begin{aligned}
 E&=2aA-[R,B]-[S,A]-aD P_2,\\
 F&=2aB+[R,A]-[S,B].
 \end{aligned}
$$
Hence a sufficient test for yield error at most $10^{-q}$ is
$$
 10^{2q}\sum_{ij}(E_{ij}^2+F_{ij}^2)\le (2aD)^2 M .
$$
**verify.py** uses integer matrix products and rational comparison to check both errors, subtracting their sum from the absolute difference of the computed real overlaps. It accepts examples through eight nuclei for resource reasons. The proof of the test is independent of this cutoff.

\newpage

## Recalculations

**make.py** uses ordinary numerical diagonalization to suggest the dyadic matrices. An independent calculation, **spectral.py**, builds the Hamiltonian in reversed tensor ordering and sums the spectral weights directly using 70 decimal digits for the eigensystem. Here are its approximate values and the strict lower bounds that pass the integer test:

$$
 \begin{array}{c|c|c|c|c}
 N& h & \Phi(e_z)&\Phi(e_x)&\Delta\ {\rm exceeds}\\\hline
 1&10^{-8}&0.5000499950&0.9999874953&0.49993\\
 4&2.66&0.6074291046&0.5588092141&0.01
 \end{array}
$$

The first uses Section 2 with $t=10^{-4}, k=10^{-6}$. The second uses $k=1/5$ and four diagonal $B_j$ with $z$ entry $0.8$ and both transverse entries equal to $0.1,0.2,0,0$, respectively. This is a noncommuting test for the program, not evidence of an extremum. The maximum discrepancy with the unrounded overlaps from the certificates in these checks was below $4.2\times10^{-13}$. Only the residual inequalities certify the specified strict bounds.

**reject.py** tries eight corruptions: a non-unit field, transposed matrix, zero rate, sign error, unjustified lower bound $1/2$, repeated matrix entry, noninteger datum and altered tensor. All are rejected. These checks do not address the global quantifiers.

## Remaining range

For a fixed positive band, any sequence with $\liminf\Delta\ge1/2$ must eventually have at least four nuclei, at least one tensor of rank two or more, a nuclear contribution bounded below, and $k^2<h/2$. Also (9) forces $\rho\ge1+1/h-o(1)$. These conditions are necessary, not a construction. Zero-rate degeneracies and an unrestricted number of additional weak nuclei are not ruled out.

\newpage

# 12. Relation to previous work

Cai, Caruso and Plenio [1] discuss a limiting sensitivity of $0.5$ without control, motivated by numerical optimization and analysis of a single dominant coupling. They say numerical optimization suggests that more nuclei on one radical do not outperform one. We take the contrast and reference-probe setting from there. We are asking a **stability** question with a common gap at bounded nonvanishing mean-square field; we do not attribute that formulation to [1].

Procopio and Ritz [2] discuss the $1/4$ axial plateau in a particular strong-coupling range, with robustness to fluctuations. See also their later work [3] on reference character and directional effects. Neither a large-hyperfine approximation nor the response for one fitted tensor family can be used as a uniform gap for arbitrary matrices and bath sizes.

Section 10 is related to the static random field idea of Schulten and Wolynes [4]. The limitations of such approximations for actual spin dynamics are discussed in [5,6]. Here we use only a bounded total variance and vanishing maximal contribution for the limiting assertion, keeping the nonuniform factor in (12). No conclusion is made about replacing an arbitrary finite spin bath by a classical one.

The precision of parameter estimation [7], directional derivatives near narrow features [8] and absolute directional range are different questions. The spin model here omits coupling between the electrons, spin-selective decay, relaxation and molecular dynamics. We seek a bound for an idealized model, not a biological claim.

\newpage

## Sources

1. J. Cai, F. Caruso and M. B. Plenio, [Quantum limits for the magnetic sensitivity of a chemical compass](https://doi.org/10.1103/PhysRevA.85.040304), 2012; [preprint](https://arxiv.org/abs/1108.4304v2), equations (1)–(3), Figure 1, discussion of the sensitivity limit and note [30].

2. M. Procopio and T. Ritz, [Robust signals from a quantum-based magnetic compass sensor](https://arxiv.org/abs/1309.6372v1), 2013, Sections II and III.A.

3. M. Procopio and T. Ritz, [The reference-probe model for a robust and optimal radical-pair-based magnetic compass sensor](https://doi.org/10.1063/1.5128128), 2020, abstract for scope.

4. K. Schulten and P. G. Wolynes, [Semiclassical description of electron spin motion in radicals including the effect of electron hopping](https://doi.org/10.1063/1.436135), 1978.

5. D. E. Manolopoulos and P. J. Hore, [An improved semiclassical theory of radical pair recombination reactions](https://arxiv.org/abs/1407.2139v1), Section II.B on the Schulten–Wolynes theory; [journal version](https://doi.org/10.1063/1.4821817), 2013.

6. L. P. Lindoy, T. P. Fay and D. E. Manolopoulos, [Quantum mechanical spin dynamics of a molecular magnetoreceptor](https://arxiv.org/abs/2004.11261v1), 2020.

7. L. D. Smith, J. Glatthard, F. T. Chowdhury and D. R. Kattnig, [On the optimality of the radical-pair quantum compass](https://arxiv.org/abs/2401.02923), [journal version](https://doi.org/10.1088/2058-9565/ad48b4), 2024.

8. V. Bezchastnov and T. Domratcheva, [The arrangement of anisotropic spin couplings can optimize sensitivity of the cryptochrome radical pair to the direction of geomagnetic field](https://arxiv.org/abs/2602.18480v1), 2026.
