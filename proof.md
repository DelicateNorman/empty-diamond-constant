# The constant for an empty Fermi diamond

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

This is a proposed solution of [Physics Commons #14289](https://github.com/OpenRSI-Foundation/physics-commons/issues/14289). We use the exact reductions and notation of Sections 1, 2 and 7 of the [original note](https://github.com/DelicateNorman/empty-diamond-fermi-sea/blob/63b2a0c0e868cece53b5f5cf7bd2438eaa2bf0c9/proof.pdf). We give the details needed to improve the remainder to a convergent one.

## Result

In the half-filled nearest-neighbor square lattice, let $P_n$ be the probability of finding every site with $|x_1|+|x_2|\le n$ empty. Explicitly $P_n$ is the determinant of $I-K$ on these sites, where
$$
 K(x,y)=\int_{|p|+|q|<\pi}
 e^{i(x-y)\cdot(p,q)}\,\frac{dp\,dq}{(2\pi)^2}.
$$
Write $N=2n+1$, $v=\log 2$ and $Z=\zeta'(-1)$. Then
$$
 \begin{aligned}
 \log P_n={}&\frac{v-1}{3}N^3-\frac N3\log N
          +\left(\frac12+\frac v6+4 Z\right)N\\
          &+\frac12\zeta'(-2)-\frac34 v+o(1).
 \end{aligned}
$$
Thus the limit is approximately $-0.535084613949156$.

The main point is that the interaction of the two logarithmic factors in the triangle representation cancels through order one after summing over reflections. Only the explicit single-factor products contribute to the answer.

\newpage

# 1. Reduction to two lemmas

For $\sigma,\eta\in\{0,1\}$ set
$$
           a=\sigma-1/2,\qquad b=\eta-1/2,\qquad m=n-\sigma-\eta .
$$
Let $\Delta_m(a,b;c,d)$ be the log Gram determinant of monomials of total degree at most $m$ on $x,y>0$, $x+y<1$ for weight
$$
             x^a y^b (1-x)^c(1-y)^d .
$$
For a fixed block abbreviate this by $\Delta(c,d)$. Put
$$
         M(c,d)=\Delta(c,d)-\Delta(c,0)-\Delta(0,d)+\Delta(0,0).
$$
By the original note the full logarithm is exactly
$$
              \log P_n=\sum_{\sigma,\eta}\big(A_m(a,b)+M(a,b)\big),
$$
with $A_m$ the explicit products recalled in Section 4. The splitting uses the cosine and sine modes in each momentum coordinate, then $x=(1+\cos p)/2$, $y=(1+\cos q)/2$.

Use the basis orthonormal for $\Delta(c,0)$ in Section 2. Multiplication by $1-y$ has matrix $T(c)$, and $P$ cuts off total degree at $m$. The Gram identity and its derivative give
$$
 \begin{aligned}
 \Delta(c,d)-\Delta(c,0)&=\log\det(P T(c)^d P)|_{\operatorname{ran}P},\\
 \partial_d\Delta(c,0)&=\operatorname{tr}P\log T(c)P .
 \end{aligned}
$$
The centered difference $K_m(c,d)$ of Section 2 subtracts $d$ times the second expression from the first. All derivatives exist in a neighborhood of the indicated parameters by integrability, also with any fixed logarithmic powers.

\newpage

Let subscripts on $M$ denote partial derivatives. Lemma 1 says that for $d=\pm1/2$ the function $K_m(c,d)$ agrees up to $o(1)$ with its affine approximation at $c=0$, for each fixed $|c|\le1/2$. Since
$$
          K_m(c,d)-K_m(0,d)=M(c,d)-dM_d(c,0),
$$
we obtain
$$
 M(c,d)=dM_d(c,0)+c M_c(0,d)-cd M_{cd}(0,0)+o(1).
$$

## Cancellation between parities

Write $C_{a,b}(c)=M_{cd}(c,0)$. By Lemma 2,
$$
             C_{a,1/2}(c)-C_{a,-1/2}(c)\longrightarrow L
$$
for a single constant $L$ independent of $a,c$, and the difference is uniformly bounded. The degree shifts in this formula are included in the lemma.

The first term in the approximation for $M(a,b)$ therefore sums over the blocks to
$$
 \tfrac12\sum_{a=\pm1/2}\int_0^a
      \big(C_{a,1/2}(t)-C_{a,-1/2}(t)\big)\,dt
                    \longrightarrow\tfrac12 L\sum_{a=\pm1/2}a=0.
$$
The second term has the same sum by exchanging coordinates. The last term also vanishes in the limit by using Lemma 2 just at $c=0$. Hence
$$
                      \log P_n=\sum_{\sigma,\eta} A_m(a,b)+o(1).
$$
Section 4 evaluates this explicit sum and completes the proof.

\newpage
# 2. A centered determinant is asymptotically affine

Use the triangle $x,y,z=1-x-y>0$ and the measure
$$
             x^a y^b z^h (1-x)^c\,dx\,dy .
$$
Here $a,b\in\{-1/2,1/2\}$, $h=0$ and $|c|\le1/2$. We also use auxiliary spaces with $a$ or $h$ raised by one. In each space use the orthonormal basis
$$
 p_k^{a,B_j}(x)(1-x)^j p_j^{b,h}(y/(1-x)),\qquad
 B_j=2j+b+h+1+c
$$
of total degree $k+j$. The $p$'s are shifted Jacobi polynomials with unit norm and positive leading coefficient, exponents in order at zero and one. Polynomials span by compactness and uniform approximation. Denote by $P=P_m$ the projection onto $k+j\le m$. In these bases $P$ is fixed as $c$ varies.

Write $T=T(c)$ for multiplication by $1-y$ in the moving basis of the original space, as an operator on the fixed coefficient space. It is positive, injective and bounded by one. For $p=\pm1/2$ set
$$
 K_m(c,p)=\log\det(P T^p P)|_{\operatorname{ran} P}
                     -p\operatorname{tr}P\log T P .
$$
Powers and logarithms between finite projections are understood by their quadratic forms.

**Lemma 1.** For fixed $c,p$ as above,
$$
 K_m(c,p)-K_m(0,p)-c\,\partial_c K_m(0,p)=o(1).
$$

Here are details of the proof. They address the singular endpoint $T=0$. An estimate of the size of $K_m$ itself to leading order would not give the lemma.

\newpage

## 2.1. Two elementary estimates

In the three spaces, using $T$ for the corresponding multiplication matrix, we have for $L\ge2$
$$
          \operatorname{tr} P_L T^{-1} P_L\le C L^2\log L. \tag{1}
$$
Indeed the sum of the squared basis values is the maximal squared evaluation of a unit polynomial. Where $y\ge1/2$ this sum is bounded by a constant times the analogous sum at $c=0$ through degree $L+1$. To see this use $(1-x)f$ for a polynomial $f$ of degree at most $L$, since $(1-x)^2\le(1-x)^c$ and $1-x\ge1/2$ there. The measures are comparable on that set. Where $y<1/2$ use $1/T\le2$.

For $c=0$ exchange $x,y$ in the basis. A diagonal entry of $T^{-1}$ is $(2k+b+B+1)/B$ with $B=2j+a+h+1\ge1/2$. This follows by integrating the derivative of
$y^{b+1}(1-y)^B(p_k^{b,B}(y))^2$ and using orthogonality. Summing proves (1).

Write $A=(A_x,A_z)^\top$ for the two inclusions into the auxiliary spaces, sending a polynomial to the same polynomial. They are expressed in the moving bases. Thus
$$
        T=A^*A,\qquad R=A T^{-1/2}
$$
with $R$ extended to an isometry. The inclusions intertwine the $T$'s, as does $R$. Put $D=1+k+j$. All the matrices $A$ and their first two derivatives have bounded bandwidth in $D$. More precisely, for $l=1,2$ we have
$$
           A^{(l)}=L_l A+H_l,\qquad
 L_l=O(D^{-l}),\quad H_l=O(D^{-l-1/2}) . \tag{2}
$$
These are entry bounds with a fixed number of entries per row and column, all within a fixed distance in $k,j$.

\newpage

## 2.2. Checking the derivative estimates

For a column $k,j$, put $B=B_j$, $S=2k+B$. Increasing $a$ by one gives entries in rows $k,j$ and $k-1,j$ of $A_x$,
$$
 r_k=\sqrt{\frac{(k+a+1)(k+a+B+1)}
                 {(S+a+1)(S+a+2)}},\qquad
 s_k=\sqrt{\frac{k(k+B)}{(S+a)(S+a+1)}} .
$$
Omit nonexistent rows throughout. Increasing $B$ by one gives entries at $k,k-1$ in the univariate change,
$$
 u_{k,B}=\sqrt{\frac{(k+B+1)(k+a+B+1)}
                     {(S+a+1)(S+a+2)}},\qquad
 -v_{k,B}=-\sqrt{\frac{k(k+a)}{(S+a)(S+a+1)}} .
$$
These follow by comparing leading coefficients and pairing with lower degrees after multiplication by the extra linear factor. Removable cases at small indices use the continuous values.

For $A_z$ the univariate change of the $j$ polynomial from $h$ to $h+1$ gives two bounded coefficients independent of $c$. The term at $j$ uses the $u,-v$ change just displayed. The term at $j-1$ carries an extra $1-x$ and uses its adjoint with initial exponent $B-1$, giving $u_{k,B-1},-v_{k+1,B-1}$ at $k,k+1$.

For large $D$, replace $r_k,s_k$ by $w=\sqrt{k(k+B)}/S$ and $u,-v$ by $(k+B)/S,-k/S$, also for the indicated neighboring indices. The errors are $O(D^{-1/2})$ before differentiation and $O(D^{-1/2-l})$ after $l$ derivatives in $B$. Indeed the same undifferentiated estimates hold on a complex disk of radius $\epsilon D$ about $B$, by the displayed factors and $k+B\asymp D$, so Cauchy's bound applies.

\newpage

Both entries in an $A_x$ row have derivative approximated by $w^{(l)}$, with $|w^{(l)}|\le C D^{-l} w$. Both entries in a fixed $j$ component of an $A_z$ row have derivative approximated by the same bounded $j$ coefficient times
$$
              (-1)^{l+1}l!\,k/S^{l+1}.
$$
This too is $O(D^{-l}w)$. In the latter assertion $k$ can be either adjacent column index, since shifting by one costs $O(D^{-l-1})$. Each pair of adjacent columns in such a row is exactly the support of a row of $A_x$, except for a possible lone $k=0$ column whose derivative is within the error. Multiplying those $A_x$ rows by the corresponding ratios proves (2), using zero ratio at $k=0$. Bounded degrees are absorbed in $H_l$. The disk estimates apply also to third derivatives. The resulting uniform row and column bounds justify twice differentiating $A$ in operator norm.

## 2.3. Approximating by matrices supported on degree intervals

Write $\|\cdot\|_1,\|\cdot\|_2,\|\cdot\|$ for trace, Hilbert–Schmidt and operator norms. Let $Q_r$ denote the projection on $r\le D<2r$ for dyadic $r=1,2,4,\ldots$, in any of the three spaces. The letter $\delta$ below means some strictly positive constant which may be decreased. All estimates are uniform in the tilt.

Define the bounded relative derivatives
$$
 M=T^{-1/2}T'T^{-1/2},\qquad
 N=T^{-1/2}T''T^{-1/2}.
$$
Indeed $A^{(l)}T^{-1/2}=L_lR+H_l T^{-1/2}$ extends boundedly, by (1) and
$$
       \|Q_r H_l T^{-1/2}\|_2
                       \le C r^{1/2-l}\sqrt{\log(2r)} . \tag{3}
$$
All such identities follow first on the range of $T^{1/2}$ and then by continuity.

\newpage

Decompose $M,N$ into sums $M_r,N_r$ by inserting $Q_r$ between the two factors of each differentiated term of $A^*A$. These pieces are self-adjoint of rank $O(r^2)$. In each keep the terms with $R,L_l$ alone, denoting them by $M_r^0,N_r^0$. Then
$$
\begin{array}{lll}
 \|M_r^0\|\le C/r,&\|M_r^0\|_2\le C,
       &\|M_r-M_r^0\|_2\le Cr^{-\delta},\\
 \|N_r^0\|\le C/r^2,&\|N_r^0\|_1\le C,
       &\|N_r-N_r^0\|_1\le Cr^{-\delta}.
\end{array} \tag{4}
$$
For example the term with $H_2$ costs at most $Cr$ times (3), and $\|Q_r L_1R\|_2\le C$. These bounds also show operator norm convergence of both sums.

We may replace $M_r^0,N_r^0$ by matrices supported on rows and columns in $r/2\le D\le3r$ with the same bounds in (4). Indeed cut $R$ on the input side after the factors $Q_r$ or $Q_rL_l$ on the output side. The parts lost from $Q_rR$, including any fixed enlargement of $Q_r$, have Hilbert–Schmidt norm $O(r^{1-\delta})$. To see this approximate $R$ by
$$
 A\sum_{k=0}^{\lfloor\sqrt r\rfloor}
             4^{-k}\binom{2k}{k}(I-T)^k .
$$
This has bandwidth $O(\sqrt r)$ in degree. It equals $R$ times a scalar multiplier between zero and one which differs from one by $O(r^{-10})$ on $T\ge r^{-1/4}$ by summing a geometric tail. On the low spectrum use intertwining and (1) on the output spaces to bound the squared error by $C r^{2-1/4}\log(2r)$. The claimed replacements follow by taking products. We use the superscript zero for these replacements henceforth.

\newpage

## 2.4. Relative derivatives of the functions of $T$

We include $q=0$ to indicate the logarithm. Put $c_q=\sin(\pi q)/\pi$ for $q=\pm1/2$, $c_0=1$, and
$$
 F_{\lambda,q}=T^{(1-q)/2}(T+\lambda)^{-1},
 \qquad W_\lambda=T(T+\lambda)^{-1}.
$$
In the integrals below use $F=F_{\lambda,q}$. Define
$$
 \begin{aligned}
 U_q(B)&=c_q\int_0^\infty \lambda^q F B F\,d\lambda,\\
 V_q(B,C)&=c_q\int_0^\infty \lambda^q F B W_\lambda C F\,d\lambda .
 \end{aligned}
$$
The first and second derivatives of $T^q$, normalized on both sides by $T^{-q/2}$, are
$$
 U_q(M),\qquad U_q(N)-2V_q(M,M).
$$
At $q=0$ these are the derivatives of $\log T$ without normalization. Indeed use the elementary resolvent integrals of the powers and logarithm and differentiate the inverse. For example the first derivative before normalization has integrand $c_q\lambda^q(T+\lambda)^{-1}T'(T+\lambda)^{-1}$.

The integrals define bounded operators in the weak sense since
$$
 |c_q|\int_0^\infty \lambda^q F^2\,d\lambda =
 \begin{cases}|q| I&q\ne0,\\ I&q=0.\end{cases} \tag{5}
$$
This follows by scalar integration. Thus $U_q$ is contractive in operator and trace norms by Cauchy–Schwarz and duality, and in Hilbert–Schmidt norm by interpolation or in a spectral representation. Also
$$
 \|V_q(B,C)\|_1\le\|B\|_2\|C\|_2
$$
by integrating the product of the Hilbert–Schmidt norms of $FB$ and $CF$.

\newpage

Differentiation may be done on a fixed finite set of coordinate vectors by truncating the resolvent integrals first. Here are details for passage to the limit. For these vectors the spectral integrals of $T^{-1}$ are uniformly bounded by (1). For $0<\lambda<1$ in the unnormalized derivatives we use
$$
 \|T^{1/2}(T+\lambda)^{-1} f\|^2\le\langle f,T^{-1}f\rangle
$$
on both outer factors, together with boundedness of $M,N,W_\lambda$. At infinity use $O(1/\lambda)$ on each outer factor. The same finite-vector integrability for the functions themselves follows from (1) and the scalar integral representations. This justifies both derivatives and their use in the finite determinants.

### Trace cancellation

For trace class $B$ and self-adjoint Hilbert–Schmidt $C$, respectively,
$$
 \begin{aligned}
 \operatorname{tr}(U_p(B)-p U_0(B))&=0,\\
 \operatorname{tr}\left(-2V_p(C,C)-U_p(C)^2+
                      2pV_0(C,C)\right)&=0 .
 \end{aligned} \tag{6}
$$
The first follows from (5). The second is the second derivative of the identity $\log\det T^p=p\operatorname{tr}\log T$ in finite dimensions for a linear perturbation $T+sT^{1/2}CT^{1/2}$. For general $T$, first take $C$ of finite rank and approximate $T$ in norm by positive simple spectral functions bounded below, first cutting off at a fixed positive level. With finitely many spectral projections the span of their images of the range of $C$ reduces all operators and suffices for the trace. At a fixed lower cutoff the convergence follows by ordinary dominated convergence. On removing the cutoff the integrals on compact $\lambda$ intervals converge. The tails in the trace or Hilbert–Schmidt estimates tend to zero by (5) applied to the fixed finite set of vectors, since $T$ has zero kernel. More explicitly make the mass of those vectors below a fixed small spectral level arbitrarily small first, using (5) on that subspace. Above this level the tails are uniformly integrable for all smaller cutoffs. Extend by the displayed norm bounds. We use (6) also in its polarized form.

\newpage

## 2.5. Support estimates after differentiation

For clarity we give the details needed to sum (6) with degree projections inserted. All estimates in this subsection hold for $q=0,\pm1/2$. Put
$$
 I_r=\{r/3\le D\le4r\}.
$$
Support in an interval means support in both indices. The following replacements are possible.

* $U_q(M_r)$ may be replaced by a matrix supported in $I_r$ of norm $O(1/r)$ with Hilbert–Schmidt error $O(r^{-\delta})$.
* $U_q(N_r)$ may be replaced by one supported in $I_r$ of norm $O(1/r^2)$ with trace norm error $O(r^{-\delta})$.
* If $r/16\le s\le16r$, $V_q(M_r,M_s)$ may be replaced by a matrix supported in $I_r\cup I_s$ of norm $O(1/r^2)$ with trace norm error $O(r^{-\delta})$.

Use (4) first. The norm estimates for the images of the superscript-zero pieces follow immediately from (5) and $\|W_\lambda\|\le1$, with Cauchy–Schwarz on the outer factors. We can simply compress these images to the indicated intervals if the stated error estimates hold.

To see this, write $D_r$ for the projection on $r/2\le D\le3r$, and $G_{\lambda,q}=\lambda^{(1+q)/2}F_{\lambda,q}$. Use measure $d\lambda/\lambda$, so $G_{\lambda,q}$ has norm bounded by one. Then
$$
 \int_0^{r^{-1/10}}\|G_{\lambda,q} D_r\|_2^2
                     \,\frac{d\lambda}{\lambda}\le C r^{2-\delta}. \tag{7}
$$
Indeed use (5) on $T<r^{-1/20}$ and (1) to bound the local trace of that projection. At higher spectrum integrate the scalar bound $(\lambda/T)^{1+q}$.

\newpage

For $r^{-1/10}\le\lambda\le r^{10}$ replace $G_{\lambda,q}$ and $W_\lambda$ by polynomials in $T$ of degree $O(\sqrt r)$ with operator norm error $O(r^{-\delta})$. For $W_\lambda$ expand the inverse as a geometric series in $(1-T)/(1+\lambda)$. For $G_{\lambda,q}$ multiply the inverse by an approximation to $T^\gamma$, $\gamma=(1-q)/2\in[1/4,3/4]$. Its binomial series in $1-T$ truncated at $\sqrt r$ has error $O(r^{-\gamma/2})$ since the unsigned coefficients decay as $O(k^{-1-\gamma})$. The extra cost from the scaled inverse is at most $\lambda^{-\gamma}\le r^{\gamma/10}$. Above $r^{10}$ the scalar square decays at least as $\lambda^{-1/2}$.

These estimates prove the replacements. Explicitly, below $r^{-1/10}$ use (7) on one side, (5) on the other and Cauchy–Schwarz in $\lambda$. Each unrestricted outer factor times $D_r$ has integrated squared Hilbert–Schmidt norm $O(r^2)$. The middle product norm is $O(r^{-2})$ for the trace estimates. For the first Hilbert–Schmidt estimate, bound the small-$\lambda$ part of $U_q(M_r^0)$ by duality against any Hilbert–Schmidt unit matrix $B$, using $\int\|G_{\lambda,q}B\|_2^2\,d\lambda/\lambda=O(1)$ on the other side. The middle interval costs at most $O(\log r)$ times the polynomial errors after multiplying by the appropriate rank or square root of rank. Only polynomial terms remain, with the stated supports because $T$ has fixed bandwidth. Finite small $r$ are absorbed in the errors.

\newpage

### Separated degrees

For $s<r/16$ the trace norms of $V_q(M_r,M_s)$ and $V_q(M_s,M_r)$ are summable over the dyadic pairs. The same is true of
$$
          U_q(M_r) J U_q(M_s)
$$
in trace norm with $J=I$ or $P_m$, uniformly in $m$. For the latter assertion, after the first replacement the main pieces have disjoint supports. The error from the larger index costs $O(r^{-\delta})$ in Hilbert–Schmidt norm, to be paired with $O(1)$. For the other error use the trace norm bound $O(s)$ on $U_q(M_s)$ and its replacement, by (4), rank and contractivity, giving cost $O(s/r)$. Taking the smaller of $O(s/r)$ and $O(s^{-\delta})$ gives a summable bound over the pairs.

For $V_q$, first take the superscript-zero term at $r$. Below $r^{-1/10}$ use (7) on that side and (5) on the $s$ side for an $O(r^{-\delta})$ cost. Above $r^{10}$ use the same scalar decay as before. On the intermediate interval replace $W_\lambda$ by the polynomial just given, which cannot bridge the gap in degrees between the two superscript-zero terms. Its error costs $O(r^{-\delta})$ by (5) and the two Hilbert–Schmidt bounds. For the error term at $s$ on this intermediate interval take the smaller of
$$
        C s^{-\delta},\qquad C(\log(2r))s/r .
$$
The latter follows using operator norm on the larger term, trace norm on the smaller and the logarithmic integration length. The error term at $r$ always costs $O(r^{-\delta})$. This proves summability, for example by splitting at $s=\sqrt r$. Swapping the two factors follows by adjunction.

\newpage

## 2.6. Differentiating the centered determinant

Let $E$ be the orthogonal projection onto $T^{p/2}\operatorname{ran}P$. We need
$$
                 \|E-P\|_2\le C m^{1-\delta}. \tag{8}
$$
Indeed approximate $T^{-p/2}$ by a polynomial of degree $\lfloor\sqrt m\rfloor$ in $T$. For $p=1/2$ truncate the binomial series about one. The product with $T^{p/2}$ is between zero and one, and differs from one by $O(m^{-10})$ on $T\ge m^{-1/4}$. For $p=-1/2$ the polynomial error is uniformly $O(m^{-1/8})$. On the degrees below $m-\lceil\sqrt m\rceil$ multiply this approximation by $T^{p/2}$ to obtain vectors in the range of $E$. The summed squared error there is $O(m^{2-\delta})$ by (1) for either sign. The omitted shell has rank $O(m^{3/2})$. This bounds $\|(1-E)P\|_2$ and proves (8) by equal ranks.

The finite determinant derivative and Section 2.4 give
$$
 \begin{aligned}
 K_m''(c,p)={}&\operatorname{tr}E\big(U_p(N)-2V_p(M,M)\big)
         -\operatorname{tr} E U_p(M) E U_p(M)\\
       &-p\operatorname{tr}P\big(U_0(N)-2V_0(M,M)\big).
 \end{aligned} \tag{9}
$$
The projection $E$ enters through the isometry $T^{p/2}P(PT^pP)^{-1/2}$ from $\operatorname{ran}P$. We show that (9) tends to zero and is uniformly bounded, which proves Lemma 1 by Taylor's formula with integral remainder.

\newpage

First replace $E$ by $P$ throughout (9). For an individual fixed piece, the cost tends to zero by strong convergence of both projections to identity. For $E$, the union of its ranges is dense since it corresponds to polynomial density for the weight with the extra factor $(1-y)^p$, a finite measure. Trace class terms and paired Hilbert–Schmidt terms therefore allow passage to the limit.

For a summable bound on the cost at $U_p(N_r)$ and the $V_p$ terms with comparable indices, use Section 2.5. The replacement errors are summable. On the supported main terms the cost is bounded by
$$
 C\min(m^{1-\delta}/r,m^2/r^2)
$$
by (8) and the rank of the projections. For $r\ll m$ improve this by strong approximation on all degrees below $4r$ using the polynomial of Section 2.6 with degree $\lfloor m/2\rfloor$. More explicitly $\|(E-P)P_{4r}\|_2\le C r\sqrt{\log(2r)}\,m^{-\delta}$ if $4r<m/2$, by the proof of (8) with (1) on $P_{4r}$. For comparable indices use the larger of the indices for this bound. The resulting costs sum to $o(1)$ apart from the summable errors, whose contributions tend to zero termwise. The separated $V_p$ terms are summable directly.

For the product of two $U_p(M)$ factors, expand into supported pieces and errors as in Section 2.5. Any pair containing an error is summable in trace norm, even with a contraction inserted between the two pieces. Indeed the separated-degree estimates for errors there use only its norm. Comparable pairs with an error cost $O(r^{-\delta})$ each. For the supported pieces alone let $U$ be their sum. Then $UP$ and $UE$ have Hilbert–Schmidt norm $O(\log(2m))$ by summing the pieces up to $m$ and using $O(m/r)$ above it. The summed Hilbert–Schmidt norm in $(E-P)U$ is $O(m^{-\delta})$ by the degree estimates just given, decreasing $\delta$ if needed. Thus replacing both projections costs $o(1)$.

\newpage

We may now use (6) to complete the proof. After replacing $E$ by $P$, decompose (9) into linear pieces indexed by $r$ and symmetrized quadratic pieces indexed by $r,s$. The corresponding expressions with all projections removed have trace zero, piece by piece, by (6). For fixed indices the projected expressions therefore tend to zero. The separated pairs have a summable bound by Section 2.5. We explain the domination for the remaining indices.

For linear pieces and comparable pairs replace by the supported approximations. The trace errors are $O(r^{-\delta})$ per piece or pair, uniformly whether or not the projections appear, using Hilbert–Schmidt bounds for the two $U_p$ factors. Whenever all supports lie below the degree cutoff the supported expression is identical with and without projections. Whenever all lie above it the supported projected expression vanishes. In either case the original projected trace is bounded by $C r^{-\delta}$. It remains to consider $r$ within fixed factors of $m$, hence only boundedly many dyadic indices.

On those indices the support argument by itself does not suffice. Use the actual polynomial approximations from Sections 2.3 and 2.5 in place of the compressions there. They have bandwidth $O(\sqrt r)$ and the same error estimates. Their operator norms are bounded by the corresponding estimates in (4) times at most $C\log(2r)$, by integrating pointwise on the middle interval. We must control the traces from the part below the cut as well as the band meeting it.

Accordingly, for each such dyadic index split $Q_r$ in Section 2.3 into three subprojections according as $D$ is below $m-m^{3/4}$, within $m^{3/4}$ of $m$, or above $m+m^{3/4}$. The actual cutoff in $D$ is $m+1$, within the middle interval. Equations (4) and (6) continue to hold for these pieces, with uniform constants. In particular (6) applies to the full trace for **each** subpiece and polarized pair. The middle subprojection has rank $O(m^{7/4})$. Its main terms therefore have norms $O(m^{-1/8})$ in Hilbert–Schmidt norm for $M$ and $O(m^{-1/4})$ in trace norm for $N$, giving negligible contributions by Section 2.4.

The other subpieces gain only $O(\sqrt m)$ in support under the polynomial approximations, so their supported expressions are entirely below or above the cut. A product involving both sides vanishes in the polynomial approximation, since no middle polynomial or projection bridges the gap. For two subpieces below, or a linear piece below, use (6) as before. The trace errors tend to zero in all cases. This proves the assertion on (9). All expansions can first be taken with finitely many dyadic indices and then passed to the limit by the operator norm convergence in Section 2.3 and (5), since the external projections are finite rank. This finishes the proof of Lemma 1.

\newpage
# 3. The sum of the single-tilt terms

Use the exponents and degrees of Section 1, in particular $m=n-\sigma-\eta$, $a=\sigma-1/2$ and $b=\eta-1/2$. Let
$$
 C_{a,b}(c)=\partial_c\partial_d\Delta_m(a,b;c,0)
$$
with the $d$ derivative evaluated at zero. This function depends on $n$.

**Lemma 2.** As $n\to\infty$,
$$
               C_{a,1/2}(c)-C_{a,-1/2}(c)
$$
has a finite limit independent of $a,c$, for either $a$ and $|c|\le1/2$. The differences are bounded uniformly in $n,a,c$.

We separate the two coordinates in the basis of Section 2. In one variable let $X$ be the matrix of multiplication by $x$ in the shifted Jacobi basis $p_k^{a,B}$, where $B\ge0$. Write $P_K$ for the first $K+1$ indices. For $s\ge0$ put
$$
 Q_K(B;s)=\partial_B\operatorname{tr}P_K\log(X+s)P_K .
$$
Set $Q_{-1}=0$. Let $\mu_{j,b}$ denote the probability measure of $s=(1-u^2)/u^2$ when $-1<u<1$ has density
$$
       (\ell+1/2)\,\mathsf P_\ell(u)^2,\qquad \ell=2j+\eta ,
$$
where $\mathsf P_\ell$ is the ordinary Legendre polynomial. Indeed the squared normalized polynomial for $t^b dt$ at degree $j$ gives exactly this law under $t=u^2$, by even or odd reflection. Since $\log(1-y)=\log t+\log(x+s)$, the Gram derivative and separation give
$$
 C_{a,b}(c)=\sum_{j=0}^m
        \int Q_{m-j}(2j+1+b+c;s)\,d\mu_{j,b}(s). \tag{10}
$$

\newpage

## 3.1. Bounds and limits at a fixed angular index

For all parameters here,
$$
                         -C\le Q_K(B;s)\le0. \tag{11}
$$
To see this write the univariate Jacobi ensemble on ordered points $0<x_0<\cdots<x_K<1$ with density proportional to
$$
    \prod_{i<j}(x_j-x_i)^2\prod_i x_i^a(1-x_i)^B .
$$
The expected sum of a test over these points equals its compressed multiplication trace, by expanding the squared determinant of orthogonal polynomials. The $B$ derivative is the covariance with the sum of $\log(1-x_i)$. For completeness we justify positive association for this ordered density.

Work on a finite product grid in a truncated interval. Replace each $\log(x_j-x_i)$ in the log density by $\log t$ at $t=x_j-x_i\ge\epsilon$ and its tangent at $\epsilon$ for $t<\epsilon$. This yields strictly positive weights. The ratio of the weights at a higher and a lower last coordinate increases in all other coordinates by concavity of the extended logarithm. Induction on the number of coordinates now gives positive association for increasing tests. Indeed conditional on the last coordinate we have the induction hypothesis. The ratio property and conditional association show that conditional means of increasing tests increase with the last coordinate. Apply the one-variable covariance inequality to those means and add the expected conditional covariance. In one variable one can simply average products of differences over two independent copies. Let $\epsilon$ decrease to zero, pass by Riemann sums on the truncated interval, and then remove the truncation by integrability. This gives the claimed association, including for the logarithms used here.

\newpage

In particular the covariance is nonpositive for any increasing test. Since both $\log(x+s)$ and $\log x-\log(x+s)$ increase, its magnitude is at most that at $s=0$. The latter is minus the mixed derivative of the log Gram determinant $D_K(a,B)$, equal to
$$
                  \sum_{i=0}^K\psi'(K+a+B+2+i)\le C
$$
by the gamma product, where $\psi'$ is trigamma. This proves (11).

Writing $t=1/(1+s)$ gives the additional property
$$
       -Q_K(B;s)=\sum_{l\ge1} d_l t^l,\qquad
                 d_l\ge0,\qquad \sum_l d_l\le C. \tag{12}
$$
Indeed $l d_l$ is the covariance with the sum of $(1-x_i)^l$, now nonnegative. Use the logarithmic series and let $t$ increase to one.

For fixed $B$ and fixed $l$, $d_l$ has a limit as $K\to\infty$ independent of $a,B$. In fact a covariance of sums of two tests in this ensemble is the sum of products of their matrix entries over $i\le K<k$, by twice differentiating the Gram determinant. The polynomial test limits the shifts to $k-i\le l$. Near the cut $X$ tends to the tridiagonal matrix with entries $1/4,1/2,1/4$ by the formulas in Section 2.2. The off-diagonal entries of $\log(1-X)$ at fixed positive shift $k-i$ tend to $-1/(k-i)$.

For this last assertion the exact formula is
$$
 -\frac{p_i^{a,B}(1)}{p_k^{a,B}(1)}
          \frac{2k+a+B+1}{(k-i)(k+i+a+B+1)} .
$$
Differentiate orthogonality in $B$, then differentiate the Jacobi differential equation with eigenvalues $k(k+a+B+1)$ and operator derivative $x\,d/dx$. This gives minus the pairing of $p_i$ and $x p_k'$ divided by the eigenvalue difference. For $B>0$ integration by parts gives that pairing as $B p_i(1)\int p_k(x)x^a(1-x)^{B-1}dx$, since all polynomial terms of degree at most $i$ drop out. Use the inverse moment in Section 2.1 and divide by $p_k(1)$. Continuity covers $B=0$. The ratio tends to one by the Jacobi endpoint formula or the gamma ratios. Thus (12) gives convergence of $Q_K(B;s)$ to a universal function for $s>0$.

\newpage

## 3.2. Changing the angular measure

In the difference in Lemma 2 set $B=2j+1/2+c$, $K=n-\sigma-j$. We may use $\mu_{j,1/2}$ for both measures in (10) at the cost of a term with a universal finite limit. We justify this before estimating the resulting parameter and degree changes.


For $j\ge1$ the difference of the two moments of $t^l$ is bounded uniformly for integers $l\ge1$ by $Cj^{-5/4}$. For $l\le\sqrt j$ compute the moments as diagonal entries of the $2l$th power of the Legendre multiplication matrix for $u$, at indices $2j,2j+1$. On the intervals of indices reached in those powers the two translated matrices differ in norm by $O(j^{-3})$, using the adjacent coefficients $k/\sqrt{4k^2-1}$. The powers differ by $O(l j^{-3})$ by telescoping contractions, enlarging constants for small $j$.

For $l>\sqrt j$ use
$$
 (1-u^2)(\mathsf P_k\mathsf P_{k+1})'
                =(k+1)(\mathsf P_k^2-\mathsf P_{k+1}^2)
$$
with $k=2j$, by the Legendre recurrences. Also
$$
      |\mathsf P_k(u)|^2\le C/(k\sqrt{1-u^2})\qquad (k\ge1).
$$
For example $v(\theta)=\sqrt{\sin\theta}\,\mathsf P_k(\cos\theta)$ solves $v''+qv=0$ with $q=(k+1/2)^2+1/(4\sin^2\theta)$. On the first half interval $v^2+(v')^2/q$ increases to its value at $\pi/2$, of order $1/k$ by the central binomial formulas for the value and derivative at zero. Reflection covers the rest.

Multiply the derivative identity by $u^{2l}$ and integrate by parts. The difference including the normalization factors is bounded by
$$
 \frac Ck\int_0^1\left(l u^{2l-1}\sqrt{1-u^2}
                  +\frac{u^{2l}}{\sqrt{1-u^2}}\right)du
                   \le\frac C{k\sqrt l}.
$$
This proves the moment estimate. By (12) the cost at index $j$ is bounded by a summable sequence. At each fixed index it has a universal limit by Section 3.1. This proves the claimed reduction by dominated convergence.

\newpage

## 3.3. The radial change

It remains to sum the integrals against $\mu_{j,1/2}$ of
$$
      Q_{K-1}(B+1;s)-Q_K(B;s),\qquad
           0\le j\le n-\sigma. \tag{13}
$$
Here $B,K$ are as in Section 3.2. The two parts of (13) are the integral from $B$ to $B+1$ of
$\partial_B^2\operatorname{tr}P_K\log(X+s)P_K$
and minus the $K$th diagonal entry of $\partial_B\log(X+s)$ at $B+1$. We first give uniform bounds.

In a consecutive interval of Jacobi indices, including a possible infinite interval, compress $X$ to those indices and let $L$ be the minimum of $1+k+B$ there. For the compressed matrix, denoted again by $X$, the following operator estimates hold for $s>0$ and $l=1,2$:
$$
 \|\partial_B^l \log(X+s)\|
 \le \frac C{L^l}\left(
 \log(2+1/s)+\frac1{L\sqrt s}
                +\frac{\mathbf1_{l=2}}{L^2 s}\right). \tag{14}
$$
For the proof write $X=C^*C$ using the column restriction of the bidiagonal change $r_k,s_k$ in Section 2.2. For $l=1,2$,
$$
 C^{(l)}=J_l C+E_l,\quad
 \|J_l\|\le C_0 L^{-l},\qquad \|E_l\|\le C_0 L^{-l-1}
$$
for a diagonal $J_l$. Indeed each row has the two entries $r_k,s_{k+1}$ before restriction, and their logarithmic derivatives of order $i=1,2$ differ by $O((1+k+B)^{-i-1})$. This follows by taking the derivatives of the factors in Section 2.2, whose $B$-dependent arguments differ by bounded shifts. Each logarithmic derivative is itself $O((1+k+B)^{-i})$. Use $r_k^{(l)}/r_k$ as the row multiplier.

\newpage

With $R_u=(X+u)^{-1}$ use $\|C R_u^{1/2}\|\le1$ to bound
$$
 \begin{aligned}
 \|R_u^{1/2} X'R_u^{1/2}\|&\le C_0(L^{-1}+L^{-2}u^{-1/2}),\\
 \|R_u^{1/2} X''R_u^{1/2}\|&\le C_0(L^{-2}+L^{-3}u^{-1/2}
                                   +L^{-4}u^{-1}).
 \end{aligned}
$$
For $u\ge1$ one can use $C_0 L^{-l}/u$ instead. Differentiate the logarithm by integrating the negative derivatives of $R_u$ from $s$ to infinity. Two first derivatives in the second order term obey the same bound as a single second derivative for $u\le1$. The extra norm from the outer factors is at most $1/u$. Integration proves (14).

### Using only large radial indices

For the full half-line and fixed $s>0$,
$$
      \sum_{k\ge0}\partial_B^2[\log(X+s)]_{kk}=0 . \tag{15}
$$
First take a polynomial test $(1-X)^l$. The sum through $K$ equals $\partial_B(l d_l)$ in (12). The individual second derivatives are summable, locally uniformly in $B$, since for $k>2l$ one may compress to $k'\ge k/2$ to compute a diagonal entry. There $X^{(i)}$ is bounded by $C(1+k)^{-i}$ for $i=1,2$. The product rule for powers gives a bound $C l^2/(1+k)^2$. For $k\le2l$ use $C l^2$. Thus the derivative of the limiting function $l d_l$ is the sum of the second derivatives. That limit is constant by Section 3.1. This proves (15) for each polynomial test. The bounds grow at most polynomially in $l$ after summation, so the logarithmic series at $t=1/(1+s)<1$ proves (15).

\newpage

For $k\ge n/4$ and $s\ge n^{-9/5}$ one may compute a diagonal entry of either derivative in (14) by first compressing to $k'\ge k/2$, up to an error $O_A(k^{-A})$ for any fixed $A$. Here and below integer endpoints can be rounded inward. We detail the localization since the direct power series at $t$ would give too large a bandwidth at small $s$.

Approximate $\log(x+s)$ up to constants on $[0,1]$ by a polynomial of degree $\lfloor k/3\rfloor$ with exponentially small error on a complex ellipse. More explicitly use $x=(2+w+w^{-1})/4$ and choose $\theta>0$ by $\cosh\theta=1+2s$. Apart from a constant the function is the sum of
$\log(1+e^{-\theta}w)$ and $\log(1+e^{-\theta}/w)$. Truncate at $\lfloor k/3\rfloor$ for a polynomial in $x$. On $|w|=e^{\min(1,\theta)/2}$ the tail is at most
$$
          C(1+s^{-1/2})\exp(-c_0 k\min(1,\sqrt s)).
$$
The ellipse has bounded length and its distance from $[0,1]$ is bounded below by a constant times $\min(1,s)$, from the semiaxes or the sum of distances to the foci. Use the contour formula with resolvents of the two matrices to estimate the first and second parameter derivatives of the error. At worst three resolvents occur, and derivatives of $X$ are uniformly bounded. Thus the exponential dominates all fixed inverse powers of $k$, since $k\sqrt s\ge c_0 k^{1/10}$. The polynomial diagonal entries agree identically by bandwidth. This proves the assertion.

Now $K+B\ge n-1$ in (13). In estimating the second derivative trace use (15) to sum instead over $k>K$. For $k\ge n/4$ the preceding localization allows (14) with $L\asymp k+B+1$. For smaller $k>K$ use the full matrix with $L=1+B\asymp n$. The same estimates apply to the first derivative at $k=K$.

\newpage

Since $\sum_{k>K}(1+k+B)^{-2}=O(1/n)$, for $s\ge n^{-9/5}$ the magnitude of (13) is bounded by
$$
             \frac Cn\left(1+\log(2+1/s)\right). \tag{16}
$$
Indeed $L\sqrt s$ is bounded below in the indicated estimates.

## 3.4. Small $s$ and the limit

Uniformly in $j,b$ the density of $\mu_{j,b}$ at $0<s<1$ is bounded by $C/\sqrt s$ by the Legendre bound in Section 3.2. Thus (16) controls the indicated range and makes its small-$s$ end negligible after summation. We show separately that the entire contribution below $n^{-9/5}$ is $o(1)$.

For $j<n^{4/5}$ this follows from (11) since $n^{4/5}n^{-9/10}\to0$. For all $j$ the range $s<n^{-11/5}$ is likewise negligible. For $j\ge n^{4/5}$ and
$n^{-11/5}\le s<n^{-9/5}$ apply (14) on the full half-line with $L\asymp j$. Bound the trace on $P_K$ by $n+1$ times the operator norm. Integrating against the density bound and summing gives at most a constant times
$$
 \sum_{j\ge n^{4/5}}^{n}
 \left[
 \left(\frac1j+\frac n{j^2}\right)
      \left(n^{-9/10}\log n+\frac{\log n}j\right)
             +\frac{n^{1+11/10}}{j^4}
 \right]=o(1).
$$
This uses the two parts of (13) stated at the start of Section 3.3. All estimates are uniform for the allowed $a,c$.

\newpage

Finally if $j/n\to\rho\in(0,1)$, the quantity in (13) times $n$ has a limit depending only on $\rho,s$ for fixed $s>0$. To see this use the decomposition into first and second derivatives again. At $k/n\to r>0$ and $B/n\to2\rho$, the coefficients of $X$ and its $i$th derivatives scaled by $n^i$, $i=1,2$, have limits depending only on $r,\rho$, by the explicit bidiagonal factors. Bounded index shifts leave these limits unchanged. Thus scaled diagonal derivatives of any fixed polynomial have such limits. Their bounds are uniform even near $k=0$ since $B\asymp n$. Apply the logarithmic series as in (15), with the differentiated powers after scaling bounded by $C_\rho(1+l)^2$. This gives convergence uniformly for $s$ bounded away from zero, including the limit at infinity after derivatives remove the constant. The second derivative trace times $n$ is now a Riemann sum in $k/n$ through $K/n\to1-\rho$. The first derivative term uses $k=K$. This proves the limit assertion, with the same argument on the whole unit segment of $B$ changes.

The laws of $t=1/(1+s)$ for $\mu_{j,1/2}$ converge weakly on $[0,1]$ as $j\to\infty$, since all fixed moments converge by the Legendre recurrence with adjacent coefficients tending to $1/2$. Accordingly the sum of integrals in (13), with a continuous cutoff removing a neighborhood of $s=0$, tends to a universal integral in $\rho$. This follows by bounded convergence for step functions of $\rho$ using (16) and the preceding interior limits. The single possible extra endpoint contributes $o(1)$ with this cutoff. Remove the cutoff using the small-$s$ estimates. Together with Section 3.2 this proves Lemma 2.

\newpage
# 4. The exact constant from the single factors

Use $\mathscr G(s)=\log G_{\rm B}(1+s)$, where $G_{\rm B}$ is the Barnes function. Put
$$
 H=\log(2\pi),\quad U=\mathscr G(-1/2),\quad
 W=\mathscr G(1/2)=U+(H-v)/2,\quad T_*=\zeta'(-2).
$$
We use $U=v/24-(H-v)/4+3Z/2$ and the Barnes asymptotic with remainder $O(s^{-2})$ as in Section 7 of the original note.

The explicit log determinants from the original note are
$$
 \begin{aligned}
 D_k(a,b)={}&\mathscr G(k+1)+\mathscr G(k+a+1)+\mathscr G(k+b+1)\\
 &+\mathscr G(k+a+b+1)-\mathscr G(a)-\mathscr G(b)
                         -\mathscr G(2k+a+b+2),\\
 B(a,b)={}&\sum_{j=0}^m D_j(a,b),\\
 Y(a,b)={}&\sum_{j=0}^m D_{m-j}(a,2j+1+b),\\
 A_m(a,b)={}&B(a,0)-B(a,a)-B(b,b)\\
          &+Y(a,b+a)+Y(b,a+b)-Y(a,b).
 \end{aligned}
$$
We compute the constant by keeping the lower endpoints in the Barnes sums. Set
$$
 \begin{aligned}
 g(s)&=\tfrac12s^2\log s-\tfrac34s^2+\tfrac H2s
                       -\tfrac1{12}\log s+Z,\\
 I(s)&=\tfrac16s^3\log s-\tfrac{11}{36}s^3
               +\tfrac H4s^2-\tfrac1{12}s(\log s-1)+Zs,\\
 E_h(s)&=I(s)/h+g(s)/2+h g'(s)/12 .
 \end{aligned}
$$
Thus $I'=g$ and $\mathscr G(s)=g(s)+O(s^{-2})$.

\newpage

## 4.1. Endpoint bookkeeping

For $h=1,2$ and fixed $t\ge0$ define
$$
 C_h(t)=\lim_{m\to\infty}
 \left(\sum_{j=0}^m \mathscr G(t+hj)-E_h(t+hm)\right).
$$
This exists since $E_h(s)-E_h(s-h)=g(s)+O(s^{-2})$ by Taylor's formula through the term with $g'''$, which cancels. The tail error is $O(m^{-1})$. Also
$$
 C_h(t)-C_h(t+h)=\mathscr G(t),\qquad
 C_1(0)=C_2(0)+C_2(1).
$$
For the second identity split the sum through $2m+1$ into the two parities and expand $E_2(2m)+E_2(2m+1)-E_1(2m+1)=o(1)$.

Here are details of the substitution, also implemented in *expand.py*. For a progression with both endpoints growing use the upper expression $E_h(s_m)$ and subtract $E_h(s_0)-g(s_0)$, with increasing order of arguments. For a fixed lower endpoint use $E_h(s_m)+C_h(s_0)$. A repeated constant is evaluated exactly, and a repeated growing argument contributes $(m+1)g(s_0)$ up to $o(1)$.

Expand at each growing argument using
$$
 \log(An+D)=\log n+\log A+
                 \sum_{l=1}^3\frac{(-1)^{l-1}}{l}
                    \left(\frac D{An}\right)^l+O(n^{-4}).
$$
The terms of positive degree in $n$ sum to the expression in the original note,
$$
 \tfrac83(v-1)n^3+4(v-1)n^2+
       n\left(-\tfrac23\log n+\tfrac53v+8Z-1\right).
$$

\newpage

The order-zero terms apart from the $C_h$'s are
$$
       -19H/12-(\log n)/3+v-2Z-1/6.
$$
For transparency the coefficients of the fixed lower endpoints, summed over the four blocks, are as follows. The column is the initial argument.

| $h$ | $0$ | $1/2$ | $1$ | $3/2$ | $2$ | $5/2$ | $3$ |
|:---:|---:|---:|---:|---:|---:|---:|---:|
| $1$ | $-4$ | $-2$ | $4$ | $-2$ | $-4$ | $0$ | $0$ |
| $2$ | $-2$ | $2$ | $0$ | $0$ | $-2$ | $-2$ | $4$ |

By the two identities above their combined contribution is
$$
                 -8C_2(0)-4C_1(1/2)+4 W. \tag{17}
$$

## 4.2. Evaluating the remaining endpoints

The recurrence of the Barnes function gives
$$
 \sum_{j=0}^m\mathscr G(j)=
          \tfrac12\sum_{k=1}^m (m-k)(m-k+1)\log k .
$$
For $p=0,1,2$ use the differentiated Euler–Maclaurin formula
$$
 \begin{aligned}
 \sum_{k=1}^m k^p\log k={}&-\zeta'(-p)
  +\frac{m^{p+1}}{p+1}\left(\log m-\frac1{p+1}\right)
  +\tfrac12m^p\log m\\
  &+\tfrac1{12}m^{p-1}(p\log m+1)+O(m^{p-3}\log m).
 \end{aligned}
$$
This follows by applying the summation formula to the zeta tail through the fourth derivative, then differentiating the integrable remainder near $-p$. Comparing through order zero with $E_1(m)$ gives
$$
                      C_1(0)=-T_*/2-H/24 .
$$

\newpage

For nonnegative integer or half-integer $u$ use
$$
 \begin{aligned}
 \mathscr G(2u)&=\mathscr G(u-1/2)+2\mathscr G(u)
                              +\mathscr G(u+1/2)+P(u),\\
 P(u)&=2u^2v-uH-2U-(H-v)/2 .
 \end{aligned}
$$
Indeed the equality holds at zero. The increment for $u\mapsto u+1/2$ follows by the gamma duplication formula and the Barnes recurrence.

Sum first over $u=j$, then over $u=j+1/2$ for $0\le j\le m$. Substitute the endpoint expansions of Section 4.1. In the first sum the term with argument $j-1/2$ contributes $U+C_1(1/2)+E_1(m-1/2)+o(1)$. The two comparisons of order-zero terms give, using the value of $C_1(0)$,
$$
 \begin{aligned}
 C_2(0)&=2C_1(1/2)-3H/8-T_*-U+13v/24+3Z/2,\\
 C_2(1)&=2C_1(1/2)-H/2-T_*-2U+7v/12+3Z .
 \end{aligned}
$$
Adding and using $C_2(0)+C_2(1)=C_1(0)$ yields
$$
 \begin{aligned}
 C_1(1/2)&=H/48+3T_*/8-v/16,\\
 C_2(0)&=-H/12-T_*/4+v/8.
 \end{aligned}
$$
Inserting these into (17) gives the order-zero contribution including all endpoints,
$$
              -(\log n)/3+T_*/2-7v/12+4Z-1/6 .
$$
The subtracted expression in the question at $N=2n+1$ has the same positive powers and order-zero contribution $-(\log n)/3+v/6+4Z-1/6$. Thus the difference tends to $T_*/2-3v/4$, as claimed.
