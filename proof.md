# Rotational memory in contact charging

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. New question and partial results for review.

## 1. Why look beyond the mean?

Repeated contacts of an insulating particle can sample different surface regions. Lee and coauthors [1] discuss rotation and the absence of observed saturation in a particle–plate setup. O'Hara and coauthors [2] report saturation in repeated binary collisions with little observed rotation. They caution that a saturation curve does not identify a microscopic mechanism. Models with depleting surface reservoirs also exist [3].

Here we isolate one mechanism: a sphere donates a fixed charge per unit area on **first** contact with an accepting plate. A collision samples a circular cap. Rotation changes its position between collisions. This model has no sign switching, leakage, charging of already spent sites, field feedback or uncertainty in contact size. It is not a fit to either experiment.

In the scaling below, the remaining charge reservoir tends to the same exponential curve as for independent random orientations. Yet we find an extra fluctuation on exactly the scale of the contact overlap noise. It comes from excess sampling of large regions of the sphere. Its covariance and its correlations with measured orientation modes can be calculated.

We ask whether removing this contribution leaves independent Gaussian noise **as a time series**, and give a precise candidate law. Our calculations establish several necessary checks but not that conclusion.

\newpage

## 2. Model and observables

Work on the unit two-sphere with probability area $\sigma=dA/(4\pi)$. A contact at $x$ depletes the closed cap $C_x$ of angular radius $r=2\arcsin h$, hence area fraction $m=h^2$ and chordal radius $2h$. We take $h\downarrow0$.

Let $X_1,X_2,\ldots$ be stationary with $X_1$ uniform and Markov transition
$$
               P=e^{\kappa h\Delta_{S^2}},\qquad \kappa>0
$$
for fixed $\kappa$. The Laplacian has nonpositive spectrum. This is rotational Brownian motion sampled only at contacts, with rotational diffusivity times intercollision interval equal to $\kappa h$. Between contacts no area is depleted. A typical angular step has order $\sqrt h$, larger than a contact radius, but successive orientations are correlated.

For $n=\lfloor t/m\rfloor$ let
$$
 V_h(t)=\sigma\left(S^2\setminus\bigcup_{i=1}^n C_{X_i}\right),\qquad
 Y_h(t)=e^t\frac{V_h(t)-\mathbb E V_h(t)}{h}.                       \tag{1}
$$
The fraction of total possible charge transferred is $1-V_h$. Center by the exact ensemble mean. Replacing it by the limiting exponential need not be harmless at this resolution.

Use any real spherical harmonics $\phi_j$ orthonormal for $\sigma$, omitting constants. Write $\lambda_j=\ell(\ell+1)$ at degree $\ell\ge1$, with $2\ell+1$ modes. Define measured orientation sums
$$
 Z_{h,j}(t)=\sqrt{\kappa\lambda_j/2}\,h^{3/2}
                                \sum_{i=1}^n\phi_j(X_i).
$$
For path convergence interpolate the values of both observables linearly from times $nm$. Empty sums and the initial fluctuations are zero.

\newpage

## 3. Question: a joint fluctuation law

The fractional lens area of two unit disks at separation $x\in[0,2]$ is
$$
 L(x)=\frac{2\arccos(x/2)-x\sqrt{1-x^2/4}}{\pi}.
$$
Set
$$
 H(t)=2\int_0^2 x\{\exp(tL(x))-1-tL(x)\}\,dx .
$$
Let $B_j$ and $W$ be mutually independent standard real Brownian motions. Define
$$
 Y(t)= W(H(t))+
             \frac1\kappa\sum_{j\ge1}\frac{B_j(t)^2-t}{\lambda_j}.     \tag{2}
$$
This defines a continuous process: the series consists of independent centered martingales, and the sum of their terminal variances is finite since
$$
 \sum_j\lambda_j^{-2}=
 \sum_{\ell\ge1}\left(\ell^{-2}-(\ell+1)^{-2}\right)=1.
$$
Use the $L^2$ maximal inequality for tails on any bounded time interval. Also $H$ is continuous nondecreasing.

**Prove or disprove:** for every fixed $\kappa,T>0$ and finite mode set $J$, do the interpolated processes satisfy
$$
 (Y_h,(Z_{h,j})_{j\in J})\ \Longrightarrow\
 (Y,(B_j)_{j\in J})\quad\text{in } C([0,T],\mathbb R^{1+|J|})
                                                               \tag{3}
$$
with the uniform topology? The $B_j$ on the right are the **same** motions as in the series. The time change uses a fixed number of contacts at each observation, not a Poisson number. A negative answer needs a rigorous obstruction to (3); no replacement law is required.

\newpage

## 4. Results offered for review

For fixed $0<s\le t$, we obtain
$$
 \mathbb E V_h(t)=e^{-t}+O(h\log(1/h)),\qquad
 \lim_{h\downarrow0}\mathbb E[Y_h(s)Y_h(t)]=H(s)+2s^2/\kappa^2.      \tag{4}
$$
These calculations use the leading eigenvectors as well as eigenvalues of operators that remove visits to a cap or a pair of caps. One cancellation comes from the zero spatial average of the nonconstant harmonics. A second involves the dependence of a return kernel on the eigenvalue itself.

We also obtain for any fixed finite $J$ and real $\theta\in\mathbb R^J$, writing $Z_h$ for the corresponding vector,
$$
 \lim_{h\downarrow0}
 \frac{\mathbb E[Y_h(t)e^{\theta\cdot Z_h(t)}]}
      {\mathbb E[e^{\theta\cdot Z_h(t)}]}
              =\frac{t^2}{\kappa}\sum_{j\in J}\theta_j^2/\lambda_j.    \tag{5}
$$
The orientation vector at a fixed time converges to a centered Gaussian of covariance $tI$. In any joint one-time subsequential limit over all modes, the conditional mean of the fluctuation given the modes equals the series in (2); see §15. Its variance is exactly the second term of (4).

This leaves the law of the residual unresolved. Knowing a conditional mean and a covariance does not show independence or Gaussianity. In particular we do not assume that all fine-scale overlap events are independent of the coarse orientation field. We also do not establish tightness of the full fluctuation process.

All calculations below can be made at the floor indices in §2. Changing to interpolation changes $Y_h$ by $O_T(h)$ (one cap changes the unscaled fraction by at most $m$), and each fixed mode by $O(h^{3/2})$.

\newpage

## 5. Avoiding a target

Let $K$ be one cap or a union of two, $M=\sigma(K)\le2m$. Use the real $L^2(\sigma)$ inner product and write $1_K$ also for the multiplication operator. Define
$$
 T_K=P^{1/2}(I-1_K)P^{1/2}.
$$
The probability of avoiding $K$ for $n$ consecutive contacts is $\langle1,T_K^n1\rangle$. A change of forbidden region from $K$ to $F$ after $n$ contacts gives $\langle1,T_K^n T_F^k1\rangle$ for a further $k$ contacts. These identities follow by multiplication since $P^{1/2}1=1$.

The operator $T_K$ is positive semidefinite, compact and bounded above by $P$. Its top eigenvalue $\rho_K=1-u_K$ is at least $1-M$ by the constant test. Every other eigenvalue is at most $p_1=e^{-2\kappa h}$ by the min-max principle. For small $h$ this separates a simple leading mode with nonzero constant component. Normalize its eigenvector as $1+g_K$, $\int g_K=0$, and set $a_K=P^{1/2}(1+g_K)$.

Taking the constant and nonconstant components in the eigenvalue equation gives
$$
 u_K=\int_K a_K,\qquad
 (g_K)_j=-\frac{\sqrt{p_j}}{1-u_K-p_j}\int_K\phi_j a_K,
 \qquad p_j=e^{-\kappa h\lambda_j}.
$$
Here $p_1$ denotes the degree-one eigenvalue (enumerate by degree). In particular $a_K=1-R_{u_K}(1_K a_K)$, with the return operator given on the next page. Unless otherwise indicated all integrals on the sphere use $\sigma$.

\newpage

## 6. Return kernel estimates

On the nonconstant modes $R_u$ has coefficients $p_j/(1-u-p_j)$; constants are sent to zero. Write $R=R_0,\ D=R'_0$, and $A_h=1+|\log h|$. Uniformly for $0\le u\le2m$, the suprema of the **kernels** satisfy
$$
 \|R_u\|_\infty=O(A_h/h),\quad
 \|R'_u\|_\infty=O(h^{-2}),\quad
 \|R''_u\|_\infty=O(h^{-3}).
$$
Indeed the spherical addition formula bounds each degree sum by $2\ell+1$ since $\sigma$ is normalized. For $\kappa h\lambda_j\le1$ the denominator is bounded below by a constant times $h\lambda_j$ and the first sum costs a harmonic series. For larger degrees use the Gaussian tail $\sum_\ell(2\ell+1)e^{-\kappa h\ell(\ell+1)}=O(1/h)$. Constants in estimates may depend on $\kappa$.

Let $G$ be the mean-zero Green kernel with coefficients $1/\lambda_j$ on nonconstant modes and let $D_*$ have coefficients $1/\lambda_j^2$. Then
$$
 hR\longrightarrow G/\kappa\ \text{in }L^2(\sigma\otimes\sigma),
 \qquad h^2D\longrightarrow D_*/\kappa^2\ \text{uniformly}.          \tag{6}
$$
For the first use $h/(e^{\kappa h\lambda_j}-1)\le1/(\kappa\lambda_j)$ and square summability. For the second use
$h^2p_j/(1-p_j)^2\le1/(\kappa\lambda_j)^2$ and the addition formula again. In particular $D_*$ is continuous with diagonal one, and $\iint G^2=1$.

\newpage

## 7. Eigenvalue to second order on the time scale

For a kernel $F$ write $I_K(F)=\int_{K^2} F$, and put
$$
 J_K=\int_K\left(\int_K R(v,w)\,d\sigma(w)\right)^2 d\sigma(v).
$$
Uniformly for one or two caps,
$$
 \begin{aligned}
 u_K &= M-I_K(R)-M I_K(D)+J_K+O(h^5 A_h^3),\\
 \log\rho_K &=-M+I_K(R)+M I_K(D)-J_K-M^2/2+O(h^5 A_h^3).
 \end{aligned}                                                    \tag{7}
$$
To see this, the sup norm of $R_{u_K}1_K$ as a map on bounded functions is $O(M A_h/h)=O(hA_h)$. Expand the trace equation of §5 by a Neumann series through two return kernels and integrate on $K$. The omitted terms are $O(M(hA_h)^3)$, and $a_K=1+O(hA_h)$, hence $u_K=M+O(h^3 A_h)$. In the linear return term replace $R_{u_K}$ by $R+M D$. The integrated error is bounded by
$$
 C M^2\{h^3 A_h h^{-2}+h^4 h^{-3}\}.
$$
In the two-kernel term replacing both by $R$ costs $O(M^3 A_h/h)$ since the sup kernel change is $O(1)$. Symmetry gives $J_K$. This proves the first line, and Taylor expansion proves the second.

The same coefficient formula in §5 gives
$$
 \langle g_K,g_F\rangle
       =\int_{K\times F} D+O(h^3 A_h).                             \tag{8}
$$
Indeed the product kernel has denominators $1-u_K-p_j$ and $1-u_F-p_j$ instead of two copies of $1-p_j$. Its difference from $D$ is $O(h^2h^{-3})$ in supremum. Replace both factors $a$ by one using the preceding bound.

\newpage

## 8. Keeping the number of contacts fixed

Let $A=C_x,\ F=C_y,\ K=A\cup F$ and write $n=\lfloor s/m\rfloor,\ N=\lfloor t/m\rfloor$ with fixed $0<s\le t$. Denote the one-cap avoidance probability for $n$ contacts by $q_n$, independent of center. By §5,
$$
 q_n=\rho_A^n/(1+\|g_A\|^2)+O(e^{-c/h})
                  =e^{-s}(1+O(h A_h)).
$$
The constant $c>0$ here and below may depend on fixed positive times or their positive differences. This proves the mean in (4).

Write $Q_{xy}$ for avoidance of $A$ through $n$ and $F$ through $N$. By Fubini the covariance of the two uncovered fractions divided by $q_n q_N$ is
$$
                   \iint\big(Q_{xy}/(q_n q_N)-1\big).
$$
For $s<t$ the joint probability equals
$$
 \rho_K^n \rho_F^{N-n}\,
 \frac{1+\langle g_K,g_F\rangle}
      {(1+\|g_K\|^2)(1+\|g_F\|^2)}+O(e^{-c/h}).
$$
For equal times use just $\rho_K^n/(1+\|g_K\|^2)$ with the same error order. These follow by spectral projection in each block, with the error bounded by powers of $p_1$. All leading probabilities are bounded away from zero at fixed times, by (7)–(8).

Consequently the log of the ratio has time-dependent part $n(\log\rho_K-2\log\rho_A)$ and an endpoint correction. The term $-M^2/2$ in (7) is essential. Even without memory it produces a negative covariance between the survival indicators of two disjoint patches.

\newpage

## 9. Disjoint pairs: terms before averaging

Use a bar for the average of a kernel on $C_x\times C_y$, with divisor $m^2$. In this section suppose $d(x,y)>2r$, with $d$ geodesic distance. Define $d_0=\overline D(x,x)$, independent of $x$. Then (7)–(8) give
$$
\begin{aligned}
 \log(Q_{xy}/(q_n q_N))={}&2s m\overline R(x,y)-s m\\
 &+s m^2(2d_0+4\overline D(x,y))\\
 &-(s/m)(J_K-2J_A)-b m^2\overline D(x,y)
       +O(h^3 A_h^3),
\end{aligned}\tag{9}
$$
where $b=1$ for $s<t$ and $2$ for $s=t$. In particular the only term possibly larger than $O(h^2 A_h^2)$ is the first, of order $O(h A_h)$.

For the endpoint term at distinct times use
$\langle g_K,g_F\rangle-\|g_K\|^2+\|g_F\|^2$, which by (8) reduces to $-m^2\overline D(x,y)$ up to the stated error. At equal times use $2\|g_A\|^2-\|g_K\|^2$ instead. In the time part the linear terms in $M$ cancel. The term $M I_K(D)$ contributes $m^3(2d_0+4\overline D(x,y))$ before multiplying by $n$. Replacing $n$ by $s/m$ costs $O(h^3 A_h)$ after cancellation.

Exponentiating (9) adds just $2s^2m^2\overline R(x,y)^2$ at the required accuracy. Before taking averages it would be incorrect to retain this square but drop either the eigenvalue derivative or the two-return term.

\newpage

## 10. Two cancellations

In the arithmetic of (9) extend the disjoint formulas to all $x,y$ by counting the two caps **with multiplicity**, even in integrals defining $J_K$. This changes the integral over disjoint pairs by $O(m h A_h)=o(m)$ when the extra region is included: the extra pairs have measure $O(m)$ and all extended terms are $O(h A_h)$. Their actual joint probabilities will be treated separately.

Both $\overline R$ and $\overline D$ have zero integral by removal of the constant mode. If $S_h$ denotes cap averaging on the sphere, then
$$
 h^2 d_0\to\kappa^{-2},\qquad
 h^2\iint\overline R^2\to\kappa^{-2},\qquad
 h^2\iint (R S_h)^2\to\kappa^{-2}.
$$
Here the square in the last integral is of kernel values. This follows from (6): $S_h$ is a self-adjoint contraction tending strongly to the identity, first on continuous functions then by density, and $\overline R=S_h R S_h$ as kernels.

For the remaining term put $f_x(v)=\int_{C_x}R(v,w)\,d\sigma(w)$. The difference $J_K-J_A-J_F$ consists of integrals over $A$ of $2f_x f_y+f_y^2$ and the swapped terms over $F$. For fixed $v$ the average of $f_y(v)$ over $y$ vanishes. Also $v\in C_x$ has probability $m$ for uniform $x$. Hence
$$
         \iint (J_K-2J_A)=2m^3\iint (R S_h)^2 .
$$
After division by $m$, the terms $2s m^2d_0$ and $-(s/m)(J_K-2J_A)$ cancel in the limit. The disjoint region contributes $-s+2s^2/\kappa^2$ to the normalized covariance divided by $m$.

\newpage

## 11. Overlap supplies the other variance

For $d(x,y)\le 2r$ put $x_0=d(x,y)/r$. The intersection area fraction divided by $m$ tends to $L(x_0)$ for fixed $x_0\in[0,2]$. For instance, in normal coordinates about the first point divided by $r$ the area element tends to the Euclidean one after removing its constant scale. The indicators converge off the two bounding circles, and the integration region stays bounded.

Now (7)–(8) with the **actual union** give
$$
 \frac{Q_{xy}}{q_n q_N}\longrightarrow \exp(sL(x_0)).
$$
The ratio is uniformly bounded. The separation measure divided by $m$ is $r\sin(r x_0)\,dx_0/(2m)$, tending to $2x_0\,dx_0$. By dominated convergence the overlap part after division by $m$ contributes
$$
               2\int_0^2 x(\exp(sL(x))-1)\,dx .
$$
Convolution of two unit disk indicators gives $2\int_0^2 xL(x)\,dx=1$: the integral of their overlap area over all translations is $\pi^2$. Thus the $-s$ from §10 removes precisely the linear term. Multiplication by $e^{s+t}q_n q_N\to1$ proves (4). For $s=0$ both sides of the covariance formula vanish.

For independent uniform contacts the disjoint ratio is exactly
$$
       [(1-2m)/(1-m)^2]^n .
$$
Repeating the overlap argument gives just $H(s)$ in (4). The one-time independent variance agrees with the flat binomial calculation [4, Thm 2.3] after unit conversion. The term $2s^2/\kappa^2$ in our formula comes from nonoverlapping test caps, even though the microscopic mechanism only recognizes first contact.

\newpage

## 12. Exponentially weighting measured orientations

Fix $t>0$, a finite $J$ and $\theta\in\mathbb R^J$ as in (5). Put
$$
 f=\sum_{j\in J}\theta_j\sqrt{\kappa\lambda_j/2}\,\phi_j,\qquad
 v=h^{3/2}f,\qquad A=P^{1/2}e^vP^{1/2}.
$$
The moment generating function is $\langle1,A^n1\rangle$. The perturbation from $P$ is $O(h^{3/2})$ on $L^2$. By the spectral gap of order $h$, the top eigenvalue $\rho$ is simple and a unit eigenvector $\psi$ satisfies $\|\psi-1\|_2=O(\sqrt h)$, choosing the positive sign. This bound follows by projecting off constants and inverting $\rho-P$ there. The rest of the spectrum is below $\rho(1-c h)$ for some $c>0$.

We need an expansion of $z=P^{1/2}\psi$ in sup norm. Normalize temporarily to mean one. From $\rho z=P(e^v z)$, its nonconstant part satisfies
$$
 z-1=(\rho-P)^{-1}_{\perp} P[(e^v-1)z].
$$
The projected multiplier on the right has the $O(A_h/h)$ kernel bound of §6, since $|\rho-1|=O(h^{3/2})$. Acting on the leading input $h^{3/2} f$ gives $\sqrt h\,F+O(h)$ uniformly, where
$$
                  F=\sum_{j\in J}\frac{f_j}{\kappa\lambda_j}\phi_j .
$$
The remaining map is a contraction of size $O(\sqrt h A_h)$ on bounded functions, plus the constant-input Taylor error $O(h^2 A_h)$. Thus $z=1+\sqrt h F+O(h A_h)$ uniformly. The same expansion holds with unit eigenvector normalization since $\langle1,\psi\rangle=1-O(h)$.

\newpage

## 13. Removing one cap after the tilt

Taking means before changing normalization in §12 gives
$$
 \rho-1=h^2\langle f,F\rangle+o(h^2)=h^2|\theta|^2/2+o(h^2).
$$
Consequently $\mathbb E e^{\theta\cdot Z_h(t)}\to e^{t|\theta|^2/2}$ by spectral projection, proving the fixed-time Gaussian assertion by the moment generating function criterion.

Write $B=e^{v/2}P^{1/2}/\sqrt\rho$, so $A_0=B^*B=A/\rho$ has top eigenpair $(1,\psi)$. Put $b=B\psi$,
$$
              b^2=1+2\sqrt h F+O(h A_h),\qquad \int b^2=1.
$$
For $K=C_x$, the normalized killed operator is $A_0-B^*1_K B$. Its top eigenvalue is $1-u$, $0\le u\le\int_K b^2\le2m$, and its remaining spectrum is below $1-ch$. Normalize the top vector to $\psi+g$, $g\perp\psi$. Just as in §5,
$$
 a=B(\psi+g)=b-\mathcal R_u(1_K a),\quad u=\int_K ba,\quad
 \mathcal R_u=B[(1-u)I-A_0]^{-1}_{\psi^\perp}B^* .
$$

Uniformly in $u$ the kernel difference $\mathcal R_u-R$ is $O(A_h/\sqrt h)$. Here are details. Let $\Pi_\psi$ project onto $\psi$, and $\Pi$ onto constants. Compare
$$
 D_0=I-P+h\Pi,\quad D_1=(1-u)I-A_0+h\Pi_\psi .
$$
Their difference is $O(h^{3/2})$ on $L^2$ because $\|\Pi_\psi-\Pi\|=O(\sqrt h)$. As $D_0\ge c'h I$, the difference in the metric of $D_0$ is $O(\sqrt h)$.

\newpage

## 14. Stability of the return correction

Inverting the comparison gives
$\|D_0^{1/2}(D_1^{-1}-D_0^{-1})D_0^{1/2}\|=O(\sqrt h)$.
The squared $L^2$ norm of each row of $P^{1/2}D_0^{-1/2}$ is $1/h+R(x,x)=O(A_h/h)$. Sandwiching yields the claimed kernel error. The outer multiplications in $B$ differ from one by $O(h^{3/2})$ and contribute less. Finally we subtract the top kernels $b(x)b(y)/(h-u)$ and $1/h$ respectively; their difference is $O(1/\sqrt h)$.

The sup norm Neumann expansion for $a$ now gives
$$
 u=\int_K b^2-I_K(R)+o(h^3).
$$
Indeed the two-return remainder is $O(h^4 A_h^2)$ and replacing the first kernel and both $b$ factors costs $O(h^{7/2} A_h)$. The error is uniform in center. The projected eigenvector equation gives
$g=-[(1-u)I-A_0]^{-1}_{\psi^\perp}B^*1_K a$.
Its squared norm is at most
$$
 \frac{C}{h}\langle 1_K a,\mathcal R_u 1_K a\rangle=O(h^2 A_h)
$$
by the gap and kernel bound. Thus $\langle1,g\rangle=O(h^{3/2}\sqrt{A_h})$ by orthogonality to $\psi$.

The top projection factor in the ratio of tilted avoidance to tilted total weight is therefore
$$
 \frac{\langle1,\psi+g\rangle^2}{(1+\|g\|^2)\langle1,\psi\rangle^2}
 =1+o(h).
$$
All other projected contributions are exponentially small on this time scale. This accuracy is required: convergence of the prefactor to one alone would not justify (5).

\newpage

## 15. Recovering the quadratic part from the data

Put $\delta_x=m^{-1}\int_{C_x}b^2-1$. Then $\int \delta_x=0$ exactly and $\delta_x/\sqrt h\to2F(x)$ uniformly by §13. By §14, tilted avoidance of $C_x$, divided by the ordinary $q_n$, is
$$
                \exp(-t\delta_x)+o(h)
$$
uniformly, since the term $I_K(R)$ agrees in both losses and $n=t/m+O(1)$. Integrating in $x$ cancels the linear term. After division by $h$ the excess ratio tends to
$$
                 2t^2\int F^2=\frac{t^2}{\kappa}
                                        \sum_{j\in J}\theta_j^2/\lambda_j.
$$
This proves (5) since $e^t q_n\to1$. Interpolation leaves the result unchanged by the deterministic bounds in §4, Cauchy–Schwarz and the exponential moment estimates of §13.

At a fixed time the countable vector of modes together with $Y_h$ is tight in product topology by coordinate tightness. Take a subsequential limit $(Z,Y_*)$. The $Z_j$ are independent $N(0,t)$ variables. Equation (5) passes to the limit: products $Y_h e^{\theta\cdot Z_h}$ are bounded in $L^{4/3}$ by (4) and the exponential bound at $4\theta$.

By uniqueness of finite-dimensional Laplace transforms of finite signed measures,
$$
 \mathbb E[Y_*\mid (Z_j)_{j\in J}]
        =\sum_{j\in J}(Z_j^2-t)/(\kappa\lambda_j)
$$
since the right side has the required tilted expectation. The limit variable has finite second moment by lower semicontinuity. Increasing $J$ to all modes gives the conditional mean assertion by $L^2$ martingale convergence. This argument does **not** assume convergence of second moments to the second moment of the limit.

\newpage

## 16. Two independent numerical checks

**Path sampling.** The C++ sampler draws $X_1$ uniformly. At each step it samples the cosine of the angle from the previous point by tabulating
$$
 \Pr(\cos\vartheta\ge u)=\tfrac12\left(1-u+
 \sum_{\ell\ge1} e^{-\kappa h\ell(\ell+1)}
                   (P_{\ell-1}(u)-P_{\ell+1}(u))\right),
$$
with $P_\ell$ Legendre polynomials. This follows by integrating the addition formula. It interpolates the truncated CDF and chooses uniform azimuth. The one-step mean dot product should be $e^{-2\kappa h}$. The code checks its sampled value. For each path two independent sets of uniform test points estimate the uncovered fraction. Products across sets remove the area sampling variance, including in the two-time check. A cell search is tested against all dot products for the first two paths in each run.

**Integral operator.** A separate Python program uses Gauss–Legendre quadrature on the target itself. For one cap it integrates the axisymmetric kernel; for two, it uses reflection across their bisector and across the plane of the centers. Each quadrant of the union is part of one cap. At radial angle $a$ from its center the allowed azimuth toward the other center starts at $\arccos(\tan(d/2)/\tan a)$ when $a>d/2$, and zero otherwise; the upper endpoint is $\pi$.

The program solves the equation of §5 on these nodes, iterates the scalar loss, and retains the leading projections in §8. It integrates the ratio over separation $d$. No small-$h$ expansion of the loss or variance is used. Projection errors decay exponentially in $1/h$ asymptotically; no finite-run enclosure for truncation or quadrature is claimed.

\newpage

## 17. Finite-size comparison

Use $\kappa=1$, $M_0=1/h$ and $M_0^2$ contacts. Compare
$$
 C=\operatorname{Cov}(Y_h(1/2),Y_h(1)),\quad
 V=\operatorname{Var}(Y_h(1)),\quad
 D_1=\operatorname{Cov}\left(Y_h(1),\sum_{\deg j=1} Z_{h,j}(1)^2\right).
$$
The limit of $D_1$ is 3 by §15: the projection coefficient is $1/2$ for three modes, each square of variance 2. The expectation passes to subsequential limits by the same uniform integrability argument, using polynomial instead of exponential weights.

| $M_0$ | Path $C$ | Integral $C$ | Path $V$ | Integral $V$ | Path $D_1$ |
|---:|---:|---:|---:|---:|---:|
| 24 | .387 | .391 | 1.649 | 1.634 | 2.451 |
| 48 | .448 | .453 | 1.844 | 1.877 | 2.610 |
| 96 | .479 | .497 | 2.017 | 2.040 | 2.776 |
| 384 | | .541 | | 2.203 | |
| Limit | .563 | .563 | 2.282 | 2.282 | 3 |

The path columns use 12,000 trials per row. Estimated standard errors using 40 batches range from .010 to .016 for $C$, .034 to .042 for $V$, and .056 to .068 for $D_1$. Two integral resolutions differ by less than .0001 for $C,V$. These are diagnostics, not rigorous errors.

For independent contacts at $M_0=48$, path estimates are .0638 and .2834 for $C,V$ (standard errors .0041, .0085); the independent limits are .06347 and .28243. Dropping the fixed-count correction adds .5 and 1 to those limits. All of these checks concern moments, not the asserted path law.

\newpage

## 18. Sources and distinctions

[1] V. Lee, N. M. James, S. R. Waitukaitis and H. M. Jaeger, [Collisional charging of individual submillimeter particles](https://doi.org/10.1103/PhysRevMaterials.2.035602), [preprint](https://arxiv.org/abs/1801.09278). See the rotation and contact-area discussion following Fig. 2 and Appendix C.

[2] T. F. O'Hara, A. C. Barnes, J. W. E. Drewitt, N. Croll Dawes and K. L. Aplin, [It takes two to tribo](https://doi.org/10.1103/p9zp-hf26), Phys. Rev. E **114**, 045409 (2026), especially Fig. 7 and p. 045409-9 on rotation. We refer to the published discussion; the [preprint](https://arxiv.org/abs/2608.05083v1) differs.

[3] H. Grosshans et al., [Unifying same- and different-material particle charging through stochastic scaling](https://doi.org/10.1103/k45s-g74h), [preprint](https://arxiv.org/abs/2505.23775v3). Related depletion mechanism, different stochastic model.

[4] L. Goldstein and M. D. Penrose, [Normal approximation for coverage models over binomial point processes](https://doi.org/10.1214/09-AAP634), [Thm 2.3](https://arxiv.org/abs/0812.3084). Independent centers on a flat torus. With their $\pi\rho^2=t$ in two dimensions, $e^{2t}g_V(\rho)/t=H(t)$.

[5] P. S. Dey and D. Kim, [Fluctuation results for size of the vacant set for random walks on discrete torus](https://doi.org/10.30757/ALEA.v22-08), Thms 1.2–1.3. Related use of hitting probabilities and Green kernels, for lattice walks in dimensions at least three.

[6] I. Chavel, E. Feldman and J. Rosen, [Fluctuations of the Wiener sausage for surfaces](https://doi.org/10.1214/aop/1176990537). The abstract concerns area along a continuous path and renormalized self-intersections. Here contacts are isolated observations in a simultaneous shrinking-cap and changing-step limit.

We did not find the joint question (3) posed or resolved in these sources. This is a new proposal, not an attribution of that conjecture to any of them.
