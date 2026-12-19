# Nonlinear stability of spherical Einstein–Vlasov equilibria at small central redshift

## 1. Stability theorem and equations

**Theorem 1.** For every profile $\Phi$ vanishing on $(-∞,0]$, of class $C^2$ with $\Phi'>0$ on $(0,∞)$, and satisfying
$$
 \Phi(\eta)=C_\Phi\eta^k+O(\eta^{k+\delta})\quad(\eta\downarrow0),
 \qquad C_\Phi,\delta>0,\qquad 0<k<3/2,
$$
consider the compact isotropic equilibria of the asymptotically flat Einstein–Vlasov system with $G=c=1$ and unit particle rest mass,
$$
 f_\kappa(x,v)=\Phi(1-E/E_0),\quad
 \gamma=\sqrt{1+|v|^2},\quad E=a_0(r)\gamma,\quad
 a_0(r)=e^{\mu_\kappa(r)},\quad r=|x|,\quad
 0<E_0<1,\quad \kappa=\log E_0-\mu_\kappa(0).
$$
There exists $\kappa_*>0$ such that for every $0<\kappa\le\kappa_*$, every compact phase-space neighborhood $K$ of $\operatorname{supp}f_\kappa$ and every $\varepsilon>0$, there exists $\delta_{\mathrm{in}}>0$ with the following property. Every regular, spherically symmetric, nonnegative, constraint-compatible initial datum $f(0)\in C^1_c(\mathbb R^6)$ supported in $K$ with
$$
 \|f(0)-f_\kappa\|_{∞}<\delta_{\mathrm{in}}
$$
has a unique global regular evolution for all $t\in\mathbb R$ in Schwarzschild coordinates, with
$$
 \sup_{t\in\mathbb R}\iint_{\mathbb R^6}
 \sqrt{1+|v|^2}\,|f(t,x,v)-f_\kappa(x,v)|\,dx\,dv <\varepsilon,
 \qquad
 \sup_{\substack{t\in\mathbb R\\r>0}}
 \frac{2|m(t,r)-m_\kappa(r)|}{r}<\varepsilon .
$$

**Corollary 1 (PC-2442).** The same conclusion applies to the subclass satisfying
$$
 \iint e^{\lambda(0,r)}\chi(f(0),L)\,dx\,dv
 =\iint e^{\lambda_\kappa(r)}\chi(f_\kappa,L)\,dx\,dv,
 \qquad L=|x\times v|^2,
$$
for every smooth $\chi$ with $\chi(0,L)=0$. Indeed, Theorem 1 imposes no Casimir equality.

The $C^2$ hypothesis on $\Phi$ applies only on the positive side of the cutoff. Only the perturbed data must be globally $C^1_c$. The reference distribution is continuous and stationary along the static characteristics by conservation of the Killing energy $E$. Appendix A shows that for $k\le1$ the equal-Casimir subclass is empty in this regularity class, whereas the data in Theorem 1 approximate the star for every allowed $k$.

### Geometry, transport and local theory

Write the metric as $-e^{2\mu}dt^2+e^{2\lambda}dr^2+r^2d\Omega^2$, with the unit sphere metric $d\Omega^2$, regular center $\lambda(t,0)=0$ and $\lambda,\mu\to0$ at spatial infinity. Use local momentum $v$, radial component $w=x\cdot v/r$ for $r>0$, and $dV=4\pi r^2\,dr$. Spherical symmetry means invariance under simultaneous rotations of $x,v$. Define
$$
 \rho=\int\gamma f\,dv,\quad j=\int w f\,dv,\quad
 p=\int\frac{w^2}{\gamma} f\,dv,\quad
 p_T=\frac12\int\frac{L}{r^2\gamma} f\,dv,\quad
 m(t,r)=\int_0^r\rho(t,z)\,4\pi z^2\,dz,\quad M=m(t,∞).
$$
Thus $|j|\le\rho$ and $0\le p+2p_T\le\rho$. Throughout, including in Appendix A, use
$$
 s=e^{-\lambda}=\sqrt{1-2m/r},\qquad b=e^{\mu-\lambda}.
$$
A subscript $\kappa$ denotes the corresponding static quantity. The field and transport equations are
$$
 \begin{aligned}
 \mu_r&=s^{-2}(m/r^2+4\pi rp),&
 \lambda_t&=-4\pi r e^{\mu+\lambda}j,&
 (\mu+\lambda)_r&=4\pi r s^{-2}(\rho+p),\\
 \partial_t f+Z\cdot\nabla_{x,v} f&=0,&
 Z&=\left(bv/\gamma,-(\lambda_t w+b\mu_r\gamma)x/r\right).
 \end{aligned}
$$
At the center use the regular Cartesian extension. The force is radial and the spatial velocity parallel to $v$, so $L$ is constant along characteristics. As $\mu\le0\le\lambda$, the spatial support expands by at most the elapsed time.

For the static problem set $y=\log E_0-\mu_\kappa$, and define
$$
 g(y)=\int\gamma\Phi(1-e^{-y}\gamma)\,dv,\qquad
 p_{\rm iso}(y)=\frac13\int\frac{|v|^2}{\gamma}\Phi(1-e^{-y}\gamma)\,dv .
$$
Both vanish for $y\le0$. Isotropy gives $\rho_\kappa=g(y)$ and $p_\kappa=p_{\rm iso}(y)$. The static equations are
$$
 m_\kappa'=4\pi r^2g(y),\qquad
 -y'=\frac{m_\kappa/r^2+4\pi r p_{\rm iso}(y)}{1-2m_\kappa/r},
 \qquad m_\kappa(0)=0,\quad y(0)=\kappa .
$$

We use the regular local theory of Rein and Rendall (DOI 10.1007/BF02096962, Theorems 3.1–3.2, with the correction DOI 10.1007/BF02099559, p. 478). See also Rein, Rendall and Schaeffer (arXiv:gr-qc/9306020, §2). For nonnegative spherical $C^1_c$ data with $2m(0,r)<r$ for every $r>0$, the regular asymptotically flat constraints determine the metric and there is a unique maximal regular solution forward in time. If the maximal time is finite and the momentum support is bounded throughout that interval, the solution extends past the endpoint. The Cartesian characteristic flow is continuous and transports the initial support. This criterion requires no vacuum near the center.

### Structure of the proof

We first obtain a radial inequality for the star and then control the nonlinear gravitational term by a convex defect $\mathcal B$ and the square of the ADM mass difference. This estimate requires a fixed bound on momentum. The characteristic argument supplies that bound using the same defect through the weighted error
$$
 D(f)=\iint\gamma|f-f_\kappa|\,dx\,dv .
$$
We improve both bounds on the same time interval. To distinguish the initial set from a scalar multiplier below, write $\mathcal K=K$ for the compact neighborhood in Theorem 1 throughout the proof.

## 2. The static limit and the radial comparison

### Response at the cutoff

Set $n=k+3/2\in(3/2,3)$, $\nu=\min(1,\delta)$ and $c_g=4\pi\sqrt2\,C_\Phi\,\mathrm B(k+1,3/2)$, where $\mathrm B$ is the beta function. As $y\downarrow0$,
$$
 \begin{aligned}
 g(y)&=c_g y^n(1+O(y^\nu)),\\
 g'(y)&=n c_g y^{n-1}(1+O(y^\nu)),\\
 p_{\rm iso}(y)&=\frac{c_g}{n+1}y^{n+1}(1+O(y^\nu)).
 \end{aligned}\tag{1}
$$
Indeed, put $h=1-e^{-y}$ and $u=1-(1-h)\gamma$. Using $dv=4\pi\gamma\sqrt{\gamma^2-1}\,d\gamma$ for isotropic integrands gives
$$
 \begin{aligned}
 g(y)&=\int_0^h A(h,u)(h-u)^{1/2}\Phi(u)\,du,
 &A(h,u)&=\frac{4\pi(1-u)^2\sqrt{2-u-h}}{(1-h)^4},\\
 p_{\rm iso}(y)&=\frac{4\pi}{3(1-h)^4}
 \int_0^h(2-u-h)^{3/2}(h-u)^{3/2}\Phi(u)\,du .
 \end{aligned}
$$
Both $A$ and $A_h$ are bounded for $0\le u\le h\le h_0<1$. Integrate the derivative of $A(z,u)\sqrt{z-u}$ from $u$ to $h$ before interchanging the order of integration. The absolute double integral is bounded by
$$
 C\int_0^h\int_0^z u^k\big((z-u)^{-1/2}+(z-u)^{1/2}\big)\,du\,dz<∞ .
$$
After the interchange, substitution $u=zt$ shows continuity of the inner integral for positive $z$ by domination, and convergence to zero at $z=0$. The fundamental theorem thus differentiates the density pointwise. The term from $A_h$ is $O(h^n)$. The singular term contributes the beta factor
$\tfrac12\mathrm B(k+1,1/2)=n\mathrm B(k+1,3/2)$, with error $O(h^{n-1+\nu})$. The same substitution in the undifferentiated integrals and $dh/dy=1-h$ give (1). In particular $g$ is $C^1$ through vacuum, $g'(0)=0$, and $g'>0$ for small positive $y$. The pressure kernel likewise gives a continuous first derivative. No derivative estimate on the remainder in $\Phi$ is needed.

### Scaling and the surface

Following the small-redshift scaling (see Rein, arXiv:2305.02098, Proposition 5.3), put
$$
 \ell=(4\pi c_g\kappa^{n-1})^{-1/2},\quad r=\ell\xi,\quad
 y=\kappa Y_\kappa(\xi),\quad m_\kappa=\kappa\ell V_\kappa(\xi).
$$
The rescaled equations become
$$
 V_\kappa'=\xi^2\frac{g(\kappa Y_\kappa)}{c_g\kappa^n},\qquad
 -Y_\kappa'=\frac{V_\kappa/\xi^2+\xi p_{\rm iso}(\kappa Y_\kappa)/(c_g\kappa^n)}
 {1-2\kappa V_\kappa/\xi}.
$$
Their solutions converge in $C^1$ on every fixed bounded interval to the Lane–Emden solution
$$
 V'=\xi^2Y_+^n,\qquad -Y'=V/\xi^2,\qquad Y(0)=1,\quad V(0)=0,
 \qquad Y_+=\max(Y,0). \tag{2}
$$
To justify the center, integrate the mass equation first for a trial $Y_\kappa$ in a fixed neighborhood of $1$. The mass is $O(\xi^3)$ and its change under a change of trial function is bounded by $C\xi^3$ times the uniform difference, by (1). The pressure term has a locally Lipschitz coefficient. Substitution and integration of the second equation therefore give a contraction on a sufficiently short interval, with Lipschitz constant $O(\xi_{\max}^2)$. This also works for (2). Away from zero use ordinary continuation.

On $[0,A_1]$ up to any possible loss of denominator positivity, $Y_\kappa\le1$ gives $0\le V_\kappa\le C\xi^3$ and $2\kappa V_\kappa/\xi\le C\kappa A_1^2$. Thus for small $\kappa$ the denominator stays above $1/2$ and $|Y_\kappa'|\le C\xi$. With $e(\xi)=\sup_{0\le z\le\xi}|Y_\kappa(z)-Y(z)|$, the mass difference is at most $C\xi^3(o(1)+e(\xi))$ by (1) and local Lipschitz continuity of the limiting power. The scaled pressure is $O(\kappa)$. Hence
$e(\xi)\le o(1)+C\int_0^\xi z e(z)\,dz$.
Gronwall's inequality and then the two equations give the asserted convergence, including at zero.

The first zero $X$ of $Y$ is finite. Otherwise $V\ge\xi^3Y^n/3$ by monotonicity, so integration of $-Y'\ge\xi Y^n/3$ yields $Y=O(\xi^{-2/(n-1)})$. Integrating $-Y'\ge V(1)/\xi^2$ from $\xi\ge1$ to infinity gives $Y\ge V(1)/\xi$, impossible for $n<3$. Since $Y'(X)=-V(X)/X^2<0$, continuation just beyond $X$ brackets the first zeros $X_\kappa\to X$. For the star of radius $R=\ell X_\kappa$,
$$
 M_\kappa=O(\kappa\ell),\qquad
 \|\rho_\kappa\|_{∞}=O(\kappa^n),\qquad
 \|\rho_\kappa\|_{∞}^{1/3}M_\kappa^{2/3}=O(\kappa).
 \tag{3}
$$
Outside $R$, $a_0=s_\kappa=\sqrt{1-2M_\kappa/r}$. Matching at $R$ gives $E_0=a_0(R)=1+O(\kappa)<1$. The interior bounds and exterior formula give
$\|\lambda_\kappa\|_{∞}+\|\mu_\kappa\|_{∞}+\|r\mu_\kappa'\|_{∞}=O(\kappa)$.
The static momentum support satisfies $\gamma\le e^\kappa$.

### Strict radial inequality

For a radial signed density $\sigma$ supported in $[0,R]$, put $u(r)=\int_0^r\sigma\,dV$. There exists $\theta<1$, independent of sufficiently small $\kappa$, such that whenever $u(R)=0$,
$$
 \int_0^R a_0 e^{3\lambda_\kappa}(1+2r\mu_\kappa')\frac{u^2}{r^2}\,dr
 \le\theta\int_0^R\frac{a_0 e^{\lambda_\kappa}}{g'(y)}\sigma^2\,dV .
 \tag{4}
$$
It suffices to treat finite right sides. Then $\int_0^R|\sigma|\,dV<∞$ by Cauchy–Schwarz, and $u$ is absolutely continuous.

Lin and Wang (arXiv:2612.26846, Theorem 7.2, Eq. (7.4), and Appendix A.2) use the mass primitive, comparison with $4\pi r^3\rho$, square completion and endpoint argument in the simple-zero case. We give the comparison for the entire index range and transfer the weights using (1). In the variables of (2), put
$$
 p_*=(\xi^2 nY^{n-1})^{-1},\qquad z=\xi^3Y^n\quad (0<\xi<X).
$$
Then
$$
 p_*z'=3Y/n+\xi Y',\qquad
 -(p_*z')'-z/\xi^2=(3/n-1)V/\xi^2
 \ge\frac{3/n-1}{3}\,\frac z{\xi^2},
$$
since $V\ge z/3$. For any absolutely continuous $U$ vanishing at $0,X$ with finite $\int_0^X p_*U'^2\,d\xi$, expansion of the square gives almost everywhere in the interior
$$
 p_*U'^2=p_*z^2((U/z)')^2
 -(p_*z')'\frac{U^2}{z}
 +\left(p_*z'\frac{U^2}{z}\right)' .
$$
For the interval $I$ joining $\xi$ to the nearer endpoint,
$U^2\le(\int_I p_*U'^2)(\int_I p_*^{-1})$.
The first factor tends to zero and the second is $O(\xi^3)$ at zero or $O((X-\xi)^n)$ at $X$ by transversality. Since $p_*z'$ is bounded and $z$ has the respective orders $\xi^3$ and $(X-\xi)^n$, the boundary flux vanishes at both ends. This estimate also gives integrability of $U^2/\xi^2$. Integrate on interior intervals and exhaust $(0,X)$ to get
$$
 \int_0^X p_*U'^2\,d\xi\ \ge\
 c_n\int_0^X U^2/\xi^2\,d\xi,\qquad
 c_n=1+(3/n-1)/3>1 . \tag{5}
$$

For $d_X=X_\kappa/X$, set $U(\xi)=u(\ell d_X\xi)$. Uniformly on $[0,X)$ one has $Y_\kappa(d_X\xi)/Y(\xi)\to1$. Indeed, near $X$ integrate the uniformly convergent derivatives $d_X Y_\kappa'(d_X\xi)$ from the common zero and use that $|Y'|$ is bounded below there. Elsewhere use positivity. Consequently
$$
 4\pi\ell^2g'(\kappa Y_\kappa(d_X\xi))=(1+o(1))\,nY^{n-1}
$$
in uniform relative error. The field integral in (4) is $(1+o(1))\ell^{-1}d_X^{-1}\int_0^X U^2/\xi^2\,d\xi$. The density integral before multiplication by $\theta$ is
$$
 \int_0^R\frac{a_0 e^{\lambda_\kappa}u'^2}{4\pi r^2 g'(y)}\,dr
 =(1+o(1))\ell^{-1}d_X^{-3}\int_0^X p_*U'^2\,d\xi .
$$
These comparisons are uniform in the test function. Since $d_X\to1$, any fixed $\theta\in(1/c_n,1)$ works for small enough $\kappa$ by (5).

## 3. The exact energy–Casimir identity and velocity reduction

### The conserved difference

Fix a star in the range of (4). Choose $y_1>\kappa$ small enough for (1). Use the inverse-energy Casimir construction (see Hadžić and Rein, arXiv:1205.6198, Eqs. (2.18)–(2.20)). Specify $H(0)=0$ and
$$
 H'(z)=-E_0(1-\Phi^{-1}(z))\qquad
 (0\le z\le\Phi(1-e^{-y_1})),
$$
where the inverse on the nonnegative branch takes zero to zero. Continue $H'$ continuously by a line of positive slope. Then $H$ is strictly convex and $C^1$ on the nonnegative axis. At every $r,v$ the unique minimizer of $H(z)+Ez$ for $z\ge0$ is $f_\kappa$. This includes $E\ge E_0$, since $H'(0)=-E_0$.

For a compactly supported spherical constraint state with $2m/r<1$, set
$$
 \begin{aligned}
 \mathcal H(f)&=M+\iint e^\lambda H(f)\,dx\,dv,\qquad M=\iint\gamma f\,dx\,dv,\\
 \Psi(r,v,z)&=H(z)-H(f_\kappa)+E(z-f_\kappa),\\
 B_r(f)&=\int\Psi(r,v,f)\,dv,\qquad
 \mathcal B(f)=\int_0^{∞}e^\lambda B_r(f)\,dV,\\
 \mathcal G(f)&=\frac12\int_0^{∞}a_0 e^\lambda(1+2r\mu_\kappa')
                    (s-s_\kappa)^2\,dr .
 \end{aligned}
$$
In $B_r$ the subscript labels the radius. The defect $\mathcal B$ is nonnegative, with equality precisely at $f=f_\kappa$ almost everywhere. Write $\Delta M=M-M_\kappa$. We claim the exact identity
$$
 \Delta\mathcal H:=\mathcal H(f)-\mathcal H(f_\kappa)=\mathcal B(f)-\mathcal G(f).
 \tag{6}
$$

First, $H(f_\kappa)+Ef_\kappa$ has velocity gradient $a_0 f_\kappa v/\gamma$. Indeed, the difference of minimized values at two energies lies between their energy difference times the two minimizers, and these vary continuously, including at cutoff. Integrating the divergence of $v[H(f_\kappa)+Ef_\kappa]$ over velocities and using isotropy gives
$$
 \int H(f_\kappa)\,dv=-a_0(\rho_\kappa+p_\kappa).
$$
Now put $d=s_\kappa-s$ and $q=m-m_\kappa=r(s_\kappa d-d^2/2)$. Subtraction gives
$$
 \mathcal B-\Delta\mathcal H=-\Delta M+
 \int_0^{∞} a_0\left[\frac{q'}s+
 4\pi r^2(\rho_\kappa+p_\kappa)(1/s-1/s_\kappa)\right]dr .
$$
By the constraints $4\pi r^2(\rho_\kappa+p_\kappa)=r s_\kappa^2\mu_\kappa'-r s_\kappa s_\kappa'$. Substitution reduces the full integrand to
$$
 (a_0rd)' +\frac{a_0(1+2r\mu_\kappa')}{2s}d^2 .
$$
Here $a_0rd=2a_0 q/(s+s_\kappa)$ tends to zero at the center since $q=O(r^3)$, and to $\Delta M$ at infinity. The square term is $O(r^{-2})$ at infinity even for unequal masses. This proves (6).

Along a regular evolution the two divergences of $Z$ in $x$ and $v$ are $b(\mu_r-\lambda_r)w/\gamma$ and $-\lambda_t-b\mu_r w/\gamma$. Thus
$$
 \partial_t e^\lambda+\operatorname{div}_{x,v}(e^\lambda Z)=0 .
$$
Since $f,L$ are constant on characteristics, this proves conservation of each spherical Casimir, including the $C^1$ choice $H(f)$. Removing a central ball of radius $h$ in the calculation costs a flux $O(h^2)$ on every compact regular interval. Also $m_t=r s^2\lambda_t=-4\pi r^2 b j$. Taking a finite radius beyond the support over that interval proves conservation of $M$ and hence of $\mathcal H$. For the data of Corollary 1, approximating $H$ uniformly by polynomials vanishing at zero on the common bounded value range gives $\Delta\mathcal H=\Delta M$ by finite proper support volume. This alone imposes no equality of ADM masses.

### Uniform multiplier bounds through vacuum

We use the velocity minimization and Legendre reduction of Andréasson and Kunze (arXiv:2202.01835, §§5–7) for power laws as the basis for the following multiplier argument for general $\Phi$. Choose $h_*>0$ so the compact interval
$$
 I_*=[E_0 e^{-\kappa}-h_*,1+h_*]\subset(E_0e^{-y_1},∞)
$$
contains the whole range of $a_0$ with margin $h_*$. Define for $\zeta\in I_*$
$$
 J(\zeta)=\int\min_{z\ge0}\{H(z)+\zeta\gamma z\}\,dv .
$$
The minimizer $\Phi(1-\zeta\gamma/E_0)$ is continuous and supported in a common velocity ball. Difference quotients of the minimum lie between $\gamma$ times the two minimizers. Dominated convergence and (1) give
$$
 J(a_0)=-a_0p_\kappa,\quad
 J'(\zeta)=g(\log(E_0/\zeta)),\quad
 J''(\zeta)=-g'(\log(E_0/\zeta))/\zeta .
$$
In particular $J\in C^2(I_*)$ even across $\zeta=E_0$, and $J'(a_0)=\rho_\kappa$. Define
$\omega_{J''}(h)=\sup\{|J''(u)-J''(v)|:u,v\in I_*,\,|u-v|\le h\}$,
which tends to zero as $h\downarrow0$. For $\Delta\rho=\rho-\rho_\kappa$ and either sign of $\tau$ with $|\tau|\le h_*$, comparison with the minimum at $a_0-\tau$ gives
$$
 \begin{aligned}
 B_r&\ge \tau\rho+J(a_0-\tau)-J(a_0)
 =\tau\Delta\rho+\tau^2\int_0^1(1-u)J''(a_0-u\tau)\,du\\
 &=\tau\Delta\rho-\frac{g'(y)}{2a_0}\tau^2+\mathcal R(r,\tau),
 \qquad |\mathcal R(r,\tau)|\le \tfrac12\tau^2\omega_{J''}(|\tau|).
 \end{aligned}\tag{7}
$$

Fix finite bounds $0\le f\le F$ and $\gamma\le Q$ on the support, also valid for the star. All constants in the rest of this section and Section 4 may depend on $F,Q,\kappa$. We impose no common spatial bound. With $D_*=2F\int_{\gamma\le Q}\gamma\,dv$ we have $|\Delta\rho|\le D_*$. Choose a scalar
$$
 K\ge\max\left(1,\sup_{I_*}|J''|,\frac{2D_*}{h_*}\right).
$$
Then $\tau=\Delta\rho/K$ stays within half the margin. The integral form in (7) gives $B_r\ge|\Delta\rho|^2/(2K)$ at every radius. For $r\ge S:=R+1$, we have $a_0(r)\ge a_0(S)>E_0$ and $H(z)\ge-E_0z$. Since $\gamma\ge1$ and the star vanishes here, $B_r\ge(a_0(S)-E_0)\rho$. Using $e^\lambda\ge1$ yields
$$
 \|\Delta\rho\|_{L^2(dV)}^2\le C\mathcal B,\qquad
 \int_S^{∞}\rho\,dV\le C\mathcal B . \tag{8}
$$

Uniformly in this bounded class, $\mathcal B\to0$ implies $D(f)\to0$. On $|x|\le S$, $\gamma\le Q$, $0\le z\le F$, the continuous function $\Psi$ has strictly positive minimum on the compact set $|z-f_\kappa|\ge h$ for any $h>0$ whenever nonempty. The phase volume of this part at $z=f$ is at most $C_h\mathcal B$ and its weighted integrand is bounded. The complement in the box contributes at most $Ch$. Apply (8) outside and then let $h\downarrow0$.

## 4. Nonlinear control of the gravitational term

For the spherical constraint states of Section 3 there are $\eta,b_*>0$ and $C_M<∞$ such that
$$
 \mathcal B\le b_*
 \quad\Longrightarrow\quad
 \mathcal G\le(1-\eta)\mathcal B+C_M(\Delta M)^2 .
 \tag{9}
$$
The mass penalty accounts for the zero-total-mass condition in (4).

By (8) and Cauchy–Schwarz,
$$
 |q(r)|\le
 \begin{cases}
 C\sqrt{\mathcal B}\,r^{3/2}, &0\le r\le S,\\
 C(\sqrt{\mathcal B}+\mathcal B),& r>S .
 \end{cases}
$$
Hence $\sup_{r>0}|q(r)|/r\to0$ and $s\to s_\kappa$ uniformly as $\mathcal B\to0$. In particular $s$ stays uniformly positive for small $\mathcal B$. By $d=2q/[r(s+s_\kappa)]$, the integrand of $\mathcal G/\mathcal B$ for small positive $\mathcal B$ is bounded by $Cr$ on $(0,S]$ and $C/r^2$ beyond. Thus $\mathcal G\le C\mathcal B$ there.

Set $\eta=(1-\theta)/2$. Failure of (9), with trial constants $b_*=1/j$ and $C_M=j$, gives states indexed by $j$ with
$$
 0<\mathcal B_j\le 1/j,\qquad
 \mathcal G_j>(1-\eta)\mathcal B_j+j(\Delta M_j)^2 .
$$
The preceding estimate forces $\Delta M_j/\sqrt{\mathcal B_j}\to0$. By (8), pass to a subsequence with $\Delta\rho_j/\sqrt{\mathcal B_j}\rightharpoonup\sigma$ in $L^2([0,S],dV)$. Testing by interval indicators gives
$$
 q_j(r)/\sqrt{\mathcal B_j}\longrightarrow u(r)=\int_0^r\sigma\,dV
 \qquad (0\le r\le S).
$$
The exterior mass is $O(\mathcal B_j)$, so $u(S)=0$ and the normalized masses converge to zero also for $r>S$. Extend $u$ by zero there. Dominated convergence with the two bounds above gives
$$
 \lim_j\frac{\mathcal G_j}{\mathcal B_j}
 =\frac12\int_0^S a_0 e^{3\lambda_\kappa}(1+2r\mu_\kappa')
                       \frac{u^2}{r^2}\,dr .
 \tag{10}
$$

Take any bounded measurable $\varphi$ on $[0,S]$. Apply (7) with $\tau=\sqrt{\mathcal B_j}\varphi$ for sufficiently large $j$. Integrate with weight $e^{\lambda_j}$, divide by $\mathcal B_j$ and discard the nonnegative exterior contribution to the defect. The absolute integrated remainder after division is at most
$$
 C\|\varphi\|_{L^2(dV)}^2\,\omega_{J''}(\sqrt{\mathcal B_j}\|\varphi\|_{∞})\to0 .
$$
As $e^{\lambda_j}\varphi\to e^{\lambda_\kappa}\varphi$ strongly in $L^2(dV)$ on this interval, weak convergence yields
$$
 1\ge\int_0^S e^{\lambda_\kappa}
       \left(\varphi\sigma-\frac{g'(y)}{2a_0}\varphi^2\right)dV .
$$
Take $N\operatorname{sgn}(\sigma)$ on $\{g'=0\}$ and zero elsewhere. Letting $N\to∞$ gives $\sigma=0$ almost everywhere there, hence $u(R)=u(S)=0$. On $\{g'>0\}$ use the symmetric truncations of $a_0\sigma/g'$ at height $N$, extended by zero in vacuum. The resulting quadratics increase from zero to their maxima. Monotone convergence gives
$$
 \frac12\int_0^R e^{\lambda_\kappa}\frac{a_0}{g'(y)}\sigma^2\,dV\le1 .
$$
Now (4) bounds (10) by $\theta$, contradicting the lower limit $1-\eta>\theta$. This proves (9).

## 5. A momentum bound independent of elapsed time

**Lemma 1.** There is an absolute $\sigma_c>0$ with the following property. On a compact regular interval $[0,T]$, let $P>2$ strictly exceed the initial maximum of $\gamma$ on the support. Suppose $\gamma\le2P$ on the support throughout the interval and the density is bounded by a sum of finitely many measurable functions as follows
$$
 0\le\rho(t,r)\le\sum_i h_i(t,r),\qquad
 0\le h_i\le F_i,\qquad \int_0^{∞}h_i(t,r)\,dV\le M_i,\qquad
 \Sigma:=\sum_i F_i^{1/3}M_i^{2/3}\le\sigma_c .
$$
Then $\gamma\le3P/2$ on the support throughout the interval.

### Integrated density estimates

All constants $C$ in the lemma are absolute. Discard terms with $F_i M_i=0$ in integrals. Put
$$
 D_i=(M_i/F_i)^{1/3},\quad
 \Sigma_i=M_i/D_i=F_iD_i^2,\quad m_i(t,r)=\int_0^r h_i(t,z)\,4\pi z^2\,dz .
$$
Using $m_i\le\min(4\pi F_i r^3/3,M_i)$ and splitting each integral at $D_i$ yields
$$
 \sup_{r>0} m(t,r)/r+\int_0^{∞}r\rho(t,r)\,dr
 +\int_0^{∞}m(t,r)/r^2\,dr\le C\Sigma .
 \tag{11}
$$
Indeed, the two integrals for each term are at most $(1/2+1/(4\pi))\Sigma_i$ and $(2\pi/3+1)\Sigma_i$, respectively. By the constraints and integration from infinity, for sufficiently small $\sigma_c$,
$$
 0\le\lambda\le C\Sigma,\qquad -C\Sigma\le\mu\le0,\qquad
 \mu+\lambda\le0,\qquad 1/2\le b\le1 .
$$
For every $a>0$ we also have
$$
 \int_a^{∞}\left(\frac{m_i(t,z)}{z^3}+h_i(t,z)\right)dz
 \le C\min(F_iD_i,M_i/a^2) .
 \tag{12}
$$
For the first bound integrate from zero, using the density bound up to $D_i$ and the mass bound thereafter. For the second use $m_i\le M_i$ and $z^{-2}\le a^{-2}$ on the whole integration range.

### Connection and oriented boundary integral

Consider a characteristic from $\{f(0)>0\}$ with $L>0$. Since $L$ is constant and $|v|\le2P$, its radius is bounded below by $\sqrt L/(2P)$. Along it,
$$
 \dot r=bw/\gamma,\qquad
 \dot w=-\alpha\gamma+\frac{bL}{r^3\gamma},\qquad
 \dot\gamma=-\alpha w,\qquad
 \alpha=b\mu_r+\lambda_t w/\gamma .
 \tag{13}
$$
For a starting time $t_0$, write $\mathcal A(t)=\int_{t_0}^t\alpha(\tau)\,d\tau$. It is the integral along the graph of the one-form $\omega=\mathsf U\,dt+\mathsf V\,dr$, where
$$
 \mathsf U=b\mu_r=e^{\mu+\lambda}(m/r^2+4\pi rp),\qquad
 \mathsf V=b^{-1}\lambda_t=-4\pi r e^{2\lambda}j .
$$
We use Andréasson's one-form and curl identity (arXiv:1006.2248, Eqs. (4.6)–(4.12)),
$$
 \partial_t\mathsf V-\partial_r\mathsf U
 =e^{\mu+\lambda}\big(2m/r^3-4\pi(\rho-p)-8\pi p_T\big) .
 \tag{14}
$$

For completeness, at $r>0$ we have $dv=\pi r^{-2}\,dw\,dL$, $\gamma^2=1+w^2+L/r^2$. The reduced field $(\dot r,\dot w)$ at fixed $L$ has divergence $-\lambda_t-b\lambda_r w/\gamma$ by (13). Multiplying the conservative transport equation by a weight $\phi$ produces the source $f(\dot\phi+\phi\operatorname{div}_{r,w}(\dot r,\dot w))$. For $\phi=\gamma$ integration gives
$$
 \rho_t+r^{-2}(r^2 b j)_r
 =-\lambda_t(\rho+p)-b(\mu_r+\lambda_r)j=0.
$$
For $\phi=w$, the integrated source is $-2\lambda_t j-b\mu_r\rho-b\lambda_r p+2bp_T/r$. Moving the derivative of $b$ in $r^{-2}(r^2bp)_r$ to the right gives
$$
 j_t+2\lambda_t j=-b\big(p_r+2(p-p_T)/r+\mu_r(\rho+p)\big).
$$
Velocity integration has no boundary term in $w$ by compact support and involves no differentiation in $L$. On compact regions away from $r=0$, regularity of $f$ and finite support on $[0,T]$ justify the moment derivatives. Substitution yields
$$
 \begin{aligned}
 e^{-\mu-\lambda}\mathsf V_t
 &=4\pi r\big(p_r+2(p-p_T)/r+\mu_r(\rho+p)\big),\\
 e^{-\mu-\lambda}\mathsf U_r
 &=4\pi r\mu_r(\rho+p)+4\pi\rho-2m/r^3+4\pi(p+rp_r).
 \end{aligned}
$$
Their difference is (14).

Close the graph at a radius $R_o$ beyond both the graph and the matter support on $[t_0,t]$. With orientation $dt\wedge dz$, traverse the graph forward, the terminal slice outward, the outer edge backward and the initial slice inward. Green's formula gives
$$
 \begin{aligned}
 \mathcal A(t)&+\int_{r(t)}^{R_o}\mathsf V(t,z)\,dz
 -\int_{t_0}^{t}\mathsf U(\tau,R_o)\,d\tau
 -\int_{r(t_0)}^{R_o}\mathsf V(t_0,z)\,dz\\
 &=\int_{t_0}^t\int_{r(\tau)}^{R_o}
    (\partial_\tau\mathsf V-\partial_z\mathsf U)(\tau,z)\,dz\,d\tau .
 \end{aligned}\tag{15}
$$
Differentiating the integral with moving lower limit $r(\tau)$ gives the same signs, even at turning points. Each time slice costs at most $C\int_0^{∞}z\rho\,dz$. In the vacuum exterior $\mathsf U=M/R_o^2$ at $R_o$. Send $R_o\to∞$ for each fixed interval before estimating its duration. Equations (11), (14) and (15) imply
$$
 |\mathcal A(t)|\le C\Sigma+C\int_{t_0}^t\int_{r(\tau)}^{∞}
 \left(m(\tau,z)/z^3+\rho(\tau,z)\right)dz\,d\tau .
 \tag{16}
$$

### Time spent at small radii

Fix an endpoint $t$ with $\gamma(t)>P$ and let $t_0$ be the last preceding time with $\gamma(t_0)=P$. It exists by continuity and strict initial separation. Thus $P\le\gamma\le2P$ between these times. On any prefix $[t_0,t']$ on which $|\mathcal A|\le1/100$, define
$$
 W=w\cosh\mathcal A+\gamma\sinh\mathcal A,\qquad
 \widehat\gamma=\gamma\cosh\mathcal A+w\sinh\mathcal A .
$$
Since $\dot{\mathcal A}=\alpha$, the connection terms cancel in (13). Using $w^2+L/r^2=\gamma^2-1$ gives
$$
 \begin{aligned}
 \dot W&=\frac{bL}{r^3\gamma}\cosh\mathcal A\ge0,\qquad
 \dot{\widehat\gamma}=\tanh\mathcal A\,\dot W,\\
 (rW)^{\cdot}&=b\big[(\gamma-\gamma^{-1})\cosh\mathcal A+w\sinh\mathcal A\big]\\
 &\ge\tfrac12(3/4-\sinh(0.01))\gamma>0.36999 P>0.36 P .
 \end{aligned}\tag{17}
$$
Here $\gamma>2$, $|w|\le\gamma$ and $\sinh x\le x/(1-x^2)$ for $0\le x<1$ by the series. Also $|W|\le2e^{0.01}P$. For $a>0$, every visit to $r\le a$ has $|rW|\le2e^{0.01}Pa$. By (17) the preimage of this last interval has diameter at most $4e^{0.01}a/0.36$. In particular all visits together satisfy
$$
 \big|\{\tau\in[t_0,t']:r(\tau)\le a\}\big|\le C a .
 \tag{18}
$$
No bound on the number of turns is needed.

Apply (12) in (16) at $t'$, using $m\le\sum_i m_i$. For each $i$, split the time integral into $r\le D_i$ and $2^j D_i<r\le2^{j+1}D_i$ for $j\ge0$. By (18) the total contribution of that term is at most
$$
 C F_iD_i^2 + C\sum_{j\ge0}\frac{M_i}{(2^jD_i)^2}\,2^{j+1}D_i
 \le C\Sigma_i .
$$
Thus $|\mathcal A(t')|\le C\Sigma$ on **every** such prefix. Choose $\sigma_c$ small enough for the metric bounds and $C\sigma_c\le1/200$. Since $\mathcal A(t_0)=0$, a first hit of $1/100$ by $|\mathcal A|$ would itself be the endpoint of a prefix with bound $1/200$. Continuity therefore extends the estimates through $t$.

Finally $\widehat\gamma(t_0)=P$. By monotonicity of $W$,
$$
 |\widehat\gamma(t)-P|
 \le0.01(W(t)-W(t_0))\le0.04e^{0.01}P .
$$
Since $\widehat\gamma\ge e^{-0.01}\gamma$, we obtain
$\gamma(t)\le e^{0.01}(1+0.04e^{0.01})P<1.051P<3P/2$.
Times with $\gamma\le P$ already satisfy the desired estimate.

The constants are independent of $L,P,T$ and the number of terms. The positive initial set is open, with closure the support. Removing $\{x\times v=0\}$ leaves a dense subset because this closed set has empty interior in Cartesian phase space. Continuous dependence of the Cartesian flow and transport of the support therefore extend the same bound at every fixed time to $L=0$, including initial points at $r=0$, center crossings and zero momenta. Empty support gives vacuum. This proves Lemma 1.

## 6. Simultaneous bounds and global continuation

Choose $\kappa_*>0$ using only the profile so that (4) applies, $\sup_{r>0}2m_\kappa/r<1/2$, and (3) gives
$\|\rho_\kappa\|_{∞}^{1/3}M_\kappa^{2/3}\le\sigma_c/2$
for $0<\kappa\le\kappa_*$. This choice precedes the choice of initial support. Fix such a star, $\mathcal K$ and $\varepsilon>0$. Enlarge $\mathcal K$ for the estimates to its union with its reflection under $(x,v)\mapsto(x,-v)$. Choose
$$
 P>\max(2,\max_{\mathcal K}\gamma),\qquad Q=2P,\qquad F=\|f_\kappa\|_{∞}+1 .
$$
Initial uniform error below one ensures the bound $F$ by transport. As long as the support satisfies $\gamma\le Q$, take the two terms in Lemma 1 to be
$$
 \begin{aligned}
 h_1&=\rho_\kappa,\qquad F_1=\|\rho_\kappa\|_{∞},\qquad M_1=M_\kappa,\\
 h_2(t,r)&=\int\gamma|f(t)-f_\kappa|\,dv
 \le F_2:=2F\int_{\gamma\le Q}\gamma\,dv,\qquad \int_0^{∞}h_2\,dV=D(f(t)).
 \end{aligned}
$$
Indeed $\rho\le h_1+h_2$. Choose $\delta_D>0$ so that $F_2^{1/3}\delta_D^{2/3}\le\sigma_c/2$ and set $M_2=\delta_D$. By (8), the compact-set estimate following it and the bounds for $q$ in Section 4, there exists $0<b_0\le b_*$ such that under the fixed $F,Q$ bounds, $\mathcal B\le b_0$ implies
$$
 D(f)\le\min(\delta_D,\varepsilon/2),\qquad
 \sup_{r>0}\frac{2|q(r)|}{r}\le\min(1/4,\varepsilon/2).
 \tag{19}
$$
In particular $2m/r\le3/4$. This choice may depend on the initial neighborhood.

For initial uniform error $e_{\rm in}$ on the prescribed support we have
$D(f(0))\le C_{\mathcal K}e_{\rm in}$ and
$|q(0,r)|\le C_{\mathcal K}e_{\rm in}\min(r^3,1)$
by bounded velocity and spatial volume. Hence $s(0)$ converges uniformly to $s_\kappa$ as $e_{\rm in}\to0$ and the initial no-trapping inequality persists. Uniform continuity on the compact range and bounded initial support imply $\mathcal B(f(0))\to0$, $\Delta\mathcal H(0)\to0$ and $\Delta M\to0$. Choose $\delta_{\mathrm{in}}\le1$ small enough that $e_{\rm in}<\delta_{\mathrm{in}}$ gives
$$
 \mathcal B(f(0))<b_0/2,\qquad
 |\Delta\mathcal H(0)|+C_M|\Delta M|^2<\eta b_0/2 .
$$

On the maximal forward regular interval, $\mathcal B(f(t))$ and the maximum of $\gamma$ on the support are continuous. Indeed the flow transports a compact initial support continuously, and on each compact time interval a common phase box and bounded metric factors give continuity of the integral. For vacuum take the support maximum to be zero. On every initial interval with $\mathcal B\le b_0$ and $\gamma\le2P$ on the support, (6), (9) and conservation give
$$
 \eta\mathcal B(f(t))\le\Delta\mathcal H(0)+C_M|\Delta M|^2<\eta b_0/2 .
$$
On that same interval (19) provides the required mass bound for $h_2$, so Lemma 1 gives $\gamma\le3P/2$. A first contact with either provisional bound is impossible. Both estimates persist throughout the forward lifespan, which must be infinite by the continuation criterion in Section 1.

Time reversal takes $f(t,x,v)$ to $f(-t,x,-v)$ and reflects the metric in time. The star is even in $v$ and the enlarged neighborhood is reflection invariant. Thus the same initial tolerance works backward, and uniqueness joins the two evolutions. Taking the suprema in (19) gives both errors at most $\varepsilon/2<\varepsilon$ on $\mathbb R$. This proves Theorem 1 and hence Corollary 1. $\square$

## Appendix A. Regularity and concentration on the constraints

### A.1. Nonvacuity and the low-value layer

For every admissible exponent, nonnegative smooth approximants to $f_\kappa$ exist in the class of Theorem 1. Convolve in $\mathbb R^6$ with nonnegative radial smooth mollifiers of integral one supported in shrinking balls. This preserves simultaneous rotations. Uniform convergence follows from continuity and compact support. The supports eventually lie inside the prescribed neighborhood, and the initial metric estimate of Section 6 guarantees regular constraints.

Equality of all the Casimirs in Corollary 1 implies, for $\tau>0$,
$$
 \iint_{\{0<f\le\tau\}}e^\lambda\,dx\,dv
 =\iint_{\{0<f_\kappa\le\tau\}}e^{\lambda_\kappa}\,dx\,dv .
 \tag{20}
$$
Smooth tests independent of $L$ and supported in $(0,∞)$ determine the finite pushforward measures of the proper phase volumes on positive values. They also imply equality of essential suprema, so $f$ is nonzero.

The right side is $O(\tau^{1/k})$ as $\tau\downarrow0$. Indeed, monotonicity and the cutoff asymptotic give $0<1-a_0\gamma/E_0\le C\tau^{1/k}$ there. At fixed $x$, the corresponding interval in $z=|v|^2$ has length at most $C'\tau^{1/k}$ since $a_0$ is bounded below. The velocity element $2\pi\sqrt z\,dz$ has bounded density on the support, which has bounded spatial projection and bounded $e^{\lambda_\kappa}$.

For nonzero nonnegative $f\in C^1_c$ put
$h_\tau=\sup_{\{0\le f\le\tau\}}|\nabla_{x,v}f|$.
The gradient vanishes at every zero, so $h_\tau\to0$ by compactness. Consider parallel lines through a ball on which $f$ is bounded below by a positive constant. Their transverse parameters occupy positive five-dimensional measure. On each line, from a point in the ball proceed in one direction to the first zero. For sufficiently small $\tau$, from the last point of value $\tau$ to this zero the length is at least $\tau/h_\tau$. Integrating the layer indicator by Fubini and using $e^\lambda\ge1$ gives a lower bound $c\tau/h_\tau$ on the left of (20). Its ratio to $\tau$ tends to infinity, excluding every $0<k\le1$.

If one imposed $C^2_c$ on the data, Taylor's inequality in the direction opposite the gradient and nonnegativity would give $|\nabla f|^2\le 2\|D^2f\|_{∞} f$ with the operator norm. The layer would then have volume at least $c\sqrt\tau$, excluding all $k<2$. For pure powers with $1<k<3/2$ the star itself is $C^1_c$, and the following construction gives nontrivial nearby regular data with exactly its Casimirs.

### A.2. A path with fixed Casimirs and ADM mass

Take $\Phi(\eta)=C_\Phi(\max(\eta,0))^k$ with $1<k<3/2$, and fix a star at any sufficiently small positive redshift. Constants below may depend on the star. Fix its initial neighborhood $\mathcal K$ and any small $\beta>0$. We construct, for each sufficiently small $h>0$, a continuous path of spherical $C^1_c$ constraint states from $g_h$ to $F_h$ with the following properties.

* $g_h\to f_\kappa$ uniformly, with $\operatorname{supp}g_h\subset\mathcal K$.
* Each state on the path has the Casimirs of $f_\kappa$ and the same mass $M_h$, where $0<M_h-M_\kappa=O(h)$.
* Uniformly along the path, $D(f)=o(1)$ as $h\downarrow0$ and $\sup_{r>0}2|m-m_\kappa|/r<\beta$.
* At $F_h$ this supremum is bounded below by a positive number independent of $h$, and the momentum support radius diverges.

The path parameter is independent of physical time. These examples explain why small weighted error, the conserved quantities and continuity alone cannot replace the dynamical estimate in Section 5.

#### Casimir coordinates and the mass equation

For $r>0$, $dx\,dv=4\pi^2\,dr\,dw\,dL$ for spherical integrands. In the momentum $\varpi=w/s$ the measure $e^\lambda dx\,dv$ becomes $4\pi^2\,dr\,d\varpi\,dL$. Define
$$
 A_\kappa(r,\varpi,L)=f_\kappa(r,s_\kappa(r)\varpi,L),\qquad
 f_\Xi(r,w,L)=A_\kappa(r,w/s_\Xi(r)-\Xi(r),L),
 \qquad s_\Xi=\sqrt{1-2m_\Xi/r}.
$$
Here $\Xi$ is a smooth radial shift supported away from zero. Translation in $\varpi$ preserves every spherical Casimir, including the $L$ dependence, once the constraint for $m_\Xi$ is solved. For a trial mass $u$ set $s_u=\sqrt{1-2u/r}$. The equation is
$$
 \begin{aligned}
 m_\Xi'&=\mathcal J(r,m_\Xi,\Xi(r)),\\
 \mathcal J(r,u,\zeta)&=4\pi^2\int_{\mathbb R\times[0,∞)}
 s_u\sqrt{1+L/r^2+s_u^2(\varpi+\zeta)^2}\,
 A_\kappa(r,\varpi,L)\,d\varpi\,dL .
 \end{aligned}\tag{21}
$$
Use $m_\Xi=m_\kappa$ up to the first shift. The right side is locally Lipschitz in $u$ for $r>0,s_u>0$ and vanishes outside the star's spatial support.

Let
$$
 N(r)=4\pi^2\int A_\kappa(r,\varpi,L)\,d\varpi\,dL
 =4\pi r^2 e^{\lambda_\kappa}\int f_\kappa(r,v)\,dv .
$$
Thus $N\le Cr^2$ and $N\ge cr^2$ near zero by positive central particle density. For fixed $r,u$, $\mathcal J$ is even in $\zeta$ by evenness of $A_\kappa$ and is strictly convex where $N>0$. It decreases with $u$ there. The factor multiplying $A_\kappa$ inside the integral is Lipschitz in $\zeta$ with constant $s_u^2$ and is bounded below by $s_u^2|\varpi+\zeta|$. For $0<s_u\le1$ this gives
$$
 0\le\mathcal J(r,u,\zeta)-\mathcal J(r,u,0)\le N(r)|\zeta|,\qquad
 \mathcal J(r,u,\zeta)\ge s_u^2|\zeta|N(r).
 \tag{22}
$$
The lower bound uses the zero first moment in $\varpi$. For $q_\Xi=m_\Xi-m_\kappa$ we deduce
$$
 0\le q_\Xi(r)\le\int_0^r N(z)|\Xi(z)|\,dz . \tag{23}
$$
Indeed, $q_\Xi'=-c(r)q_\Xi+\mathcal J(r,m_\kappa,\Xi)-\mathcal J(r,m_\kappa,0)$ with $c(r)\ge0$ the divided difference of $-\mathcal J$ in mass at the given shift. An integrating factor proves (23). Comparing two shifts in the same way proves strict increase of the terminal mass when $|\Xi|$ increases pointwise and strictly on a matter interval. Initially these comparisons apply on compact intervals away from zero while $s_\Xi>0$.

#### Inner concentration

Choose a nonnegative smooth nonzero bump $\psi$ supported in $(1,2)$ and take
$$
 \Xi_{a,h}(r)=a h^{-2}\psi(r/h),\qquad 0\le a\le a_* .
$$
Equation (23) gives $q_\Xi=0$ on $r\le h$ and $q_\Xi\le C a h$ everywhere. Hence $2q_\Xi/r\le2Ca$. Choose $a_*>0$ so small that
$$
 2Ca_*<\min(\beta/2,\tfrac14\inf_r s_\kappa^2).
$$
As $s_\Xi^2=s_\kappa^2-2q_\Xi/r$, this prevents any loss of positivity and ensures global solvability in $r$ of (21). The reconstructed state agrees with the star near zero and is $C^1$ elsewhere by the radial velocity transformation and the $C^1$ cutoff. Its support is compact for fixed $h$. The radial pressure $p_\Xi$ gives a regular lapse via $\mu_\Xi'=s_\Xi^{-2}(m_\Xi/r^2+4\pi r p_\Xi)$ and $\mu_\Xi(∞)=0$.

At $a=a_*$, (22) on a subinterval where $\psi(r/h)$ is bounded below gives $m_\Xi(2h)\ge c a_*h$, whereas $m_\kappa(2h)=O(h^3)$. Thus $2q_\Xi(2h)/(2h)\ge d_*>0$ for all sufficiently small $h$. On the same subinterval the translated support has $|w|=s_\Xi|\varpi+\Xi|\ge c a_*h^{-2}$ since the original $\varpi$ is bounded.

The weighted error through $2h$ is at most the sum of the two masses there, hence $O(h)$. Beyond $2h$ the shift vanishes, $s_\Xi\le s_\kappa$ and
$$
 f_\Xi(r,w,L)=f_\kappa(r,(s_\kappa/s_\Xi)w,L)\le f_\kappa(r,w,L)
$$
by monotonicity in momentum magnitude. Thus the remaining weighted error is exactly $q_\Xi(2h)-q_\Xi(∞)\le C a h$.

#### Matching the mass

Take a second smooth nonnegative nonzero bump $\chi_o$ supported in $[r_1,r_2]\subset(0,R)$ with positive stellar density there, and set
$$
 \Xi=\Xi_{a,h}+\tau\chi_o,\qquad 0\le\tau\le\tau_*,\qquad 2h<r_1 .
$$
The extra term in (23) is at most $C_o\tau$ and occurs only for $r\ge r_1$. Choose $\tau_*>0$ with $2C_o\tau_*/r_1<\min(\beta/2,\tfrac14\inf_r s_\kappa^2)$. All these states then have a common positive lower bound on $s_\Xi$ and compactness difference below $\beta$. Their terminal mass $\mathcal M_h(a,\tau)$ is continuous by dependence on parameters in (21) and strictly increasing separately in $a,\tau$ by the disjoint supports and comparison above.

Put $M_h=\mathcal M_h(a_*,0)$. Then $0<M_h-M_\kappa\le C a_*h$. The quantity $\mathcal M_h(0,\tau_*)$ is independent of $h$ and strictly exceeds $M_\kappa$. Hence for small $h$ each $a\in[0,a_*]$ has a unique $\tau_h(a)\in[0,\tau_*]$ with
$\mathcal M_h(a,\tau_h(a))=M_h$.
This branch is continuous by compactness and uniqueness, decreasing, with $\tau_h(a_*)=0$ and $\tau_h(0)\to0$ by strict monotonicity of the fixed outer mass function. At fixed $h$ the states vary continuously in $C^1$ by (21), common compact support and agreement with the star near zero.

At $a=0$ the state $g_h$ agrees with the star for $r<r_1$. On $r\ge r_1$, uniformly along the entire branch, (23) gives $q_\Xi\le C a_*h+C_o\tau_h(0)\to0$ and the shift tends uniformly to zero. The radial momentum transformation and its inverse tend uniformly to the identity on bounded momenta there. The supports in this region stay in a common compact set and the densities converge uniformly to $f_\kappa$. This proves the uniform convergence at the starting endpoint and, by the forward transformation of the stellar support, its eventual inclusion in $\mathcal K$. The inner weighted estimate up to $r_1$ and this outer convergence give $D(f)=o(1)$ uniformly on the branch.

At $a=a_*$ we obtain the concentrated endpoint $F_h$. By (23), $s_\kappa-s_\Xi$ vanishes through $h$ and is $O(h/r)$ thereafter. Thus $\mathcal G(F_h)\le C h^2\int_h^{∞}r^{-2}\,dr=O(h)$. Casimir equality and (6) give $\mathcal B(F_h)=O(h)$ as well. Yet on the subinterval used above the particle mass is $\int s_\Xi N(r)\,dr\ge c h^3$, so
$$
 \iint |v|^2 F_h\,dx\,dv\ge c'a_*^2/h .
$$
The diverging second moment precludes uniform comparison with the Newtonian kinetic energy on such nearby constraint states. The ADM mass is fixed along each path and may vary between paths. The construction makes no assertion that an evolution follows a path.

## Verification Scope

Theorem 1 is an analytic result. The accompanying Lean 4.35.0 files verify the following auxiliary implications. The first ten declarations are in `PC2442.lean` and the last is in `RadialGap.lean`.

| Declaration | Conclusion and hypotheses used |
| --- | --- |
| `PC2442.field_remainder` | Pointwise rational identity in the proof of (6), divided by $a_0$, for positive $s_\kappa,s$. |
| `PC2442.barrier` | A continuous scalar starting strictly below a level cannot reach it if the bound on each prefix improves at its endpoint. |
| `PC2442.simultaneous_bounds` | The two strict bounds of Section 6 follow from continuity, initial separation, the scalar identity, coercivity and the conditional momentum improvement. |
| `PC2442.boost_bounds` | Hyperbolic function estimates for angles in $[-1/100,1/100]$. |
| `PC2442.increase` | Monotonicity between endpoints from a nonnegative derivative on the interval. |
| `PC2442.exterior_cost` | An arctangent primitive bounds an accumulated cost when the comparison variable increases at rate at least $1/3$ and the cost rate admits a rational upper bound. |
| `PC2442.boost_derivatives` | Chain rules for $W/P$ and $\widehat\gamma/P$ given the normalized characteristic derivatives. |
| `PC2442.boost_progress` | Under the dynamics and angle bounds, $(rW/P)'\ge1/3$ and $(W-50\widehat\gamma)/P$ has nonnegative derivative. |
| `PC2442.weighted_cost` | The two rate bounds for one density term and normalized dynamics imply the integrated cost estimate. |
| `PC2442.excursion` | From the normalized dynamics, entry values, two cost bounds, a scalar Green inequality and smallness, the exit energy satisfies $\gamma/P\le3/2$. |
| `RadialGap.integrated_gap` | Inequality (5) for absolutely continuous tests assuming the comparison ODE, signs, coefficient regularity, integrability and vanishing endpoint fluxes. |

In the Lean excursion declarations the local variables `w`, `E` and `A` denote $w/P$, $\gamma/P$ and $\mathcal A$. In particular the local energy variable there is normalized by the entry energy. For $v_r=\dot r$ and $f_{\rm force}=bL/(P r^3\gamma)$, equation (13) gives
$$
 v_r(w/P)+r f_{\rm force}=b(\gamma-1/\gamma)/P\ge3/8,
 \qquad |v_r\gamma/P|\le2 .
$$
The arctangent comparison in `exterior_cost` is an alternative to the dyadic sum following (18). Indeed (12) furnishes the continuous majorant $C M_i/\max(D_i^2,r^2)$ along the curve. Its primitive, extended linearly at either endpoint if necessary, supplies the derivative bounds in `weighted_cost` with parameters $d=D_i$, $m=10 C M_i$. This uses no time derivative of $h_i$. Taking $\sigma_c$ sufficiently small thus also gives the strict smallness premise of `excursion`.

The field equations, local theory, cutoff differentiation, stellar convergence, endpoint and weight estimates, nonlinear weak-limit argument, derivation of the Green inequality and application to the regular flow remain in the written argument. No comparison against a registered `Challenge.lean` is claimed, and the package does not contain a `Solution.lean` for the full theorem.

### Symbolic and numerical checks

[The verifier](verify_pc2442.py) checks the following exact identities with SymPy.

* For (6) it reduces the radial integrand of $\Delta\mathcal H-\mathcal B+\mathcal G$ to $(q-a_0rd)'$, using the static velocity identity and the constraints. Section 3 evaluates the endpoint terms.
* It checks Cartesian and reduced Liouville divergence, the energy and current moment sources, cancellation in the energy balance, the mass flux and the curl (14).
* It evaluates both sides of (15) for a polynomial one-form on a strip with a graph turning three times. This example tests the orientation.
* It differentiates both boosted variables and $rW$ in (17), checks rational bounds for the constants, and verifies the Lane–Emden comparison equation and the full Sturm–Liouville square completion including its flux.

The floating-point diagnostics compare cutoff kernels with independent velocity quadrature at nine powers, test an oscillatory remainder and the dual inequality across vacuum, and evaluate instantaneous mass and Casimir rates at one nonstatic datum. They integrate four stellar power laws at four redshifts, compare the aligned surface weights and four-mode Ritz quotients, and test (6) on sixteen states including the exterior field tail. Eight states have a sharp exterior layer used only for this integral test.

The [recorded run](outputs/verification_output.txt) gives a maximum normalized residual of $7.42\times10^{-11}$ in those sixteen tests. The sampled weight comparison for $k=1.25$ at $\kappa=10^{-2}$ is $0.99249$, which is inconclusive for a strict gap. A finite-dimensional Ritz minimum bounds the unrestricted infimum from above in exact arithmetic. The uniform gap comes from (1)–(5). These diagnostics establish neither an admissible numerical value of $\kappa_*$ nor all-time estimates for a PDE solution.

The default run compiles both files with warnings treated as errors, checks that the sources are unchanged during compilation and checks the eleven named axiom reports. Each reports exactly `[propext, Classical.choice, Quot.sound]`.
