"""Verify auxiliary estimates for PC-2442 with symbolic, numerical and Lean checks.

Run python3 -I -B verify_pc2442.py. Set SKIP_LEAN=1 for Python checks alone.
"""

import hashlib
import math
import os
import platform
import re
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
import scipy
import sympy as sy
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh
from scipy.special import beta, roots_jacobi

pi = math.pi
KSET = (0.25, 0.5, 1.0, 1.25)


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def zero(expr, msg):
    reduced = sy.factor(sy.together(expr))
    require(reduced == 0, f"{msg} residual {reduced}")


def exact():
    r, a, s0, d, ds0, dd, m0r = sy.symbols("r a s0 d ds0 dd mu0r")
    s = s0 - d
    q = r * (s0**2 - s**2) / 2
    dr = lambda f: (
        sy.diff(f, r) + ds0 * sy.diff(f, s0) + dd * sy.diff(f, d) + a * m0r * sy.diff(f, a)
    )
    source = r * s0**2 * m0r - r * s0 * ds0
    zero(
        a * (dr(q) / s + source * (1 / s - 1 / s0))
        - dr(a * r * d)
        - a * (1 + 2 * r * m0r) * d**2 / (2 * s),
        "nonlinear field remainder",
    )
    # Density per dr of the entire difference in (6). Hrad is the
    # velocity integral of H(f) times 4 pi r^2, with unrestricted f.
    Hrad = sy.Symbol("Hrad")
    Hstar = -a * source
    delta_H = dr(q) + Hrad / s - Hstar / s0
    defect = (Hrad - Hstar + a * dr(q)) / s
    field = a * (1 + 2 * r * m0r) * d**2 / (2 * s)
    zero(delta_H - defect + field - dr(q - a * r * d), "energy-Casimir (6)")
    zero(a * r * d - 2 * a * q / (s + s0), "boundary rationalization")
    print("PASS  Exact energy–Casimir (6) modulo the endpoint derivative")
    # Reduced spherical phase volume is constant times dr dw dL.
    w, L, b, lr, mr, lt = sy.symbols("w L b lambda_r mu_r lambda_t")
    g = sy.sqrt(1 + w**2 + L / r**2)
    R = b * w / g
    alpha = b * mr + lt * w / g
    F = -alpha * g + b * L / (r**3 * g)
    div = sy.diff(R, r) + (mr - lr) * R + sy.diff(F, w)
    zero(div + lt + lr * R, "weighted Liouville for any transported chi(f,L)")
    # Independently differentiate the Cartesian field at x=(r,0,0).
    # The two tangential x derivatives vanish at this point since b is radial.
    u1, u2 = sy.symbols("u1 u2")
    gamma = sy.sqrt(1 + w**2 + u1**2 + u2**2)
    div_x = b * (mr - lr) * w / gamma
    div_v = sy.diff(-lt * w - b * mr * gamma, w)
    zero(div_x + div_v + lt + b * lr * w / gamma, "Cartesian Liouville")
    dg = R * sy.diff(g, r) + F * sy.diff(g, w)
    zero(dg + alpha * w, "energy characteristic")
    # For f transported, source for weight phi in conservative form
    # is f times (D phi + phi div Z). Integrate in w and L.
    zero(dg + g * div + lt * (g + w**2 / g) + b * (mr + lr) * w, "rho balance integrand")
    # Bring b_r p from divergence of the radial momentum flux to the right.
    zero(
        F
        + w * div
        - b * (mr - lr) * w**2 / g
        + 2 * lt * w
        + b * mr * (g + w**2 / g)
        - b * L / (r**3 * g),
        "j balance integrand",
    )
    D, rho, p, pt, j, pr, m = sy.symbols("D rho p pt j pr m")  # D = exp(2 lambda)
    C = b * D
    lt0 = -4 * sy.pi * r * C * j
    sumr = 4 * sy.pi * r * D * (rho + p)
    zero(-lt0 * (rho + p) - b * sumr * j, "zero integrated rho source")
    zero(r * lt0 / D + 4 * sy.pi * r**2 * b * j, "m_t, zero exterior flux")
    # Thus M and the metric-weighted H Casimir separately have zero rates.
    U0 = m / r**2 + 4 * sy.pi * r * p
    Ur = C * (sumr * U0 + 4 * sy.pi * rho - 2 * m / r**3 + 4 * sy.pi * (p + r * pr))
    jt = -2 * lt0 * j - b * (pr + 2 * (p - pt) / r + D * U0 * (rho + p))
    Vt = -4 * sy.pi * r * D * (jt + 2 * lt0 * j)
    zero(Vt - Ur - C * (2 * m / r**3 - 4 * sy.pi * (rho - p) - 8 * sy.pi * pt), "Green curl")
    print(
        "PASS  Cartesian and radial Liouville divergence, energy and current moments, mass flux, Green curl"
    )
    # Signed boundary with a graph whose slope changes sign several times.
    t, z = sy.symbols("t z")
    path = 1 + 30 * (t - sy.Rational(1, 2)) ** 2 * (t - sy.Rational(1, 2) + sy.Rational(1, 3)) ** 2
    U, V = t * z + z**2, t**2 * z + t * z**2
    cap = lambda x: sy.integrate(V.subs(t, x), (z, path.subs(t, x), 8))
    along = (U + V * sy.diff(path, t)).subs(z, path) - U.subs(z, 8)
    area = sy.integrate(sy.diff(V, t) - sy.diff(U, z), (z, path, 8))
    zero(sy.integrate(along - area, (t, 0, 1)) + cap(1) - cap(0), "Green orientation")
    require(
        sorted(sy.solve(sy.diff(path, t), t))
        == [sy.Rational(1, 6), sy.Rational(1, 3), sy.Rational(1, 2)],
        "turning points",
    )
    print("PASS  Signed Green integral on a graph with three turns")
    A = sy.symbols("A")
    ch, sh = sy.cosh(A), sy.sinh(A)
    W, gamma_hat = w * ch + g * sh, g * ch + w * sh
    dt = lambda f: R * sy.diff(f, r) + F * sy.diff(f, w) + alpha * sy.diff(f, A)
    zero(dt(W) - ch * b * L / (r**3 * g), "boost W")
    zero(dt(gamma_hat) - sh * b * L / (r**3 * g), "boosted energy")
    zero(dt(gamma_hat) * ch - sh * dt(W), "boosted derivative ratio")
    zero(dt(r * W) - b * ((g - 1 / g) * ch + w * sh), "virial")
    # At x=1/100 the series give sinh(x) <= x/(1-x^2), exp(x) <= 1/(1-x).
    h = sy.Rational(1, 100)
    require(
        (sy.Rational(3, 4) - h / (1 - h**2)) / 2 > sy.Rational(36999, 100000), "virial lower bound"
    )
    require((1 + 4 * h / (1 - h)) / (1 - h) < sy.Rational(1051, 1000), "energy upper bound")
    print("PASS  Both boost derivatives, virial derivative and rational bounds")
    low = (0.75 - math.sinh(0.01)) / 2
    upper = math.exp(0.01) * (1 + 0.04 * math.exp(0.01))
    require(low > 0.36999 and upper < 1.051, "excursion constants")
    x, Y, n, mass = sy.symbols("x Y n mass", positive=True)
    dx = lambda f: sy.diff(f, x) - mass / x**2 * sy.diff(f, Y) + x**2 * Y**n * sy.diff(f, mass)
    z0 = x**3 * Y**n
    zero(
        -dx(dx(z0) / (x**2 * n * Y ** (n - 1))) - z0 / x**2 - (3 / n - 1) * mass / x**2,
        "Lane-Emden comparison equation",
    )
    # Complete the Sturm–Liouville square, including the boundary flux.
    U, Up = sy.symbols("U Up")
    pstar = 1 / (x**2 * n * Y ** (n - 1))
    zp = dx(z0)
    flux = pstar * zp * U**2 / z0
    flux_prime = dx(flux) + Up * sy.diff(flux, U)
    square = pstar * (Up - U * zp / z0) ** 2
    excess = (3 / n - 1) * (mass - z0 / 3) * U**2 / (x**2 * z0)
    zero(
        pstar * Up**2 - (1 + (3 / n - 1) / 3) * U**2 / x**2 - flux_prime - square - excess,
        "Lane-Emden square and comparison excess",
    )
    print("PASS  Lane–Emden comparison equation and Sturm–Liouville square with boundary flux")
    print(f"Numerical excursion constants, progress >= {low:.8f} P, exit <= {upper:.8f} P")


@lru_cache(None)
def rule(alpha, beta0, count=48):
    """Nodes on (0,1), with weight (1-t)^alpha t^beta0."""
    x, w = roots_jacobi(count, alpha, beta0)
    return (x + 1) / 2, w * 2 ** (-alpha - beta0 - 1)


def coeff(k):
    return 4 * pi * math.sqrt(2) * beta(k + 1, 1.5)


def moments(y, k):
    """Pure power on the positive axis. Differentiate the kernel only."""
    y = np.asarray(y)
    h = -np.expm1(-np.maximum(y, 0))[..., None]
    n = 1.5 + k
    t, w = rule(-0.5, k)
    u = h * t
    D = 2 - u - h
    kernel = 4 * pi * (1 - u) ** 2 * np.sqrt(D) / (1 - h) ** 4
    g = (h**n * kernel * (1 - t)) @ w
    gy = ((1 - h) * h ** (n - 1) * kernel * (0.5 + h * (1 - t) * (4 / (1 - h) - 0.5 / D))) @ w
    p = (4 * pi / 3 * h ** (n + 1) * ((1 - t) ** 2 * D**1.5) / (1 - h) ** 4) @ w
    return g, gy, p


def velocity(y, k, E0=1.0, alpha=1.0):
    """Independent direct velocity quadrature in t = v^2/v_max^2.
    H(z) = E0*(k/(k+1) z^(1+1/k) - z) on the whole axis for this test.
    """
    y = np.asarray(y)[..., None]
    vmax2 = np.expm1(2 * y)
    t, w = rule(k, 0.5)
    gamma = np.sqrt(1 + vmax2 * t)
    ubar = -np.expm1(-2 * y) / (1 + np.exp(-y) * gamma)
    f_weight = 2 * pi * vmax2**1.5 * alpha * ubar**k
    Hv = E0 * (k / (k + 1) * alpha ** (1 / k) * ubar * (1 - t) - 1)
    return (gamma * f_weight) @ w, (vmax2 * t / (3 * gamma) * f_weight) @ w, (Hv * f_weight) @ w


def cutoff():
    worst = 0.0
    for k in (0.001, 0.01, 0.1, *KSET, 1.49, 1.4999):
        n, c = k + 1.5, coeff(k)
        y = np.array([0.03, 1.0e-3, 1.0e-6, 1.0e-9])
        rho, gy, p = moments(y, k)
        rv, pv, Hv = velocity(y, k)
        # Independent derivative only for pure powers, using pressure
        # and density velocity integrals with a differentiable exact law.
        t, w = rule(k - 1, 0.5)
        vmax2 = np.expm1(2 * y[:, None])
        gamma = np.sqrt(1 + vmax2 * t)
        a = np.exp(-y[:, None])
        ubar = -np.expm1(-2 * y[:, None]) / (1 + a * gamma)
        gv = (2 * pi * vmax2**1.5 * k * ubar ** (k - 1) * a * gamma**2) @ w
        np.testing.assert_allclose(
            [rho, gy, p, -Hv], [rv, gv, pv, np.exp(-y) * (rho + p)], rtol=3e-9
        )
        ratios = np.array(
            [rho / (c * y**n), gy / (n * c * y ** (n - 1)), p * (n + 1) / (c * y ** (n + 1))]
        )
        require(np.all(np.abs(ratios - 1) < 6 * y), "beta asymptotics")
        worst = max(worst, np.max(np.abs(ratios[:, -1] - 1)))
        require(abs(0.5 * beta(k + 1, 0.5) / beta(k + 1, 1.5) - n) < 1e-13, "beta ratio")
        require(1 + (3 / n - 1) / 3 > 1, "gap")
    print(f"Beta/cutoff, 9 powers, max scaled error at y=1e-9 {worst:.3g}")


def oscillating():
    """Stress the cutoff when Phi'(u)/u^(k-1) oscillates with fixed amplitude.

    On 0<u<1 use Phi=u^k(1+k/4 sqrt(u) sin(1/sqrt(u))).
    The derivative divided by k*u^(k-1) is >= 1-(k+1)/4 > 0.
    Check the error envelope by positive quadrature, without trying to
    resolve the phase of the oscillations right at the singular endpoint.
    """
    for k in KSET:
        y = np.geomspace(1e-8, 0.01, 20)
        h = -np.expm1(-y[:, None])
        t, wt = rule(-0.5, k, 128)
        u = h * t
        D = 2 - u - h
        base = (1 - u) ** 2 * np.sqrt(D) / (1 - h) ** 4
        eps = k / 4 * np.sqrt(u) * np.sin(1 / np.sqrt(u))
        for kernel in (
            base * (1 - t),
            base * (0.5 + h * (1 - t) * (4 / (1 - h) - 0.5 / D)),
            (1 - t) ** 2 * D**1.5,
        ):
            ratio = abs(((kernel * eps) @ wt) / (kernel @ wt))
            require(np.all(ratio <= k / 4 * np.sqrt(h[:, 0])), "oscillatory cutoff")
    print("Oscillating cutoff error envelopes passed")


def flow_rates():
    """Instantaneous Vlasov derivative at a nonstatic compact C1 datum.

    Integrate directly over (r,w,L), with an outward bias and nonzero
    lambda_t. Use a Legendre primitive to compute m from the energy density.
    """
    from numpy.polynomial.legendre import legfit, legint, legval

    t, wr = rule(0.0, 0.0, 40)
    u, ww = rule(0.0, 0.0, 36)
    angular, wl = rule(0.0, 0.0, 26)
    r, w, L = 1 + t[:, None, None], 2 * u[None, :, None] - 1, angular[None, None, :]
    weights = 8 * pi**2 * ww[None, :, None] * wl[None, None, :]
    moment = lambda q: np.sum(weights * q, axis=(1, 2), keepdims=True)

    def primitive(q):
        coef = legfit(2 * t - 1, q.ravel(), 30)
        return 0.5 * legval(2 * t - 1, legint(coef, lbnd=-1))[:, None, None]

    gamma = np.sqrt(1 + w * w + L / r**2)
    f = 0.003 * (4 * (r - 1) * (2 - r)) ** 3 * (1 - w * w) ** 3 * (1 + 0.4 * w) * (1 - L) ** 3
    fr = 3 * f * (1 / (r - 1) - 1 / (2 - r))
    fw = f * (-6 * w / (1 - w * w) + 0.4 / (1 + 0.4 * w))
    m = primitive(moment(gamma * f))
    s2 = 1 - 2 * m / r
    mu_r = (m / r**2 + moment(w**2 * f / gamma) / r) / s2
    total = wr @ moment(gamma * f).ravel()
    mu = 0.5 * np.log(1 - total) + primitive(mu_r) - wr @ mu_r.ravel()
    b = np.exp(mu) * np.sqrt(s2)
    lt = -b * moment(w * f) / (r * s2)
    ft = -b * w / gamma * fr + (lt * w + b * mu_r * gamma - b * L / (r**3 * gamma)) * fw
    require(np.max(abs(lt)) > 1e-5, "degenerate current")
    rates = [gamma * ft]
    # H for k=1/2, and the nonlinear Casimir term separately.
    for H, Hp in [
        (0.92 * (f**3 / 3 - f), 0.92 * (f * f - 1)),
        (f**3, 3 * f * f),
        ((1 + L) * f**2, 2 * (1 + L) * f),
    ]:
        rates.append((Hp * ft + lt * H) / np.sqrt(s2))
    residuals = [abs(wr @ moment(q).ravel()) / (wr @ moment(abs(q)).ravel()) for q in rates]
    residuals.insert(
        2,
        abs(wr @ moment(rates[0] + rates[1]).ravel())
        / (wr @ moment(abs(rates[0] + rates[1])).ravel()),
    )
    require(max(residuals) < 1e-10, "instantaneous conservation rates")
    print(
        "Nonstatic M, Casimir, energy-Casimir, cubic and angular relative rates",
        " ".join(f"{x:.2g}" for x in residuals),
    )


def star(k, kap):
    """Integrate in scaled variables all the way to the first crossing."""
    n, c = k + 1.5, coeff(k)

    def rhs(x, U):
        Y, V = U
        if x == 0:
            return [0.0, 0.0]
        if kap:
            rho, _, p = moments(kap * Y, k)
            rho, p = rho / (c * kap**n), p / (c * kap**n)
        else:
            rho, p = max(0.0, Y) ** n, 0.0
        denom = 1 - 2 * kap * V / x
        require(denom > 0.5, "compactness")
        return [-(V / x**2 + x * p) / denom, x * x * rho]

    def surface(x, U):
        return U[0]

    surface.terminal = True
    sol = solve_ivp(
        rhs,
        (0.0, 12.0),
        [1.0, 0.0],
        rtol=2.0e-12,
        atol=2.0e-14,
        method="DOP853",
        max_step=0.05,
        dense_output=True,
        events=surface,
    )
    require(sol.status == 1 and sol.y[1, -1] > 0, "no transverse crossing")
    return sol.t[-1], sol.y[1, -1], sol.sol


def gap_test(k, kap, newt, rel):
    """Numerical weight transfer and four independent polynomial test modes.
    The sampled coefficient maxima and the Ritz eigenvalues are diagnostics.
    """
    n, c = 1.5 + k, coeff(k)
    X, _, base = newt
    Xr, Vm, shifted = rel
    d = Xr / X
    t, wt = rule(0.0, 0.0, 320)
    x = X * t
    Y, V = base(x)
    Yk, Vk = shifted(x * d)
    require(min(Y.min(), Yk.min()) > 0, "positive before crossing")
    _, gp, p = moments(kap * Yk, k)
    s = np.sqrt(1 - 2 * kap * Vk / (d * x))
    rmu = kap * (Vk / (d * x) + (d * x) ** 2 * p / (c * kap**n)) / s**2
    a = math.sqrt(1 - 2 * kap * Vm / Xr) * np.exp(-kap * Yk)
    field = a * (1 + 2 * rmu) / (s**3 * d)
    dens = a / (s * d**3) * n * Y ** (n - 1) / (gp / (c * kap ** (n - 1)))
    pstar = 1 / (x * x * n * Y ** (n - 1))
    Z = x**3 * Y**n
    Zp = (3 * Y / n - V / x) / pstar
    require(np.min(V / Z) >= 1 / 3 - 2e-7, "monotone density")
    modes = np.arange(4)[:, None]
    U = Z * t**modes
    Up = Zp * t**modes + modes * U / x

    def ritz(F, D):
        K = (Up * (wt * pstar * D)) @ Up.T
        M = (U * (wt * F / x**2)) @ U.T
        return eigvalsh(K, M)[0]

    bound = 1 + (3 / n - 1) / 3
    nr, gr = ritz(1.0, 1.0), ritz(field, dens)
    transfer = bound * min(dens) / max(field)
    require(nr >= bound - 1.0e-8 and gr >= transfer - 1.0e-8, "sampled gap")
    if kap <= 1e-4:
        require(transfer > 1, "weak field transfer")
    ell = 1 / math.sqrt(4 * pi * c * kap ** (n - 1))
    mass = kap * ell * Vm
    env = moments(kap, k)[0] ** (1 / 3) * mass ** (2 / 3) / kap
    err = max(abs(Yk / Y - 1))
    require(max(abs(d - 1), abs(Vm / newt[1] - 1), err) < 20 * kap, "scaled convergence")
    print(
        f"{k:4g} {kap:7.0e} {X:9.6f} {Xr:9.6f} {Vm:9.6f} {env:8.5f} "
        f"{err:9.2g} {bound:8.5f} {nr:8.5f} {gr:8.5f} {transfer:8.5f}"
    )
    return err, env


def energy(k, kap, rel, alpha, shell):
    """Direct quadrature of (6) on f=alpha*f0 plus a vacuum-region shell.

    The shell has constant spatial density from R to 2R and mass shell*M0.
    The extension of H for a pure power is the power primitive on all z>=0.
    The metric is determined by m. The infinite exterior is compactified.
    """
    X, Vm, profile = rel
    ell = (4 * pi * coeff(k) * kap ** (k + 0.5)) ** (-0.5)
    R, M0 = ell * X, kap * ell * Vm
    E0 = np.sqrt(1 - 2 * M0 / R)
    t, w = rule(0.0, 0.0, 320)
    r = R * t
    Y, V = profile(X * t)
    y = kap * Y
    a = E0 * np.exp(-y)
    rho0, p_star, H0 = velocity(y, k, E0)
    rho, _, H = velocity(y, k, E0, alpha)
    m0 = kap * ell * V
    np.testing.assert_allclose(H0, -a * (rho0 + p_star), rtol=3e-11)
    np.testing.assert_allclose(w @ (R * 4 * pi * r * r * rho0), M0, rtol=1e-9)

    def integrals(r, measure, a, m0, m, p_star, rho0, rho, H0, H):
        s0, s = np.sqrt(1 - 2 * m0 / r), np.sqrt(1 - 2 * m / r)
        dv = 4 * pi * r * r
        rmu = (m0 / r + dv * p_star) / s0**2
        dh = dv * (rho - rho0 + H / s - H0 / s0)
        B = dv * (H - H0 + a * (rho - rho0)) / s
        G = a * (1 + 2 * rmu) * (s0 - s) ** 2 / (2 * s)
        return np.array([measure @ v for v in (dh, B, G, dv * (rho - rho0))])

    vals = integrals(r, R * w, a, m0, alpha * m0, p_star, rho0, rho, H0, H)
    # A translated density layer outside the star, where J(a)=0.
    r = R * (1 + t)
    vol = 4 * pi / 3 * 7 * R**3
    factor = shell * M0 / (vol * velocity(kap, k)[0])
    rhoS, _, HS = velocity(kap, k, E0, factor)
    ma = M0 * (alpha + shell * ((1 + t) ** 3 - 1) / 7)
    vals += integrals(r, R * w, np.sqrt(1 - 2 * M0 / r), M0, ma, 0.0, 0.0, rhoS, 0.0, HS)
    r = 2 * R / t
    vals += integrals(
        r,
        2 * R * w / t**2,
        np.sqrt(1 - 2 * M0 / r),
        M0,
        M0 * (alpha + shell),
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    )
    dh, B, G, dm = vals
    require(B > 0 and G > 0 and abs(dm / M0 - (alpha + shell - 1)) < 1e-9, "sign or ADM")
    relerr = abs(dh - B + G) / (abs(B) + abs(G))
    require(relerr < 2.0e-7, "integrated energy identity")
    return relerr


def dual():
    # Cross vacuum in both directions, including the point a = E0.
    k, E0 = 1.25, 0.92

    def J(b):
        y = np.maximum(np.log(E0 / b), 0)
        g, _, H = velocity(y, k, E0)
        return H + b * g

    for a in (E0 * 0.98, E0, E0 * 1.001, E0 * 1.03):
        y0 = max(math.log(E0 / a), 0.0)
        g, gy, _ = moments(y0, k)
        h = 1.0e-5
        np.testing.assert_allclose((J(a + h) - J(a - h)) / (2 * h), g, atol=3e-10)
        np.testing.assert_allclose((J(a + h) - 2 * J(a) + J(a - h)) / h**2, -gy / a, atol=2e-8)
        for y in (0.0, 0.01, 0.04):
            rho, _, H = velocity(y, k, E0)
            Br = H + a * rho - J(a)
            for t in (-0.01, -0.001, 0.001, 0.01, 0.1 * (rho - g)):
                rhs = t * (rho - g) + J(a - t) - J(a) + t * g
                require(
                    Br >= rhs - 1e-15 and rhs >= t * (rho - g) - 5 * t * t - 1e-15,
                    "Legendre inequality",
                )
            require(Br >= 0.05 * (rho - g) ** 2 - 1e-15, "quadratic lower test")
    print("Dual inequality and J derivatives across vacuum passed")


def numerical():
    flow_rates()
    cutoff()
    oscillating()
    dual()
    print(
        "   k   kappa         X    Xkappa    Vkappa env/kap     rel Y    gap N   Ritz N   Ritz R   transfer"
    )
    errors = []
    for k in KSET:
        newt = star(k, 0.0)
        err = math.inf
        for kap in (1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5):
            rel = star(k, kap)
            newerr, env = gap_test(k, kap, newt, rel)
            require(newerr < err and 0 < env < 2, "surface or envelope convergence")
            err = newerr
            if kap in (1.0e-2, 1.0e-3):
                for alpha, shell in ((0.74, 0.0), (1.19, 0.065)):
                    errors.append(energy(k, kap, rel, alpha, shell))
    print(
        f"Integrated energy identity on {len(errors)} states, max |ΔH-B+G|/(B+G) {max(errors):.3g}"
    )


CHECKS = {
    "PC2442.lean": (
        "PC2442.field_remainder",
        "PC2442.barrier",
        "PC2442.simultaneous_bounds",
        "PC2442.boost_bounds",
        "PC2442.increase",
        "PC2442.exterior_cost",
        "PC2442.boost_derivatives",
        "PC2442.boost_progress",
        "PC2442.weighted_cost",
        "PC2442.excursion",
    ),
    "RadialGap.lean": ("RadialGap.integrated_gap",),
}
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def check_lean():
    root = Path(__file__).resolve().parent

    def hashes():
        return {file: hashlib.sha256((root / file).read_bytes()).hexdigest() for file in CHECKS}

    before = hashes()
    result = subprocess.run(
        ["sh", "check_lean.sh"],
        cwd=root,
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    if result.returncode or result.stderr:
        raise SystemExit(result.stdout + result.stderr or "Lean failed")
    require(hashes() == before, "Lean sources changed during compilation")
    lines = iter(result.stdout.strip().splitlines())
    version = next(lines, "")
    require(re.match(r"^Lean \(version 4\.35\.0,", version), "Expected Lean 4.35.0")
    print("Lean 4.35.0 with -DwarningAsError=true")
    count = 0
    for file, expected in CHECKS.items():
        require(next(lines, "") == f"Checking {file}", f"Missing compilation of {file}")
        print(file, "SHA-256", before[file])
        for name in expected:
            line = next(lines, "")
            report = re.fullmatch(r"'([^']+)' depends on axioms:\s*\[([^\]]+)\]", line)
            require(report and report[1] == name, f"Expected {name}, got {line!r}")
            axioms = [item.strip() for item in report[2].split(",")]
            require(
                len(axioms) == len(ALLOWED) and set(axioms) == ALLOWED,
                f"Unexpected dependencies for {name} {axioms}",
            )
            print(line)
            count += 1
    require(count == 11 and next(lines, None) is None, "Unexpected theorem inventory")
    print(f"PASS  {count} auxiliary Lean declarations with the expected axiom lists")


def main():
    print(
        f"PC-2442 | Python {platform.python_version()} | SymPy {sy.__version__} | "
        f"NumPy {np.__version__} | SciPy {scipy.__version__}"
    )
    exact()
    numerical()
    print("PASS  Numerical diagnostics on the indicated samples")
    if os.environ.get("SKIP_LEAN") == "1":
        print("SKIPPED  Lean compilation and axiom checks")
        return
    check_lean()
    print("PASS  All auxiliary checks completed. The full stability proof is analytic.")


if __name__ == "__main__":
    main()
