"""Structure of an optically thick nugget inside a mirror star, integrated with the equations of Cabral+2026
(their physics.py: gravity of a uniform mirror core + self-gravity, heating L(m) = X/m_H (rho_MS/rho_sun) xi m,
radiative or adiabatic gradient, gas + radiation pressure, fully ionised mean molecular weight).

Differences from the authors' module, forced by what is available locally:
  * opacity: only their analytic branch (min(Kramers ff+bf, H-) + Saha-weighted electron scattering). Their Freedman 2014
    table (T < 4000 K) is not in our copy, so only models that are hotter than ~5000 K everywhere are trusted;
  * composition: Cloudy "ISM" abundances typed in from memory of that set (X = 0.712, Y = 0.279, Z = 0.0095), since
    their abundance file is not in our copy either.
The authors' solver itself is not published in the files we have; the outer boundary used here: integrate
until the density vanishes, put the photosphere at optical depth 2/3 from outside and require L_heating = 4 pi R^2 sigma T^4
there (this reproduces the authors' stored "L_ratio = 1" contours, see scripts/43_saturation.py).
SI units throughout, as in physics.py.
"""
import numpy as np
from scipy.integrate import solve_ivp

G, C, KB, SIG = 6.674e-11, 299792458.0, 1.38e-23, 5.670374419e-8
MH, MP, ME, HPL, EV = 1.6735575e-27, 1.67262192e-27, 9.1093837139e-31, 2 * np.pi * 1.054571817e-34, 1.602176634e-19
RHO_SUN, LSUN, A_RAD = 150000.0, 3.846e26, 4 * 5.670374419e-8 / 299792458.0
X, Y, Z = 0.712, 0.279, 0.0095
MMM = 0.6395 * MP
SAHA = ((2 * np.pi * ME) ** 1.5) * HPL**-3 * KB**1.5 * MMM


def kappa(T, rho):
    hminus = 0.1 * np.sqrt(rho / 10) * (T / 3250) ** 9
    free = (4e22 * (X + Y) * (1 + X) + 4e25 * Z * (1 + X)) * (rho / 1000) * T**-3.5 * 0.1
    KH = SAHA * T**1.5 * np.exp(-13.59844 * EV / (KB * T)) / max(rho, 1e-100)
    xion = np.sqrt(KH / (1 + KH))
    return min(free, hminus) + xion * (1 + X) * 0.02


def kappa_v(T, rho):
    hminus = 0.1 * np.sqrt(rho / 10) * (T / 3250) ** 9
    free = (4e22 * (X + Y) * (1 + X) + 4e25 * Z * (1 + X)) * (rho / 1000) * T**-3.5 * 0.1
    with np.errstate(all="ignore"):
        KH = SAHA * T**1.5 * np.exp(-13.59844 * EV / (KB * T)) / rho
    return np.minimum(free, hminus) + np.sqrt(KH / (1 + KH)) * (1 + X) * 0.02


def nabla_ad(beta):
    term = (1 - beta) * (4 + beta) / beta**2
    return (1 + term) / (2.5 + 4 * term)


def rho_of(P, T):
    return (P - A_RAD * T**4 / 3) * MMM / (KB * T)


def integrate(xi, rho_ms_frac, rho_c, T_c, self_gravity=True, rtol=1e-6, tau0=2 / 3):
    """Integrate outward from the centre until the density vanishes; the photosphere is where the optical depth counted
    from outside equals tau0. mismatch = ln(L_heating / L_blackbody) there: zero for a consistent model (the authors'
    "L_ratio = 1" contour). Returns None if the nugget is optically thin."""
    rho_ms = rho_ms_frac * RHO_SUN
    alpha = X / MH * rho_ms_frac * xi
    P_c = KB / MMM * rho_c * T_c + A_RAD * T_c**4 / 3
    # length scale of the nugget core in the harmonic potential
    h = np.sqrt(3 * KB * T_c / (MMM * 4 * np.pi * G * (rho_ms + rho_c)))
    r0 = 1e-4 * h

    ncall = [0]

    def rhs(r, y):
        ncall[0] += 1
        if ncall[0] > 60000:
            raise ValueError("runaway integration")
        lnP, lnT, m = y
        P, T = np.exp(lnP), np.exp(lnT)
        rho = max(rho_of(P, T), 1e-300)
        m_ms = 4 / 3 * np.pi * r**3 * rho_ms
        g = G * (m_ms + (m if self_gravity else 0.0)) / r**2
        beta = min(max(1 - A_RAD * T**4 / (3 * P), 1e-8), 1.0)
        nr = 3 * kappa(T, rho) * alpha * m * P / (16 * np.pi * A_RAD * C * G * (m_ms + m) * T**4)
        nab = min(nr, nabla_ad(beta))
        dlnP = -rho * g / P
        return [dlnP, nab * dlnP, 4 * np.pi * r**2 * rho]

    def vanish(r, y):
        return rho_of(np.exp(y[0]), np.exp(y[1])) / rho_c - 1e-13
    vanish.terminal = True

    y0 = [np.log(P_c), np.log(T_c), 4 / 3 * np.pi * r0**3 * rho_c]
    try:
        with np.errstate(all="ignore"):
            s = solve_ivp(rhs, [r0, 1e5 * h], y0, events=[vanish], method="LSODA", rtol=rtol, atol=1e-12,
                          dense_output=True, first_step=r0)
    except ValueError:
        return None
    if s.status < 0 or len(s.t) < 3:
        return None
    r_end = s.t[-1]
    # optical depth from outside: fine grid in ln(1 - r/r_end) is overkill; use the solver's own nodes refined
    rr = np.unique(np.concatenate([s.t, np.linspace(0.3 * r_end, r_end, 1500)]))
    rr = rr[rr >= r0]
    yy = s.sol(rr)
    P, T = np.exp(yy[0]), np.exp(yy[1])
    rho = np.maximum(rho_of(P, T), 1e-300)
    kr = kappa_v(T, rho) * rho
    tau = np.concatenate([np.cumsum((0.5 * (kr[1:] + kr[:-1]) * np.diff(rr))[::-1])[::-1], [0.0]])
    if not np.isfinite(tau[0]) or tau[0] < tau0:
        return None
    i = np.where(tau >= tau0)[0][-1]          # last node still deeper than tau0
    w = (tau[i] - tau0) / (tau[i] - tau[i + 1])
    R = rr[i] + w * (rr[i + 1] - rr[i])
    lnP, lnT, m = s.sol(R)
    Tp = np.exp(lnT)
    L = alpha * m
    g = G * (4 / 3 * np.pi * R**3 * rho_ms + m) / R**2
    return dict(L=L, R=R, T=Tp, Teff=(L / (4 * np.pi * R**2 * SIG)) ** 0.25, M=m, g=g, tau_c=tau[0],
                mismatch=np.log(L / (4 * np.pi * R**2 * SIG * Tp**4)), m_ms_R=4 / 3 * np.pi * R**3 * rho_ms,
                R_end=r_end)


def contour_point(xi, rho_ms_frac, T_c, lr_lo=-9.0, lr_hi=7.0, n=33, **kw):
    """Central density (at fixed central temperature) where ln(L_heating/L_blackbody) changes sign: the equilibrium
    model. The sign change is usually a jump (outward integration is very sensitive to the centre), so the point is
    bracketed by bisection and both sides are returned: (model with mismatch < 0, model with mismatch > 0)."""
    f = lambda lr: integrate(xi, rho_ms_frac, 10**lr, T_c, **kw)
    xs = np.linspace(lr_lo, lr_hi, n)
    os_ = [f(x) for x in xs]
    br = [(a, b, oa, ob) for a, b, oa, ob in zip(xs[:-1], xs[1:], os_[:-1], os_[1:])
          if oa is not None and ob is not None and oa["mismatch"] < 0 <= ob["mismatch"]]
    if not br:
        return None
    a, b, oa, ob = br[-1]
    for _ in range(40):
        m = 0.5 * (a + b)
        om = f(m)
        if om is None:
            return None
        if om["mismatch"] < 0:
            a, oa = m, om
        else:
            b, ob = m, om
        if b - a < 1e-7:
            break
    for o, lr in ((oa, a), (ob, b)):
        o.update(rho_c=10**lr, T_c=T_c)
    return oa, ob


def at_mass(xi, rho_ms_frac, M_kg, T_c, lr0=None, **kw):
    """Model with central temperature T_c and total (photospheric) mass M_kg: secant iteration in log rho_c."""
    rho_ms = rho_ms_frac * RHO_SUN
    if lr0 is None:   # isothermal Gaussian estimate
        hg = np.sqrt(3 * KB * T_c / (MMM * 4 * np.pi * G * rho_ms))
        lr0 = np.log10(M_kg / ((2 * np.pi) ** 1.5 * hg**3))
    tgt = np.log10(M_kg)
    x0, o0 = lr0, integrate(xi, rho_ms_frac, 10**lr0, T_c, **kw)
    if o0 is None:
        return None
    x1 = x0 + (tgt - np.log10(o0["M"]))
    for _ in range(25):
        o1 = integrate(xi, rho_ms_frac, 10**x1, T_c, **kw)
        if o1 is None:
            return None
        d1 = np.log10(o1["M"]) - tgt
        if abs(d1) < 2e-4:
            o1.update(rho_c=10**x1, T_c=T_c)
            return o1
        d0 = np.log10(o0["M"]) - tgt
        slope = (d1 - d0) / (x1 - x0) if x1 != x0 and d1 != d0 else 1.0
        if not (0.2 < slope < 5):
            slope = 1.0
        x0, o0, x1 = x1, o1, x1 - d1 / slope
    return None


def model(xi, rho_ms_frac, M_kg, lT_lo=3.0, lT_hi=8.6, n=57, **kw):
    """Equilibrium model of given nugget mass. Along the line of constant mass in the (rho_c, T_c) plane the quantity
    ln(L_heating/L_blackbody) at the photosphere goes from positive (centre too cold: the nugget would heat up) to
    negative (too hot: it would cool) as T_c rises; the equilibrium is the sign change, usually a jump, located by
    bisection in T_c. Returns the '+' side with R_minus/Teff_minus from the '-' side."""
    lTs = np.linspace(lT_lo, lT_hi, n)
    prev = None
    for t in lTs:
        o = at_mass(xi, rho_ms_frac, M_kg, 10**t, **kw)
        if o is None:
            prev = None
            continue
        if prev is not None and prev[1]["mismatch"] >= 0 > o["mismatch"]:
            a, oa, b, ob = prev[0], prev[1], t, o
            for _ in range(30):
                m = 0.5 * (a + b)
                om = at_mass(xi, rho_ms_frac, M_kg, 10**m, lr0=np.log10(oa["rho_c"]), **kw)
                if om is None:
                    break
                if om["mismatch"] >= 0:
                    a, oa = m, om
                else:
                    b, ob = m, om
                if b - a < 1e-5:
                    break
            oa.update(R_minus=ob["R"], Teff_minus=ob["Teff"], mismatch_minus=ob["mismatch"], Tc_minus=ob["T_c"])
            return oa
        prev = (t, o)
    return None
