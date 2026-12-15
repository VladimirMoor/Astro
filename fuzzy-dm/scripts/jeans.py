"""Сферическая модель Джинса для сфероидального карлика: три проекции дисперсии скоростей.

Трассер: профиль Плуммера с проекционным радиусом половины света a = R_h.
Тёмная материя:
  - NFW (rho_s, r_s);
  - FDM: солитон Schive+2014  rho_sol(r) = rho_c / [1 + 0.091 (r/r_c)^2]^8,  rho_c = 0.019 m22^-2 (r_c/кпк)^-4 Msun/пк^3,
    внутри r_t = alpha r_c и NFW снаружи; rho_s задаётся непрерывностью плотности в r_t. r_c свободен (разброс связи
    ядро-гало в симуляциях), то есть при данной массе бозона перебираются и большие, и маленькие (тяжёлые) солитоны.
Звёзды: масса M_* распределена как трассер.
Анизотропия: beta(r) = beta0 + (beta_inf - beta0) r^2/(r^2 + r_a^2) (постоянная beta>0 при трассере с ядром
  нефизична в центре: An & Evans 2006).
Проекции (Strigari, Bullock & Kaplinghat 2007; Watkins+2013):
  Sigma s_los^2(R) = 2 int (1 - beta R^2/r^2) nu s_r^2 dz
  Sigma s_R^2(R)   = 2 int (1 - beta + beta R^2/r^2) nu s_r^2 dz      (радиальная на небе)
  Sigma s_T^2(R)   = 2 int (1 - beta) nu s_r^2 dz                     (тангенциальная на небе)
Единицы: пк, Msun, км/с.
"""
import numpy as np

GN = 4.30091e-3  # пк (км/с)^2 / Msun
R_GRID = np.logspace(-1, 5.0, 700)  # пк
LNR = np.log(R_GRID)
Z_GRID = np.concatenate([[0.0], np.logspace(-1, 5.0, 400)])


def plummer_nu(r, a):
    return (1 + (r / a) ** 2) ** -2.5  # нормировка не важна


def plummer_M(r, a, M):
    return M * r ** 3 / (r ** 2 + a ** 2) ** 1.5


def nfw_rho(r, rhos, rs):
    x = r / rs
    return rhos / (x * (1 + x) ** 2)


def nfw_M(r, rhos, rs):
    x = r / rs
    return 4 * np.pi * rhos * rs ** 3 * (np.log1p(x) - x / (1 + x))


def soliton_rho(r, m22, rc_pc):
    rho_c = 0.019 * m22 ** -2 * (rc_pc / 1e3) ** -4  # Msun/пк^3
    return rho_c / (1 + 0.091 * (r / rc_pc) ** 2) ** 8


def cumulative_mass(rho):
    """M(r) на R_GRID численно (трапеции по ln r с подынтегральным 4 pi r^3 rho)."""
    f = 4 * np.pi * R_GRID ** 3 * rho
    M = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(LNR))])
    return M + 4 * np.pi / 3 * R_GRID[0] ** 3 * rho[0]


def mass_profile(p):
    """p: dict. kind='nfw' (rhos, rs) или 'fdm' (m22, rc, rs, alpha). Возвращает M_DM(r) на R_GRID."""
    if p["kind"] == "nfw":
        return nfw_M(R_GRID, p["rhos"], p["rs"])
    if p["kind"] == "fdm":
        m22, rc, rs, al = p["m22"], p["rc"], p["rs"], p["alpha"]
        rt = al * rc
        rhos = soliton_rho(rt, m22, rc) * (rt / rs) * (1 + rt / rs) ** 2
        rho = np.where(R_GRID < rt, soliton_rho(R_GRID, m22, rc), nfw_rho(R_GRID, rhos, rs))
        return cumulative_mass(rho)
    if p["kind"] == "zhao":  # общий (alpha,beta,gamma)=(2,3,gamma) профиль для сравнения: ядро/пик
        g = p["gamma"]
        x = R_GRID / p["rs"]
        rho = p["rhos"] * x ** -g * (1 + x ** 2) ** (-(3 - g) / 2)
        return cumulative_mass(rho)
    raise ValueError(p["kind"])


def beta_of_r(r, b0, binf, ra):
    return b0 + (binf - b0) * r ** 2 / (r ** 2 + ra ** 2)


def project(Mtot, a, beta, Rs):
    """Проекции дисперсий (км/с) в точках Rs (пк) для полной массы Mtot(r) на R_GRID, трассер Плуммер(a).
    beta: (beta0, beta_inf, r_a): beta(r) = b0 + (binf - b0) r^2/(r^2 + r_a^2); число — постоянная beta."""
    if np.isscalar(beta):
        beta = (beta, beta, 1.0)
    b0, binf, ra = beta
    nu = plummer_nu(R_GRID, a)
    # nu s_r^2 (r) = (1/f) int_r^inf f nu G M / s^2 ds,  ln f = 2 b0 ln r + (binf - b0) ln(r^2 + ra^2)
    lnf = 2 * b0 * LNR + (binf - b0) * np.log(R_GRID ** 2 + ra ** 2)
    lnf -= lnf.max()
    integrand = np.exp(lnf) * nu * GN * Mtot / R_GRID  # d ln s
    seg = 0.5 * (integrand[1:] + integrand[:-1]) * np.diff(LNR)
    tail = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    lnnus2 = np.log(np.clip(tail, 1e-300, None)) - lnf
    Rs = np.asarray(Rs, float)[:, None]
    r = np.sqrt(Rs ** 2 + Z_GRID[None, :] ** 2)  # (nR, nz)
    lr = np.log(r)
    v = np.exp(np.interp(lr.ravel(), LNR, lnnus2)).reshape(r.shape)
    w = Rs ** 2 / r ** 2
    bt = beta_of_r(r, b0, binf, ra)
    dz = np.diff(Z_GRID)
    trap = lambda y: np.sum(0.5 * (y[:, 1:] + y[:, :-1]) * dz, 1)
    Sig = trap(plummer_nu(r, a))
    out = np.stack([trap((1 - bt * w) * v), trap((1 - bt + bt * w) * v), trap((1 - bt) * v)]) / Sig
    return np.sqrt(np.clip(out, 0, None))


if __name__ == "__main__":
    # проверка: изотропный Плуммер, самосогласованный (без ТМ): s_los(0)^2 = 3 pi G M / (64 a)
    a, M = 300.0, 1e7
    Mt = plummer_M(R_GRID, a, M)
    s = project(Mt, a, 0.0, np.array([0.01, 300.0]))
    print("Plummer self-consistent s_los(0):", s[0, 0], "expected", np.sqrt(3 * np.pi * GN * M / (64 * a)))
    print("isotropic -> los=R=T at any R:", s[:, 1])
    s = project(Mt, a, (0.0, 0.5, 300.0), np.array([1.0, 300.0, 1000.0]))
    print("beta 0 -> 0.5 at r_a=a (los,R,T); at R->0 R=T expected:\n", s)
    # Osipkov-Merritt Plummer has an analytic los profile only in special cases; check R=T at center

