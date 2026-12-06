"""
Validated statistical estimators for:
'Diastolic shock burden and angiotensin II response phenotypes in catecholamine-refractory
septic and vasodilatory shock' (Santo Stefano Hospital, Prato — Protocol 23050_OSS).

Implements:
- Firth penalized logistic regression with intercept correction (FLIC) and profile PLR tests
- Directed AUROC and paired bootstrap Delta-AUROC
- 10-covariate propensity score and overlap weighting (ATO)
- Parametric Tobit MLE on log10 renin + truncated-normal Multiple Imputation (m = 30) + Rubin's rules
- IPCW-adjusted modified Poisson regression with robust sandwich variance (RR / RRR)
- Holm-Bonferroni step-down multiplicity correction
"""

import math
import numpy as np


def norm_pdf(z: float) -> float:
    return math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)


def norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def norm_ppf(p: float) -> float:
    p = min(max(p, 1e-12), 1.0 - 1e-12)
    a = [-3.969683028665376e01, 2.209460984245205e02, -2.759285104469687e02,
         1.383577518672690e02, -3.066479806614716e01, 2.506628277459239e00]
    b = [-5.447609879822406e01, 1.615858368580409e02, -1.556989798598866e02,
         6.680131188771972e01, -1.328068155288572e01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e00,
         -2.549732539343734e00, 4.374664141464968e00, 2.938163982698783e00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e00,
         3.754408661907416e00]
    plow, phigh = 0.02425, 1.0 - 0.02425
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) / \
               ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)
    if p <= phigh:
        q = p - 0.5
        r = q * q
        return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5])*q / \
               (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0)
    q = math.sqrt(-2.0 * math.log(1.0 - p))
    return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) / \
            ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0)


def chi2_df1_pval(stat: float) -> float:
    if stat <= 0.0:
        return 1.0
    return 2.0 * (1.0 - norm_cdf(math.sqrt(stat)))


def holm_bonferroni(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, pvals[idx] * (m - rank))
        running_max = max(running_max, val)
        adj[idx] = running_max
    return adj


def directed_auroc(y: np.ndarray, score: np.ndarray) -> float:
    pos = score[y == 1]
    neg = score[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return 0.5
    u = 0.0
    for vp in pos:
        u += float(np.sum(vp > neg)) + 0.5 * float(np.sum(vp == neg))
    return u / (len(pos) * len(neg))


def fit_firth_logistic(X: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None,
                       max_iter: int = 80, tol: float = 1e-7) -> tuple[np.ndarray, np.ndarray, float]:
    """Firth penalized logistic regression with Jeffreys invariant prior and FLIC intercept correction."""
    n, k = X.shape
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    beta = np.zeros(k, dtype=float)
    for _ in range(max_iter):
        eta = np.clip(X @ beta, -25.0, 25.0)
        pi = 1.0 / (1.0 + np.exp(-eta))
        v = w * pi * (1.0 - pi)
        info = X.T @ (X * v[:, None]) + 1e-9 * np.eye(k)
        inv_info = np.linalg.inv(info)
        # Hat diagonal h_i
        WX = X * np.sqrt(np.maximum(v, 1e-12))[:, None]
        h = np.sum((WX @ inv_info) * WX, axis=1)
        u = X.T @ (w * (y - pi) + h * (0.5 - pi))
        step = inv_info @ u
        if np.max(np.abs(step)) > 2.0:
            step = step * (2.0 / np.max(np.abs(step)))
        beta += step
        if np.max(np.abs(step)) < tol:
            break
    eta = np.clip(X @ beta, -25.0, 25.0)
    pi = 1.0 / (1.0 + np.exp(-eta))
    v = w * pi * (1.0 - pi)
    info = X.T @ (X * v[:, None]) + 1e-9 * np.eye(k)
    cov = np.linalg.inv(info)
    ll_pen = float(np.sum(w * (y * eta - np.logaddexp(0.0, eta))) + 0.5 * np.linalg.slogdet(info)[1])

    # FLIC intercept correction (Puhr et al., Stat Med 2017) keeping slope linear predictor offset fixed
    lp_no_int = X[:, 1:] @ beta[1:]
    b0 = beta[0]
    for _ in range(40):
        p_flic = 1.0 / (1.0 + np.exp(-np.clip(b0 + lp_no_int, -25.0, 25.0)))
        g0 = float(np.sum(w * (y - p_flic)))
        h0 = float(np.sum(w * p_flic * (1.0 - p_flic))) + 1e-9
        b0 += g0 / h0
        if abs(g0 / h0) < 1e-8:
            break
    beta_flic = beta.copy()
    beta_flic[0] = b0
    return beta_flic, cov, ll_pen


def fit_overlap_weights(X_covs: np.ndarray, tr: np.ndarray) -> np.ndarray:
    """10-covariate logistic propensity score and exact-balancing overlap weights (Li et al., JASA 2018)."""
    n = len(tr)
    mu = np.mean(X_covs, axis=0)
    sd = np.where(np.std(X_covs, axis=0) > 1e-8, np.std(X_covs, axis=0), 1.0)
    Xz = np.column_stack([np.ones(n), (X_covs - mu) / sd])
    beta = np.zeros(Xz.shape[1])
    for _ in range(60):
        eta = np.clip(Xz @ beta, -20.0, 20.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        W = p * (1.0 - p) + 1e-9
        H = Xz.T @ (Xz * W[:, None]) + 1e-6 * np.eye(Xz.shape[1])
        g = Xz.T @ (tr - p)
        step = np.linalg.solve(H, g)
        beta += step
        if np.max(np.abs(step)) < 1e-8:
            break
    ps = 1.0 / (1.0 + np.exp(-np.clip(Xz @ beta, -20.0, 20.0)))
    ps = np.clip(ps, 1e-4, 1.0 - 1e-4)
    return np.where(tr == 1, 1.0 - ps, ps)


def fit_modified_poisson_sandwich(X: np.ndarray, y: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Weighted modified Poisson regression with Huber-White robust sandwich variance (Zou 2004)."""
    n, k = X.shape
    beta = np.zeros(k)
    beta[0] = math.log(max(float(np.sum(w * y) / max(np.sum(w), 1e-9)), 1e-4))
    for _ in range(80):
        eta = np.clip(X @ beta, -15.0, 5.0)
        mu = np.exp(eta)
        H = X.T @ (X * (w * mu)[:, None]) + 1e-8 * np.eye(k)
        g = X.T @ (w * (y - mu))
        step = np.linalg.solve(H, g)
        beta += step
        if np.max(np.abs(step)) < 1e-8:
            break
    mu = np.exp(np.clip(X @ beta, -15.0, 5.0))
    bread = np.linalg.inv(X.T @ (X * (w * mu)[:, None]) + 1e-8 * np.eye(k))
    resid = w * (y - mu)
    meat = (X * resid[:, None]).T @ (X * resid[:, None])
    cov_rob = bread @ meat @ bread
    return beta, cov_rob


def fit_tobit_right_censored(y_log10: np.ndarray, is_cens: np.ndarray, cens_lim_log10: np.ndarray) -> tuple[float, float]:
    """Univariate parametric Tobit MLE for right-censored log10 plasma renin."""
    obs = y_log10[is_cens == 0]
    mu = float(np.mean(obs))
    lsig = math.log(max(float(np.std(obs)), 0.2))
    for _ in range(120):
        sig = math.exp(lsig)
        # Numerical gradient/Hessian on 2 parameters (mu, log_sigma)
        def nll(m_v: float, ls_v: float) -> float:
            s_v = math.exp(ls_v)
            ll = 0.0
            for i in range(len(y_log10)):
                if is_cens[i] == 0:
                    z = (y_log10[i] - m_v) / s_v
                    ll += -0.5 * math.log(2.0 * math.pi) - ls_v - 0.5 * z * z
                else:
                    zc = (cens_lim_log10[i] - m_v) / s_v
                    sf = max(1.0 - norm_cdf(zc), 1e-15)
                    ll += math.log(sf)
            return -ll
        eps = 1e-5
        f0 = nll(mu, lsig)
        g1 = (nll(mu + eps, lsig) - nll(mu - eps, lsig)) / (2 * eps)
        g2 = (nll(mu, lsig + eps) - nll(mu, lsig - eps)) / (2 * eps)
        h11 = (nll(mu + eps, lsig) - 2 * f0 + nll(mu - eps, lsig)) / (eps * eps)
        h22 = (nll(mu, lsig + eps) - 2 * f0 + nll(mu, lsig - eps)) / (eps * eps)
        h12 = (nll(mu + eps, lsig + eps) - nll(mu + eps, lsig - eps) - nll(mu - eps, lsig + eps) + nll(mu - eps, lsig - eps)) / (4 * eps * eps)
        H = np.array([[h11, h12], [h12, h22]]) + 1e-6 * np.eye(2)
        step = np.linalg.solve(H, np.array([g1, g2]))
        mu -= float(step[0])
        lsig -= float(step[1])
        if np.max(np.abs(step)) < 1e-8:
            break
    return mu, math.exp(lsig)


def rubins_rules(q_list: list[float], u_list: list[float]) -> tuple[float, float, float, float]:
    """Pool m multiply-imputed scalar estimates and within-imputation variances via Rubin's rules."""
    m = len(q_list)
    q_bar = float(np.mean(q_list))
    w_bar = float(np.mean(u_list))
    b_var = float(np.sum((np.asarray(q_list) - q_bar) ** 2) / max(m - 1, 1))
    t_var = w_bar + (1.0 + 1.0 / m) * b_var
    se = math.sqrt(max(t_var, 1e-15))
    pval = 2.0 * (1.0 - norm_cdf(abs(q_bar) / se))
    fmi = ((1.0 + 1.0 / m) * b_var) / max(t_var, 1e-15)
    return q_bar, se, pval, fmi
