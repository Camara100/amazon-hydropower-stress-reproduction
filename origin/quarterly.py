# MIT | Cláudio da Silva Câmara | Historical methods for inspection only.
import numpy as np
from scipy import stats
import statsmodels.api as sm

def ac(e, l):
    a = e - e.mean()
    return float(a[l:] @ a[:-l] / (a @ a))

def lmstat(y, X):
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    s = np.sum((y - X @ b) ** 2)
    t = np.sum((y - y.mean()) ** 2)
    return len(y) * max(0, 1 - s / t)

def fit(X, Y, ix, ms):
    n, k = X.shape
    df = n - k
    Q0, R0 = np.linalg.qr(X, mode='reduced')
    b = np.linalg.solve(R0, Q0.T @ Y)
    e = Y - X @ b
    Ri = np.linalg.inv(R0)
    B = Ri @ Ri.T
    h = np.sum(Q0 ** 2, axis=1)
    rss = float(e @ e)
    S = X * e[:, None]
    cov = {}
    for m in ms:
        if m == 'OLS':
            v = rss / df * B
        elif m == 'HC1':
            v = B @ (S.T @ S * n / df) @ B
        elif m == 'HC3':
            v = B @ ((S / (1 - h[:, None])).T @ (S / (1 - h[:, None]))) @ B
        else:
            l = int(m[-1])
            me = S.T @ S
            for j in range(1, l + 1):
                a, bb = np.where(ix[:, None] - ix[None, :] == j)
                z = S[a].T @ S[bb]
                me = me + (1 - j / (l + 1)) * (z + z.T)
            v = B @ (me * n / df) @ B
        cov[m] = v
    return (b, e, h, rss, cov)

def inf(b, v, c, df):
    est = float(c @ b)
    se = float(np.sqrt(max(0, c @ v @ c)))
    t = est / se
    p = 2 * stats.t.sf(abs(t), df)
    return [est, se, t, float(p), est - stats.t.ppf(0.975, df) * se, est + stats.t.ppf(0.975, df) * se, est - stats.t.ppf(0.95, df) * se, est + stats.t.ppf(0.95, df) * se]

def eligibility(r):
    origin, s, u, yv, route, mod, support, n, k, gl, rank, vif, lev, state, pot, eff, verdict, restriction = r
    eligible = state.startswith('Candidata') and eff > 0 and (lev < 1 - 1e-10)
    scope = s == 'S0' and origin in ('v1.0', 'v1.1_Mista_Pos') or (s == 'S7' and u == 'BM' and (yv == 'ROL_PUB') and (route in ('Pos_Delta', 'Pos_Mista')))
    disposition = 'Estimar E3' if eligible and scope else 'Bloqueado' if not eligible else 'Reservado E4'
    category = 'EXP restrito' if s == 'S7' and scope else 'EXP' if 'EXP' in state else 'Principal candidato' if mod == 'M0' and support == 'Proprio' else 'Alternativa'
    dy = int(route in ('Delta', 'Mista', 'Pos_Delta', 'Pos_Mista'))
    dx = int(route in ('Delta', 'Pos_Delta'))
    return (disposition, category, dy, dx)

def quarterly_fit(rows, yv, mod, support, dy, dx, masks, n, k, gl, lev, vif):
    keys = [(a['Ano'], a['Trim']) for a in rows]
    y0 = np.array([a[yv + '_real_mil'] for a in rows], float)
    y0 = y0 / 1000 if yv == 'EC_LIQ' else np.log(y0)
    x0 = np.log([a['Geracao_MWh'] for a in rows])
    assert [(a['Ano'], a['Trim']) for a in masks] == keys
    start = max(dy + int(mod in ('M2', 'M4') or support == 'Comum'), dx + int(mod in ('M1', 'M3', 'M4') or support == 'Comum'))
    ix = np.array([i for i, a in enumerate(masks) if a['Efetiva'] == 1])
    assert np.array_equal(ix, np.arange(start, len(keys)))
    yy = np.diff(y0, n=dy)
    xx = np.diff(x0, n=dx)
    Y = yy[ix - dy]
    q = np.array([keys[i][1] for i in ix])
    cols = ['Const', 'T2', 'T3', 'T4']
    X = [np.ones(len(ix))] + [(q == z).astype(float) for z in (2, 3, 4)]
    if mod != 'M1':
        cols.append('G0')
        X.append(xx[ix - dx])
    if mod in ('M1', 'M3', 'M4'):
        cols.append('G1')
        X.append(xx[ix - dx - 1])
    if mod in ('M2', 'M4'):
        cols.append('Y1')
        X.append(yy[ix - dy - 1])
    X = np.column_stack(X)
    N, K = X.shape
    df = N - K
    assert (N, K, df) == (n, k, gl) and np.linalg.matrix_rank(X) == K
    fit = sm.OLS(Y, X).fit()
    b = fit.params
    e = fit.resid
    B = np.linalg.inv(X.T @ X)
    h = np.sum(np.linalg.qr(X, mode='reduced')[0] ** 2, axis=1)
    assert abs(h.max() - lev) < 1e-08 and h.max() < 1 - 1e-10
    vif2 = float(np.diag(np.linalg.inv(np.corrcoef(X[:, 1:], rowvar=False))).max())
    assert abs(vif2 - vif) < 1e-07
    rss = e @ e
    s2 = rss / df
    phi = float(b[cols.index('Y1')]) if 'Y1' in cols else None
    stable = int(abs(phi) < 1) if phi is not None else None
    covs = {'OLS': s2 * B, 'HC1': fit.get_robustcov_results(cov_type='HC1').cov_params(), 'HC3': fit.get_robustcov_results(cov_type='HC3').cov_params()}
    for lag in (1, 2, 4):
        covs[f'HAC{lag}'] = fit.get_robustcov_results(cov_type='HAC', maxlags=lag, use_correction=True).cov_params()
    return (cols, fit, covs, vif2, stable)
