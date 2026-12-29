# MIT | Cláudio da Silva Câmara | Historical methods for inspection only.
import collections, warnings
import numpy as np, statsmodels.api as sm
from scipy.stats import t
from statsmodels.stats.diagnostic import acorr_breusch_godfrey, het_breuschpagan, breaks_cusumolsresid
from statsmodels.stats.stattools import jarque_bera

def steps(u, months):
    s = {}
    dates = {'D17': '2017-02', 'D23': '2023-06'} if u == 'SA' else {'D23': '2023-10', 'D24': '2024-08'}
    for nm, date in dates.items():
        s[nm] = np.array([int(m >= date) for m in months])
    return s

def screen(X, y, ix, p, bs, names):
    n, k = X.shape
    if np.linalg.matrix_rank(X) < k or n - k < 30:
        return None
    with warnings.catch_warnings(record=True) as ww:
        warnings.simplefilter('always')
        m = sm.OLS(y[ix], X).fit()
        hc = m.get_robustcov_results(cov_type='HC1', use_t=True)
        nw = m.get_robustcov_results(cov_type='HAC', maxlags=4, use_correction=True, use_t=True)
        b = m.params
        rt = min(abs(np.roots(np.r_[-b[1:p + 1][::-1], 1])))
        bg4 = acorr_breusch_godfrey(m, nlags=4)[1]
        bg12 = acorr_breusch_godfrey(m, nlags=12)[1]
        bp = het_breuschpagan(m.resid, X)[1]
        jb, jbp, *_ = jarque_bera(m.resid)
        cu = breaks_cusumolsresid(m.resid, ddof=k)[1]
        hat = m.get_influence().hat_matrix_diag.max()
        corr = np.corrcoef(X[:, 1:], rowvar=False)
        vif = float(np.diag(np.linalg.inv(corr)).max())
        cond = np.linalg.cond((X[:, 1:] - X[:, 1:].mean(axis=0)) / X[:, 1:].std(axis=0))
        cov = m.normalized_cov_params[1:, 1:]
        cc = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))

        def ld(a):
            return np.linalg.slogdet(a)[1] if a.size else 0.0
        gv = []
        for v, ns in bs.items():
            j = [names.index(nm) - 1 for nm in ns]
            o = [i for i in range(k - 1) if i not in j]
            g = np.exp((ld(cc[np.ix_(j, j)]) + ld(cc[np.ix_(o, o)]) - ld(cc)) / (2 * len(j)))
            gv.append(g)
    gmax = max(gv)
    ok = rt > 1 and bg4 >= 0.05 and (bg12 >= 0.05) and (vif <= 10) and (gmax <= np.sqrt(10)) and (cu >= 0.05) and (hat < 1 - 1e-09) and (n / k >= 5)
    return (ok, m.aic + 2, m.bic + np.log(n), rt, bg4, bg12, vif, gmax, cu, hat)

def select_early(rows, ids, criterion):
    rr = [rows[i] for i in ids if i in rows]
    ok = [r for r in rr if r[-1] == 1]
    return min(ok or rr, key=lambda r: r[21 if criterion == 'BIC' else 20])[0]

def rank_within_strata(g, r):
    strata = collections.defaultdict(list)
    for i, a in g.items():
        if i in r and r[i]['Triagem_com_Rec']:
            strata[a['Usina'], a['Janela'], a['Y']].append(i)
    ranks = {i: j + 1 for s, ids in strata.items() for j, i in enumerate(sorted(ids, key=lambda x: r[x]['BIC']))}
    return ranks

def fit_selected(a, sr):
    i = a['ID']
    u = a['Usina']
    mm = [x['Mes'] for x in sr if x['Usina'] == u and x['Serie'] == 'G']
    s = {v: np.array([x['Valor'] for x in sr if x['Usina'] == u and x['Serie'] == v]) for v in {x['Serie'] for x in sr if x['Usina'] == u}}
    ix = np.arange(mm.index(a['Inicio']), mm.index(a['Fim']) + 1)
    tr = lambda x, z: np.r_[np.nan, np.diff(x)] if z == 'D' else x
    y = tr(s['G'], a['Y'])
    p = int(a['p'])
    x = {'Intercept': np.ones(len(ix))}
    x.update({f'Y_L{l}': y[ix - l] for l in range(1, p + 1)})
    blocks = {}
    for v, z, q in (q.split(':') for q in a['Ordens_X'].split(';')):
        z = tr(s[v], z)
        blocks[v] = list(range(len(x), len(x) + int(q) + 1))
        x.update({f'{v}_L{l}': z[ix - l] for l in range(int(q) + 1)})
    for v in (a['Controles'] or '').split(';'):
        if v:
            x[v] = s[v][ix]
    X = np.column_stack(list(x.values()))
    names = list(x)
    m = sm.OLS(y[ix], X).fit()
    n, k = X.shape
    gl = n - k
    assert np.linalg.matrix_rank(X) == k and gl >= 30
    cov = {'HC1': m.get_robustcov_results(cov_type='HC1').cov_params()}
    for l in [4, 6, 12]:
        cov[f'HAC{l}'] = m.get_robustcov_results(cov_type='HAC', maxlags=l, use_correction=True).cov_params()
    vif = max(np.diag(np.linalg.inv(np.corrcoef(X[:, 1:], rowvar=False))))
    root = max(abs(np.roots(np.r_[1, -m.params[1:1 + p]])))
    bg4 = acorr_breusch_godfrey(m, 4)[1]
    bg12 = acorr_breusch_godfrey(m, 12)[1]
    bp = het_breuschpagan(m.resid, X)[1]
    jb, jbp, *_ = jarque_bera(m.resid)
    cu = breaks_cusumolsresid(m.resid, ddof=k)[1]
    bic = m.bic + np.log(n)
    aic = m.aic + 2
    hat = max(m.get_influence().hat_matrix_diag)
    C = np.corrcoef(X[:, 1:], rowvar=False)
    ld = lambda z: np.linalg.slogdet(z)[1] if z.size else 0
    gv = max((np.exp((ld(C[np.ix_([j - 1 for j in js], [j - 1 for j in js])]) + ld(C[np.ix_([j for j in range(k - 1) if j + 1 not in js], [j for j in range(k - 1) if j + 1 not in js])]) - ld(C)) / (2 * len(js))) for js in blocks.values()))
    out = {'Influencia': []}
    cook = m.get_influence().cooks_distance[0]
    dates = [mm[j] for j in ix]
    event = '2023-10' if u == 'SA' else '2017-10'
    sets = {'Cook_max': [int(np.argmax(cook))], 'Evento': [j for j, d in enumerate(dates) if d == event], 'Evento_3m': [j for j, d in enumerate(dates) if d in (['2023-09', '2023-10', '2023-11'] if u == 'SA' else ['2017-09', '2017-10', '2017-11'])]}
    for label, om in sets.items():
        if not om:
            continue
        keep = np.ones(n, dtype=bool)
        keep[om] = False
        fit = sm.OLS(y[ix][keep], X[keep]).fit()
        assert fit.model.rank == k
        cov2 = fit.get_robustcov_results(cov_type='HC1').cov_params()
        cv2 = t.ppf(0.975, fit.df_resid)
        for v in ['N', 'TC']:
            j = blocks[v][0]
            be = fit.params[j]
            se = np.sqrt(cov2[j, j])
            out['Influencia'].append([i, label, ';'.join((dates[j] for j in om)), v, m.params[j], be, be - cv2 * se, be + cv2 * se, float(max(cook[om]))])
    return (names, m, cov, dict(vif=vif, root=root, bg4=bg4, bg12=bg12, bp=bp, jb=jb, cu=cu, bic=bic, aic=aic, hat=hat, gv=gv), out['Influencia'])
import itertools

def robustness_grid(series, months, ir, e2plan):
    out = {key: [] for key in ('Grade', 'Falhas', 'Impactos')}

    def cls(u, w, v):
        a = next((a for a in ir if a['Usina'] == u and a['Janela'] == w and (a['Serie'] == v) and (a['Diferenca'] == 0)))
        return 'I0' if a['ADF'] < a['ADF_cv5'] and a['KPSS'] <= a['KPSS_cv5'] else 'I1' if a['ADF'] >= a['ADF_cv5'] and a['KPSS'] > a['KPSS_cv5'] else 'INC'
    fits = {}
    groups = {}
    counter = 0

    def build(u, yz, ox, p, ct, ix):
        d = series[u]
        tr = lambda a, z: np.r_[np.nan, np.diff(a)] if z == 'D' else a
        yy = tr(d['G'], yz)
        x = {'Intercept': np.ones(len(ix))}
        bs = {}
        for l in range(1, p + 1):
            x[f'Y_L{l}'] = yy[ix - l]
        for v, z, q in ox:
            vv = tr(d[v], z)
            bs[v] = []
            for l in range(q + 1):
                bs[v].append(len(x))
                x[f'{v}_L{l}'] = vv[ix - l]
        for c in ct:
            x[c] = d[c][ix]
        return (yy[ix], np.column_stack(list(x.values())), list(x), bs)

    def fit(u, w, yz, ox, p, ct, ix, kind, g, source=''):
        nonlocal counter
        counter += 1
        id = f'F{counter:04d}'
        y, X, names, bs = build(u, yz, ox, p, ct, ix)
        n, k = X.shape
        row = [id, u, w, yz, kind, g, source, p, ';'.join((f'{v}:{z}:{q}' for v, z, q in ox)), ';'.join(ct), months[u][ix[0]], months[u][ix[-1]], n, k, n - k, n / k]
        if not np.isfinite(X).all() or not np.isfinite(y).all() or np.linalg.matrix_rank(X) < k or (n - k < 30):
            out['Grade'].append(row + ['Bloqueado'] + [None] * 14)
            out['Falhas'].append([id, 'Rank, dados ou GL'])
            return
        m = sm.OLS(y, X).fit()
        rt = float(max(abs(np.roots(np.r_[1, -m.params[1:p + 1]]))))
        bg4 = float(acorr_breusch_godfrey(m, nlags=4)[1])
        bg12 = float(acorr_breusch_godfrey(m, nlags=12)[1])
        bp = float(het_breuschpagan(m.resid, X)[1])
        jb, jbp, *_ = jarque_bera(m.resid)
        cu = float(breaks_cusumolsresid(m.resid, ddof=k)[1])
        hat = float(m.get_influence().hat_matrix_diag.max())
        vif = float(np.diag(np.linalg.inv(np.corrcoef(X[:, 1:], rowvar=False))).max())
        C = m.normalized_cov_params[1:, 1:]
        C = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
        ld = lambda a: np.linalg.slogdet(a)[1] if a.size else 0.0
        gv = []
        for b in bs.values():
            j = [i - 1 for i in b]
            o = [i for i in range(k - 1) if i not in j]
            gv.append(float(np.exp((ld(C[np.ix_(j, j)]) + ld(C[np.ix_(o, o)]) - ld(C)) / (2 * len(j)))))
        gmax = max(gv)
        ok = rt < 1 and min(bg4, bg12) >= 0.05 and (vif <= 10) and (gmax <= np.sqrt(10)) and (cu >= 0.05) and (hat < 1 - 1e-09) and (n / k >= 5)
        diag = [m.rsquared_adj, m.aic + 2, m.bic + np.log(n), bg4, bg12, bp, jb, jbp, cu, rt, vif, gmax, hat, int(ok)]
        out['Grade'].append(row + ['Estimado'] + diag)
        fits[id] = (m, X, y, names, bs, u, w, yz, ox, p, ct, ix, diag, kind, g)
        groups.setdefault(g, []).append(id)
        hc = m.get_robustcov_results(cov_type='HC1', use_t=True)
        nw = m.get_robustcov_results(cov_type='HAC', maxlags=4, use_correction=True, use_t=True)
        nw12 = m.get_robustcov_results(cov_type='HAC', maxlags=12, use_correction=True, use_t=True)
        for v, ids in bs.items():
            j = ids[0]
            out['Impactos'].append([id, v, float(m.params[j]), float(hc.bse[j]), *map(float, hc.conf_int()[j]), float(nw.bse[j]), *map(float, nw.conf_int()[j]), float(nw12.bse[j]), *map(float, nw12.conf_int()[j]), float(nw.f_test(np.eye(k)[ids]).pvalue)])
        return id
    for u, w, start in [('SA', 'FULL', 0), ('SA', 'SA_POST', 10), ('SA', 'POST', 44), ('BM', 'FULL', 0), ('BM', 'POST', 44)]:
        cap = 2 if w == 'POST' else 4
        ix = np.arange(start + cap + 1, 106)
        hist = [v for v in ['D17', 'D23', 'D24'] if v in series[u] and np.ptp(series[u][v][ix]) > 0]
        for flow, temp in itertools.product(['N', 'A'], ['TC', 'TA']):
            fz = 'L' if cls(u, w, flow) == 'I0' else 'D'
            modes = [('L', 'L', 'L', 'NIVEL_EXP'), ('L', fz, 'D', 'DIN_EXP')] + ([('D', fz, 'D', 'DG_EXP')] if u == 'BM' else [])
            for yz, vz, tz, kind in modes:
                g = '|'.join([u, w, flow, temp, kind])
                pqs = list(itertools.product(range(1, cap + 1), range(3), range(3)))
                if cap == 4:
                    pqs += [(p, qv, qt) for p in [1, 2] for qv, qt in [(3, 1), (4, 1), (1, 3), (1, 4)]]
                for p, qv, qt in pqs:
                    fit(u, w, yz, [(flow, vz, qv), (temp, tz, qt)], p, hist, ix, kind, g)
    coregroups = list(groups)
    for g in coregroups:
        if '|N|TC|' not in g:
            continue
        ids = groups[g]
        ok = [id for id in ids if fits[id][12][-1]]
        base = min(ok or ids, key=lambda id: fits[id][12][2])
        m, X, y, names, bs, u, w, yz, ox, p, ct, ix, diag, kind, _ = fits[base]
        histp = ['P560002', 'P359001'] if u == 'SA' else ['P153000', 'P254010', 'P254011', 'P252001']
        hq = [1, 4] if u == 'SA' else [1, 0, 1, 0]
        cap = 2 if w == 'POST' else 4
        for c in [[], [v for v in ct if v != 'D17'] + ['CAP']] + ([[v for v in ct if v != 'D17'] + ['CAPCX']] if u == 'BM' else []):
            fit(u, w, yz, ox, p, c, ix, kind + '_CONTROLE', g + '|CONTROLE', base)
        for v in [v for v in series[u] if v.startswith('P')] + ['Q']:
            zz = 'L' if kind == 'NIVEL_EXP' or cls(u, w, v) == 'I0' else 'D'
            for q in [0, 1, 2]:
                fit(u, w, yz, ox + [(v, zz, q)], p, ct, ix, kind + '_AMPL', g + '|AMPL', base)
        extra = [(v, 'L' if kind == 'NIVEL_EXP' or cls(u, w, v) == 'I0' else 'D', min(q, cap)) for v, q in zip(histp, hq)]
        fit(u, w, yz, ox + extra, p, ct, ix, kind + '_HISTP', g + '|HISTP', base)
    for a in e2plan:
        if a['Modelo'].split('_')[0] not in ['E0056', 'E0438', 'E0853', 'E0864']:
            continue
        u, w = (a['Usina'], a['Janela'])
        start = {'FULL': 0, 'SA_POST': 10, 'POST': 44}[w]
        cap = 2 if w == 'POST' else 4
        ix = np.arange(start + cap + 1, 106)
        ox = [(v, 'L', int(q)) for v, q in (x.split(':') for x in a['Ordens_X'].split(';'))]
        c = [v for v in (a['Controles'] or '').split(';') if v]
        for mode in ['L', 'D']:
            oz = [(v, 'L' if mode == 'L' or cls(u, w, v) == 'I0' else 'D', q) for v, z, q in ox]
            yz = 'D' if mode == 'D' and u == 'BM' else 'L'
            fit(u, w, yz, oz, int(a['p']), c, ix, 'E2_SENS', u + '|' + w + '|E2|' + yz + '|' + mode, a['Modelo'])
    return out
