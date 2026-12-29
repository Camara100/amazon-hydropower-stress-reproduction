# MIT | Cláudio da Silva Câmara | Historical methods for inspection only.
import numpy as np
import calendar, statistics as st, math, json, warnings
from statsmodels.tsa.seasonal import seasonal_decompose, STL
from statsmodels.tsa.statespace.structural import UnobservedComponents

def interp(x):
    ok = np.isfinite(x)
    i = np.arange(len(x))
    return np.interp(i, i[ok], x[ok])

def fit(x, ms, method):
    x = np.asarray(x, float)
    miss = ~np.isfinite(x)
    conv = True
    msg = ''
    param = ''
    if not miss.any():
        return (x.copy(), True, 'Sem lacunas', '', 0)
    try:
        if method == 'L':
            y = interp(x)
        elif method == 'S':
            mo = np.array([int(m[-2:]) for m in ms])
            clim = np.array([np.mean(x[(mo == j) & ~miss]) if np.any((mo == j) & ~miss) else np.nan for j in range(1, 13)])
            s = clim[mo - 1]
            if not np.all(np.isfinite(s)):
                raise ValueError('climatologia sem mês observado')
            y = interp(x - s) + s
        elif method == 'D':
            s = seasonal_decompose(interp(x), model='additive', period=12).seasonal
            y = interp(x - s) + s
        else:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always')
                model = UnobservedComponents(x, level='local level', seasonal=12, stochastic_seasonal=False)
                res = model.fit(disp=False, maxiter=200)
                conv = bool(res.mle_retvals.get('converged', False))
                y = np.asarray(res.get_prediction(information_set='smoothed').predicted_mean)
                msg = ' | '.join((str(a.message) for a in w))
                param = json.dumps(dict(zip(model.param_names, map(float, res.params))))
        if not np.all(np.isfinite(y[miss])):
            raise ValueError('estimativas não finitas')
        clipped = int(np.sum(y[miss] < 0))
        out = x.copy()
        out[miss] = np.maximum(y[miss], 0)
        if not conv:
            return (np.where(miss, np.nan, x), False, msg, param, clipped)
        return (out, conv, msg, param, clipped)
    except Exception as e:
        return (x.copy(), False, str(e), param, 0)

def rainfall(x, ms, order, method):
    if method not in ('L', 'S', 'D', 'K') or order not in ('PRE', 'POS'):
        raise ValueError('unknown comparison')
    x = np.asarray(x, float)
    xx = x.copy()
    if order == 'PRE':
        xx[xx == 0] = 1
    y, conv, msg, par, clip = fit(xx, ms, method)
    prezero = y.copy()
    y[y == 0] = 1
    return (y, prezero, conv, msg, par, clip)

def monthly_flow(groups, m, u, V):
    quality = []
    y, mo = map(int, m.split('-'))
    expected = calendar.monthrange(y, mo)[1]
    ds = groups[u, m]
    row = {'Usina': u, 'Mes': m, 'Dias_calendario': expected, 'Dias_registros': len(ds)}
    for v in V.values():
        a = [d[v] for d in ds if d[v] is not None]
        row[v] = st.mean(a) if a else None
        quality.append([u, m, v, expected, len(ds), len(a), expected - len(a), sum((x == 0 for x in a)), sum((x < 0 for x in a)), min(a) if a else None, max(a) if a else None])
    return (row, quality)

def log_positive(x):
    y = math.log(x) if x is not None and x > 0 else None
    return y

def temperature_variants(raw, mm):
    raw = np.asarray(raw, float)
    months = np.array([int(m[-2:]) for m in mm])
    cl = np.array([raw[months == j].mean() for j in months])
    ta = raw - cl
    st = STL(raw, period=12, seasonal=13, trend=21, low_pass=13, seasonal_deg=1, trend_deg=1, low_pass_deg=1, seasonal_jump=1, trend_jump=1, low_pass_jump=1, robust=False).fit(inner_iter=5, outer_iter=0)
    sl = raw - st.seasonal
    return (ta, sl)
