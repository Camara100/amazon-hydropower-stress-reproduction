# MIT | Cláudio da Silva Câmara | Historical methods for inspection only.
import numpy as np
HS = (1, 3, 6, 12)
PROBS = (0.025, 0.5, 0.975)

def metrics(b, X, Z, y, g, js, ar, mode, hours, grad=False):
    n = len(js)
    k = len(b)
    Y = np.zeros((n, 12), dtype=b.dtype)
    D = Y.copy()
    G = Y.copy()
    L = Y.copy()
    if grad:
        JB = np.zeros((n, 12, k))
        JD = JB.copy()
        JG = JB.copy()
        JL = JB.copy()
    for h in range(12):
        row = X[js + h]
        z = Z[:, h, :]
        Y[:, h] = row @ b
        D[:, h] = z @ b
        if grad:
            JB[:, h] = row
            JD[:, h] = z
        for l, col in enumerate(ar, 1):
            if h >= l:
                Y[:, h] += b[col] * (Y[:, h - l] - y[js + h - l])
                D[:, h] += b[col] * D[:, h - l]
                if grad:
                    JB[:, h, col] += Y[:, h - l] - y[js + h - l]
                    JB[:, h] += b[col] * JB[:, h - l]
                    JD[:, h, col] += D[:, h - l]
                    JD[:, h] += b[col] * JD[:, h - l]
        G[:, h] = Y[:, h]
        L[:, h] = D[:, h]
        if grad:
            JG[:, h] = JB[:, h]
            JL[:, h] = JD[:, h]
        if mode == 'D':
            G[:, h] += G[:, h - 1] if h else g[js - 1]
            L[:, h] += L[:, h - 1] if h else 0
            if grad and h:
                JG[:, h] += JG[:, h - 1]
                JL[:, h] += JL[:, h - 1]
    W = hours[js[:, None] + np.arange(12)] * np.exp(G)
    R = np.exp(L)
    v = []
    j = []
    for h in HS:
        r = R[:, h - 1].mean()
        w = W[:, :h]
        rr = R[:, :h]
        den = w.sum(1)
        rat = (w * rr).sum(1) / den
        v.extend([np.log(r), np.log(rat.mean())])
        if grad:
            j1 = (R[:, h - 1, None] * JL[:, h - 1]).mean(0) / r
            j2 = (np.sum((w * rr)[:, :, None] * (JG[:, :h] + JL[:, :h]), axis=1) - rat[:, None] * np.sum(w[:, :, None] * JG[:, :h], axis=1)) / den[:, None]
            j.extend([j1, j2.mean(0) / rat.mean()])
    return (np.array(v), np.array(j)) if grad else np.array(v)

def stress(terms, blocks, raw, js, d, amps):
    Z = np.zeros((len(js), 12, len(terms)))
    ix = js[:, None] + np.arange(12)
    for v, z, q in blocks:
        a = amps[v]
        x = raw[v][ix]
        s = x.copy()
        s[:, :d] = s[:, :d] + a if v == 'TC' else s[:, :d] * (1 + a)
        dl = s - x if v == 'TC' else np.log(np.where(s == 0, 1, s)) - np.log(np.where(x == 0, 1, x))
        if z == 'D':
            dl = np.diff(np.c_[np.zeros(len(js)), dl], axis=1)
        for l in range(q + 1):
            Z[:, l:, terms.index(f'{v}_L{l}')] = dl[:, :12 - l]
    return Z

def weights(b, X, y, g, js, ar, mode, hours):
    Y = np.zeros((len(b), len(js), 12))
    G = Y.copy()
    for h in range(12):
        Y[:, :, h] = b @ X[js + h].T
        for l, col in enumerate(ar, 1):
            if h >= l:
                Y[:, :, h] += b[:, col, None] * (Y[:, :, h - l] - y[js + h - l])
        G[:, :, h] = Y[:, :, h]
        if mode == 'D':
            G[:, :, h] += G[:, :, h - 1] if h else g[js - 1]
    logw = G + np.log(hours[js[:, None] + np.arange(12)])
    out = {}
    for h in HS:
        w = logw[:, :, :h]
        a = np.exp(w - w.max(axis=2, keepdims=True))
        out[h] = (a / a.sum(axis=2, keepdims=True)).mean(axis=1)
    return (out, np.isfinite(G).all(axis=(1, 2)))

def response(b, Z, ar, mode, w):
    D = b @ Z.T
    for h in range(12):
        for l, col in enumerate(ar, 1):
            if h >= l:
                D[:, h] += b[:, col] * D[:, h - l]
    L = np.cumsum(D, axis=1) if mode == 'D' else D
    with np.errstate(over='ignore', invalid='ignore'):
        R = 100 * np.expm1(L)
        out = []
        for h in HS:
            out.extend([R[:, h - 1], (w[h] * R[:, :h]).sum(1)])
    return np.column_stack(out)

def classify(beta, V, Z0, ar):
    k = len(beta)
    B = len(Z0)
    p0 = len(ar)
    V = (V + V.T) / 2
    L = np.linalg.cholesky(V)
    draw = beta + Z0[:, :k] @ L.T
    mat = np.zeros((B, p0, p0))
    mat[:, 0, :] = draw[:, ar]
    mat[:, 1:, :-1] = np.eye(p0 - 1)
    root = np.max(np.abs(np.linalg.eigvals(mat)), axis=1)
    stable = root < 1
    return (draw, root, stable)

def summaries(vals, j, validbase, stable):
    v = vals[:, j]
    ok = np.isfinite(v) & validbase
    st = ok & stable
    q = np.quantile(v[ok], PROBS)
    qs = np.quantile(v[st], PROBS) if st.any() else [None] * 3
    return (q, qs, int(ok.sum()), int(st.sum()))
