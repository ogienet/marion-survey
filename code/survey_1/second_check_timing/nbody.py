# Star + two planets, coplanar and edge-on, integrated directly (8th order symplectic composition); transit times by Hermite interpolation.
import numpy as np, numba as nb
G = 2.959122082855911e-4                    # AU^3 / (Msun d^2)
ME = 3.0034896e-6                           # Earth mass in Msun
# Yoshida (1990) 8th order, solution D: symmetric composition of 15 leapfrogs
_w = np.array([0.74167036435061295344822780, -0.40910082580003159399730010, 0.19075471029623837995387626, -0.57386247111608226665638733, 0.29906418130365592384446354, 0.33462491824529818378495798, 0.31529309239676659663205666])
W8 = np.concatenate([_w[::-1] * 0, []])     # placeholder, filled below
_w0 = 1 - 2 * _w.sum()
W8 = np.concatenate([_w[::-1], [_w0], _w]) if False else np.concatenate([_w, [_w0], _w[::-1]])


@nb.njit(fastmath=True)
def _acc(x, GM, m1, m2, a):
    """heliocentric accelerations; x = x1,z1,x2,z2; GM of the star; m1, m2 = G*mass"""
    r1 = x[0] * x[0] + x[1] * x[1]; r2 = x[2] * x[2] + x[3] * x[3]; dx = x[2] - x[0]; dz = x[3] - x[1]; d = dx * dx + dz * dz
    i1 = 1 / (r1 * np.sqrt(r1)); i2 = 1 / (r2 * np.sqrt(r2)); i12 = 1 / (d * np.sqrt(d))
    a[0] = -(GM + m1) * x[0] * i1 + m2 * (dx * i12 - x[2] * i2); a[1] = -(GM + m1) * x[1] * i1 + m2 * (dz * i12 - x[3] * i2)
    a[2] = -(GM + m2) * x[2] * i2 + m1 * (-dx * i12 - x[0] * i1); a[3] = -(GM + m2) * x[3] * i2 + m1 * (-dz * i12 - x[1] * i1)


@nb.njit(fastmath=True)
def _root(x0, v0, a0, x1, v1, a1, h):
    """zero of the quintic Hermite interpolant on 0..h (x0 < 0 <= x1)"""
    c0 = x0; c1 = v0 * h; c2 = a0 * h * h / 2; d0 = x1 - c0 - c1 - c2; d1 = v1 * h - c1 - 2 * c2; d2 = a1 * h * h - 2 * c2
    c3 = 10 * d0 - 4 * d1 + d2 / 2; c4 = -15 * d0 + 7 * d1 - d2; c5 = 6 * d0 - 3 * d1 + d2 / 2; s = -x0 / (x1 - x0)
    for _ in range(12):
        f = c0 + s * (c1 + s * (c2 + s * (c3 + s * (c4 + s * c5)))); g = c1 + s * (2 * c2 + s * (3 * c3 + s * (4 * c4 + s * 5 * c5))); ds = f / g; s -= ds
        if abs(ds) < 1e-13:
            break
    return s * h


@nb.njit(fastmath=True)
def run(x, v, GM, m1, m2, t0, t1, dt, W, out1, out2):
    """integrate from t0 to t1 (either direction); writes transit times (x crosses 0 going up while z > 0); returns the counts"""
    n = int(np.ceil(abs(t1 - t0) / dt)); h = (t1 - t0) / n; a = np.empty(4); b = np.empty(4); xo = np.empty(4); vo = np.empty(4); ao = np.empty(4); c1 = 0; c2 = 0; nw = len(W)
    _acc(x, GM, m1, m2, a)
    for i in range(n):
        for j in range(4):
            xo[j] = x[j]; vo[j] = v[j]; ao[j] = a[j]
        for k in range(nw):
            hh = W[k] * h
            for j in range(4):
                v[j] += 0.5 * hh * a[j]; x[j] += hh * v[j]
            _acc(x, GM, m1, m2, a)
            for j in range(4):
                v[j] += 0.5 * hh * a[j]
        t = t0 + i * h
        for p in range(2):
            q = 2 * p
            if h > 0:
                hit = xo[q] < 0 and x[q] >= 0
            else:
                hit = xo[q] >= 0 and x[q] < 0
            if hit and x[q + 1] > 0:
                s = _root(xo[q], vo[q], ao[q], x[q], v[q], a[q], h) if h > 0 else _root(xo[q], vo[q], ao[q], x[q], v[q], a[q], h)
                if p == 0 and c1 < len(out1):
                    out1[c1] = t + s; c1 += 1
                if p == 1 and c2 < len(out2):
                    out2[c2] = t + s; c2 += 1
    return c1, c2


@nb.njit(fastmath=True)
def kepler(M, e):
    E = M + e * np.sin(M)
    for _ in range(30):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= d
        if abs(d) < 1e-14:
            break
    return E


@nb.njit(fastmath=True)
def start(P, T, k, h, t, mu, x, v):
    """state at time t of an orbit with period P that transits at T; k,h = e cos, e sin of the pericentre angle measured from the line of sight"""
    e = np.sqrt(k * k + h * h); w = np.arctan2(h, k); a = (mu * (P / (2 * np.pi))**2)**(1 / 3.)
    fT = -w; ET = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(fT / 2), np.sqrt(1 + e) * np.cos(fT / 2)); MT = ET - e * np.sin(ET)
    n = 2 * np.pi / P; E = kepler(np.mod(MT + n * (t - T), 2 * np.pi), e); cE = np.cos(E); sE = np.sin(E); r = a * (1 - e * cE); q = np.sqrt(1 - e * e)
    X = a * (cE - e); Y = a * q * sE; Xd = -a * a * n / r * sE; Yd = a * a * n / r * q * cE; cw = np.cos(w); sw = np.sin(w)
    # angle from the line of sight: z = r cos(theta), x = r sin(theta)
    x[1] = cw * X - sw * Y; x[0] = sw * X + cw * Y; v[1] = cw * Xd - sw * Yd; v[0] = sw * Xd + cw * Yd


@nb.njit(fastmath=True)
def transits(M, mb, mc, Pb, Tb, kb, hb, Pc, Tc, kc, hc, tref, tmin, tmax, dt, W, nmax=1400):
    """transit times of both planets between tmin and tmax; elements osculating (star-centred) at tref; masses in Msun"""
    GM = G * M; x = np.empty(4); v = np.empty(4); xs = np.empty(2); vs = np.empty(2)
    start(Pb, Tb, kb, hb, tref, G * (M + mb), xs, vs); x[0] = xs[0]; x[1] = xs[1]; v[0] = vs[0]; v[1] = vs[1]
    start(Pc, Tc, kc, hc, tref, G * (M + mc), xs, vs); x[2] = xs[0]; x[3] = xs[1]; v[2] = vs[0]; v[3] = vs[1]
    a1 = np.empty(nmax); a2 = np.empty(nmax); b1 = np.empty(nmax); b2 = np.empty(nmax); x2 = x.copy(); v2 = v.copy()
    n1, n2 = run(x, v, GM, G * mb, G * mc, tref, tmax, dt, W, a1, a2); m1, m2 = run(x2, v2, GM, G * mb, G * mc, tref, tmin, dt, W, b1, b2)
    return np.concatenate((b1[:m1][::-1], a1[:n1])), np.concatenate((b2[:m2][::-1], a2[:n2]))


def line(t):
    n = np.round((t - t[0]) / np.median(np.diff(t))); c = np.polyfit(n, t, 1); return n, c, (t - np.polyval(c, n)) * 1440


def matched(M, mb, mc, kb, hb, kc, hc, Pb, Tb, Pc, Tc, tref, tmin, tmax, dt=0.3, it=4):
    """as transits(), but the starting periods and phases are tuned until the MEAN periods and epochs over tmin..tmax are the given ones"""
    pb, pc, tb, tc = Pb, Pc, Tb, Tc
    for _ in range(it):
        a, b = transits(M, mb, mc, pb, tb, kb, hb, pc, tc, kc, hc, tref, tmin, tmax, dt, W8)
        out = []
        for t, P, T in ((a, Pb, Tb), (b, Pc, Tc)):
            n = np.round((t - T) / P); c = np.polyfit(n, t, 1); out.append((c[0], c[1]))
        pb *= Pb / out[0][0]; pc *= Pc / out[1][0]; tb += Tb - out[0][1]; tc += Tc - out[1][1]
    return a, b, (pb, tb, pc, tc)


# ---------------------------------------------------------------- fast version: Wisdom-Holman type map, democratic heliocentric coordinates
@nb.njit(fastmath=True)
def _kep(x, z, vx, vz, mu, h):
    """advance a Kepler orbit by h with the f and g functions (elliptic, difference form of Kepler's equation)"""
    r = np.sqrt(x * x + z * z); v2 = vx * vx + vz * vz; u = x * vx + z * vz; a = 1 / (2 / r - v2 / mu); n = np.sqrt(mu / (a * a * a)); ec = 1 - r / a; es = u / (n * a * a); dM = n * h
    dE = dM + es * (np.cos(dM) - 1) * -1 * -1 if False else dM
    for _ in range(12):
        s = np.sin(dE); c = np.cos(dE); f = dE - ec * s + es * (1 - c) - dM; fp = 1 - ec * c + es * s; fpp = ec * s + es * c; d = -f / fp; d = -f / (fp + 0.5 * d * fpp); dE += d
        if abs(d) < 1e-13:
            break
    s = np.sin(dE); c = np.cos(dE); f = 1 - a / r * (1 - c); g = h + (s - dE) / n; xn = f * x + g * vx; zn = f * z + g * vz; rn = np.sqrt(xn * xn + zn * zn)
    fd = -a * a * n / (rn * r) * s; gd = 1 - a / rn * (1 - c)
    return xn, zn, fd * x + gd * vx, fd * z + gd * vz


@nb.njit(fastmath=True)
def runwh(xh, vh, M, m1, m2, t0, t1, dt, out1, out2):
    """xh, vh: heliocentric positions and velocities (x1,z1,x2,z2); masses in Msun"""
    n = int(np.ceil(abs(t1 - t0) / dt)); h = (t1 - t0) / n; GM = G * M; mt = M + m1 + m2; q = xh.copy(); w = np.empty(4); c1 = 0; c2 = 0
    # barycentric velocities of the planets: v_i - (m1 v1 + m2 v2)/mt
    bx = (m1 * vh[0] + m2 * vh[2]) / mt; bz = (m1 * vh[1] + m2 * vh[3]) / mt
    w[0] = vh[0] - bx; w[1] = vh[1] - bz; w[2] = vh[2] - bx; w[3] = vh[3] - bz; qo = np.empty(4); vo = np.empty(4); ao = np.empty(4); vn = np.empty(4); an = np.empty(4); k1 = G * m1; k2 = G * m2
    for i in range(n):
        for j in range(4):
            qo[j] = q[j]
        sx = (m1 * w[0] + m2 * w[2]) / M; sz = (m1 * w[1] + m2 * w[3]) / M
        w0o = w[0] + sx; w1o = w[1] + sz; w2o = w[2] + sx; w3o = w[3] + sz
        dx = q[2] - q[0]; dz = q[3] - q[1]; d = dx * dx + dz * dz; i3 = 0.5 * h / (d * np.sqrt(d))
        w[0] += k2 * dx * i3; w[1] += k2 * dz * i3; w[2] -= k1 * dx * i3; w[3] -= k1 * dz * i3
        sx = (m1 * w[0] + m2 * w[2]) / M * 0.5 * h; sz = (m1 * w[1] + m2 * w[3]) / M * 0.5 * h
        q[0] += sx; q[1] += sz; q[2] += sx; q[3] += sz
        q[0], q[1], w[0], w[1] = _kep(q[0], q[1], w[0], w[1], GM, h)
        q[2], q[3], w[2], w[3] = _kep(q[2], q[3], w[2], w[3], GM, h)
        sx = (m1 * w[0] + m2 * w[2]) / M * 0.5 * h; sz = (m1 * w[1] + m2 * w[3]) / M * 0.5 * h
        q[0] += sx; q[1] += sz; q[2] += sx; q[3] += sz
        dx = q[2] - q[0]; dz = q[3] - q[1]; d = dx * dx + dz * dz; i3 = 0.5 * h / (d * np.sqrt(d))
        w[0] += k2 * dx * i3; w[1] += k2 * dz * i3; w[2] -= k1 * dx * i3; w[3] -= k1 * dz * i3
        for p in range(2):
            j = 2 * p
            hit = (qo[j] < 0 and q[j] >= 0) if h > 0 else (qo[j] >= 0 and q[j] < 0)
            if hit and q[j + 1] > 0:
                sx = (m1 * w[0] + m2 * w[2]) / M; v1 = w[j] + sx; v0 = w0o if p == 0 else w2o
                _acc(qo, GM, k1, k2, ao); _acc(q, GM, k1, k2, an); s = _root(qo[j], v0, ao[j], q[j], v1, an[j], h); t = t0 + i * h + s
                if p == 0 and c1 < len(out1):
                    out1[c1] = t; c1 += 1
                if p == 1 and c2 < len(out2):
                    out2[c2] = t; c2 += 1
    return c1, c2


@nb.njit(fastmath=True)
def transits_wh(M, mb, mc, Pb, Tb, kb, hb, Pc, Tc, kc, hc, tref, tmin, tmax, dt, nmax=1400):
    x = np.empty(4); v = np.empty(4); xs = np.empty(2); vs = np.empty(2)
    start(Pb, Tb, kb, hb, tref, G * (M + mb), xs, vs); x[0] = xs[0]; x[1] = xs[1]; v[0] = vs[0]; v[1] = vs[1]
    start(Pc, Tc, kc, hc, tref, G * (M + mc), xs, vs); x[2] = xs[0]; x[3] = xs[1]; v[2] = vs[0]; v[3] = vs[1]
    a1 = np.empty(nmax); a2 = np.empty(nmax); b1 = np.empty(nmax); b2 = np.empty(nmax)
    n1, n2 = runwh(x, v, M, mb, mc, tref, tmax, dt, a1, a2); m1, m2 = runwh(x, v, M, mb, mc, tref, tmin, dt, b1, b2)
    return np.concatenate((b1[:m1][::-1], a1[:n1])), np.concatenate((b2[:m2][::-1], a2[:n2]))


def matched_wh(M, mb, mc, kb, hb, kc, hc, Pb, Tb, Pc, Tc, tref, tmin, tmax, dt=0.3, it=5):
    pb, pc, tb, tc = Pb, Pc, Tb, Tc
    for _ in range(it):
        a, b = transits_wh(M, mb, mc, pb, tb, kb, hb, pc, tc, kc, hc, tref, tmin, tmax, dt)
        out = []
        for t, P, T in ((a, Pb, Tb), (b, Pc, Tc)):
            n = np.round((t - T) / P); c = np.polyfit(n, t, 1); out.append((c[0], c[1]))
        pb *= Pb / out[0][0]; pc *= Pc / out[1][0]; tb += Tb - out[0][1]; tc += Tc - out[1][1]
    return a, b, (pb, tb, pc, tc)
