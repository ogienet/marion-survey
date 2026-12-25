# Expected waves for two planets near a first order resonance (Lithwick, Xie & Wu 2012) and the wave fitted to the measured dip curves.
from analyse import *
from scipy.integrate import quad

ME_ = 3.0034896e-6


def lap(s, j, a):
    """Laplace coefficient b_s^(j)(alpha)"""
    return quad(lambda x: np.cos(j * x) / (1 - 2 * a * np.cos(x) + a * a)**s, 0, np.pi, epsabs=1e-12)[0] * 2 / np.pi


def fg(j):
    """coefficients f and g of LXW12 at the nominal resonance, indirect term included for j = 2"""
    a = ((j - 1) / j)**(2 / 3.); h = 1e-5; d = lambda m: a * (lap(.5, m, a + h) - lap(.5, m, a - h)) / 2 / h
    f = -0.5 * (2 * j * lap(.5, j, a) + d(j)); g = 0.5 * ((2 * j - 1) * lap(.5, j - 1, a) + d(j - 1)); return f, g - (2 * a if j == 2 else 0)


RES = {1: 4, 2: 2, 3: 2, 4: 4, 5: 4}
# rocky planets: Earth-like composition, R = M^(1/3.7) (Zeng, Sasselov & Jacobsen 2016)
rocky = lambda R: R**3.7


def radii(k, dep=None):
    pl = SYS[k]['pl']; o = {}
    for p in pl:
        P, T0, D, d = pl[p]; sh = Shape(P, D, SYS[k]['R'], SYS[k]['M'], d if dep is None else dep[p], 200 / 86400.); o[p] = sh.k * SYS[k]['R'] * 109.076
    return o


def lxw(k, mb, mc, z=0j):
    """complex amplitudes V (inner) and V' (outer) in minutes; masses in Earth masses; z: conjugate handled here (free eccentricity vector)"""
    j = RES[k]; P1, P2 = SYS[k]['pl']['b'][0], SYS[k]['pl']['c'][0]; D = P2 / P1 * (j - 1) / j - 1; f, g = fg(j); M = SYS[k]['M']; Z = f * z + g * z if np.isscalar(z) else f * z[0] + g * z[1]
    V = P1 * mc * ME_ / M / (np.pi * j**(2 / 3.) * (j - 1)**(1 / 3.) * D) * (-f - 1.5 * np.conj(Z) / D); W = P2 * mb * ME_ / M / (np.pi * j * D) * (-g + 1.5 * np.conj(Z) / D); return V * 1440, W * 1440


def lam(k, t):
    """longitude of conjunctions: 2 pi [ j (t-T')/P' - (j-1)(t-T)/P ]"""
    j = RES[k]; (P1, T1, _, _), (P2, T2, _, _) = SYS[k]['pl']['b'], SYS[k]['pl']['c']; return 2 * np.pi * (j * (t - T2) / P2 - (j - 1) * (t - T1) / P1)


def psup(k):
    j = RES[k]; return 1 / abs(j / SYS[k]['pl']['c'][0] - (j - 1) / SYS[k]['pl']['b'][0])


class Wave:
    """dip curves of one planet; model shift = a + b x + S sin(L) + C cos(L), L = longitude of conjunctions (or any phase)"""
    def __init__(self, res, p, phase=None):
        self.C, self.t = [], []
        for j, s in enumerate(res['secs']):
            for e in res['ev'][p][s]:
                self.C.append(e[2] / res[p]['bt'][j]); self.t.append(e[1])
        self.C, self.t = np.array(self.C), np.array(self.t); self.L = lam(res['k'], self.t) if phase is None else phase(self.t); lo, hi = self.t.min(), self.t.max(); self.x = (self.t - (lo + hi) / 2) / (hi - lo) * 2

    def lnl(self, a, b, S, C):
        s = a + b * self.x + S * np.sin(self.L) + C * np.cos(self.L); y = np.clip((s - SH[0]) / 2.0, 0, len(SH) - 1.001); j = y.astype(int); f = y - j; i = np.arange(len(j)); return (self.C[i, j] * (1 - f) + self.C[i, j + 1] * f).sum() - 1e3 * (np.abs(s) > 130).any()

    def sample(self, n=6000, seed=1, amax=60., fixed=False):
        """posterior samples (a, b, S, C); flat priors, amplitude below amax.  fixed: C = 0 (phase of zero free eccentricity)"""
        rng = np.random.default_rng(seed); nd = 3 if fixed else 4; nw = 24; f = lambda y: self.lnl(y[0], y[1], y[2], 0. if fixed else y[3]) if (np.abs(y[:2]) < 60).all() and np.hypot(y[2], 0 if fixed else y[3]) < amax else -np.inf
        X = rng.normal(0, 4, (nw, nd)); L = np.array([f(y) for y in X]); out = []
        for it in range(n // nw * 4):
            for h in (0, 1):
                I = np.arange(nw)[h::2]; J = np.arange(nw)[1 - h::2]
                for i in I:
                    j, k = rng.choice(J, 2, replace=False)
                    if rng.random() < .5:
                        z = (rng.random() + 1)**2 / 2; y = X[j] + z * (X[i] - X[j]); lz = (nd - 1) * np.log(z)
                    else:
                        y = X[i] + .8 * (X[j] - X[k]) + rng.normal(0, .05, nd); lz = 0
                    l = f(y)
                    if np.log(rng.random()) < lz + l - L[i]:
                        X[i], L[i] = y, l
            if it > n // nw:
                out.append(X.copy())
        o = np.concatenate(out); return np.c_[o, np.zeros(len(o))] if fixed else o


if __name__ == '__main__':
    for j in (2, 3, 4):
        print('j=%d f %.4f g %.4f' % ((j,) + fg(j)))
    for k in (1, 2, 3):
        pl = SYS[k]['pl']; j = RES[k]; P1, P2 = pl['b'][0], pl['c'][0]; D = P2 / P1 * (j - 1) / j - 1; R = radii(k); m = {p: rocky(R[p]) for p in R}; V, W = lxw(k, m['b'], m['c'])
        t0 = np.array([lam(k, SYS[k]['pl']['b'][1])])
        # times of maximum lateness of b for zero free eccentricity: sin(L) sign
        print(SYS[k]['name'], 'period ratio %.5f near %d:%d, distance %.5f, wave period %.1f d' % (P2 / P1, j, j - 1, D, psup(k)))
        print('   radii b %.2f c %.2f Earth, rocky masses %.1f %.1f; zero free eccentricity: b %+.1f sin(L), c %+.1f sin(L) minutes' % (R['b'], R['c'], m['b'], m['c'], V.real, W.real))
