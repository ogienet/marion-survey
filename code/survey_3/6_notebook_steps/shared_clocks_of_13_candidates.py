"""Do other stars dip on the clock of a candidate? The test for the 13 K2 candidates of the three papers that the list of Dattilo et al. (2019)
cannot cover, because it leaves out campaigns 0, 11, 17 and 18. Added with version 2 of the third paper, December 24, 2026.

For each candidate we fold the light of every other star that we had searched in the same campaign on the candidate's clock, and on half, twice
and three times its period. A star counts if its dips, all cycles together, reach 6.2 sigma, and still 5 sigma without the strongest cycle.
60 random start times for each clock show how many stars do so by chance. Writes tables/shared_clocks_13_candidates.csv."""
import glob, os, sys
import numpy as np, pandas as pd

H = '/home/claude/marion/'
OUT = sys.argv[1] if len(sys.argv) > 1 else 'shared_clocks_13_candidates.csv'
GROUPS = ('k2', 'k2b', 'k2c', 'k2d', 'k2e')                       # our five searches of K2 stars
PARTS = {0: ['c000'], 11: ['c111', 'c112'], 17: ['c017'], 18: ['c018']}

# ---- the candidates
A = pd.concat([pd.read_csv(H + 'final/' + f) for f in ('marion_all.csv', 'marion_g_all.csv', 'marion_r2.csv', 'marion_g_r2.csv', 'marion_r3.csv', 'marion_g_r3.csv')], ignore_index=True)
K = A[A.tel == 'K2'].copy()
seen = pd.concat([pd.read_parquet(f) for f in glob.glob(H + 'k2*/data/sample_camp.parquet')]).drop_duplicates().groupby('epic').camp.apply(lambda s: [int(x) for x in s]).to_dict()
listed = set()
for line in open(H + 'known/raw/vizier/k2/J_AJ_157_169.tsv', errors='replace'):   # Dattilo et al. 2019, table 3 (VizieR J/AJ/157/169)
    p = line.rstrip('\n').split('\t')
    if len(p) == 10:
        try: listed.add(int(p[7]))
        except ValueError: pass
whole = lambda cs: {10 if c in (101, 102) else 11 if c in (111, 112) else 9 if c in (91, 92) else c for c in cs}
K['camp'] = [whole([int(float(x)) for x in str(c).split('/') if x not in ('nan', '')] or seen.get(int(e), [])) for c, e in zip(K.camps, K.id)]
u = K[[not (c & listed) for c in K.camp]]
print(len(K), 'K2 candidates,', len(u), 'of them not covered by the list')

# ---- the light: cleaned EVEREST light curves as in the search, K2SFF where EVEREST has fewer than 300 points
def load(part):
    ep, rw, wt, tm = [], [], [], []
    for g in GROUPS:
        p = H + f'{g}/data/cl/{part}/'
        if not os.path.exists(p + 'epic.npy'): continue
        e = np.load(p + 'epic.npy'); r = np.array(np.load(p + 'rE.npy')); w = np.array(np.load(p + 'wE.npy')); t = np.array(np.load(p + 'T.npy'))
        ok = np.isfinite(r) & np.isfinite(w) & (w > 0); few = ok.sum(1) < 300
        if few.any():
            r2 = np.array(np.load(p + 'rS.npy')); w2 = np.array(np.load(p + 'wS.npy')); r[few] = r2[few]; w[few] = w2[few]; ok = np.isfinite(r) & np.isfinite(w) & (w > 0)
        s = 1 / np.sqrt(np.where(ok, w, 1)); r = np.where(ok, np.minimum(r, 4 * s), 0); w = np.where(ok, w, 0)
        ep.append(e); rw.append((r * w).astype('f4')); wt.append(w.astype('f4')); tm.append(t)
    ep = np.concatenate(ep); keep = ~pd.Series(ep).duplicated().values; t = np.concatenate(tm)
    return ep[keep], np.concatenate(rw)[keep], np.concatenate(wt)[keep], np.nanmedian(t[keep], axis=0)
light = {c: [load(d) for d in ds] for c, ds in PARTS.items()}

def fold(c, P, T0, width):
    """for every star: strength of the dips on this clock, and the same without the strongest cycle"""
    A = {}
    for ep, rw, w, t in light[c]:
        n = np.round((t - T0) / P); k = np.flatnonzero(np.abs(t - T0 - n * P) < width / 2)
        if not len(k): continue
        nk = n[k]; o = np.argsort(nk, kind='stable'); k = k[o]; nk = nk[o]; first = np.flatnonzero(np.r_[True, np.diff(nk) != 0])
        a = np.add.reduceat(-rw[:, k], first, axis=1); b = np.add.reduceat(w[:, k], first, axis=1)
        for i, e in enumerate(ep): A.setdefault(int(e), []).append((a[i], b[i]))
    ids = np.array(list(A)); s = np.full(len(ids), np.nan); rest = np.full(len(ids), np.nan); cyc = np.zeros(len(ids), int)
    for i, e in enumerate(ids):
        a = np.concatenate([y[0] for y in A[e]]); b = np.concatenate([y[1] for y in A[e]]); g = b > 0; a, b = a[g], b[g]; cyc[i] = len(a)
        if not len(a): continue
        s[i] = a.sum() / np.sqrt(b.sum()); j = np.argmax(a / np.sqrt(b))
        if len(a) > 1: rest[i] = (a.sum() - a[j]) / np.sqrt(b.sum() - b[j])
    return pd.DataFrame(dict(s=s, rest=rest, cycles=cyc), index=ids)

# ---- the test
rng = np.random.default_rng(11); rows = []
for _, r in u.iterrows():
    c = next(iter(r.camp)); width = max(r.dur, 1.0) / 24; me = int(r.id); T0 = r['T0'] - 2454833   # times of the light curves are BJD - 2,454,833
    for f in (1, 2, .5, 3):
        P = r.P * f; d = fold(c, P, T0, width); own = d.loc[me]; o = d.drop(me); hit = o[(o.s >= 6.2) & (o.rest >= 5)]
        chance = []
        for x in rng.uniform(.03, .97, 60) * P:
            y = fold(c, P, T0 + x, width).drop(me, errors='ignore'); chance.append(int(((y.s >= 6.2) & (y.rest >= 5)).sum()))
        rows.append(dict(name=r['name'], star=f'EPIC {me}', campaign=c, clock={1: 'same period', 2: 'twice', .5: 'half', 3: 'three times'}[f], period_d=round(P, 4), cycles=int(own.cycles),
                         sigma_of_candidate=round(own.s, 1), sigma_without_strongest_cycle=None if np.isnan(own.rest) else round(own.rest, 1), other_stars=len(o), stars_that_dip_too=len(hit),
                         mean_at_random_times=round(np.mean(chance), 2), percentile_95_at_random_times=int(np.percentile(chance, 95)), largest_at_random_times=max(chance), these_stars=' '.join(f'EPIC {e}' for e in sorted(hit.index)) if len(hit) <= 20 else 'more than 20'))
R = pd.DataFrame(rows); R.to_csv(OUT, index=False)
print(R.groupby('clock')[['stars_that_dip_too', 'mean_at_random_times']].sum())
