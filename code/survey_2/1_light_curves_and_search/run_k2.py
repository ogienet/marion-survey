# Marion Survey, K2 / Kepler lane: search every star of the data folder.
#   python run_k2.py <data folder> <out.pkl> <threads> [--flip] [--scramble] [--what all|k2|single|multi|kepler] [--limit N] [--seed S]
# --flip      upside-down light curves (dips become bumps): counts what noise alone produces
# --scramble  4-day blocks shuffled in time inside each campaign (30-day blocks for Kepler): keeps every dip and all red noise, destroys real periods
# Resumable: out.pkl is a stream of pickles, one per star; finished stars are skipped. Uses threads (the C library releases the interpreter lock).
import sys, os, glob, time, pickle, argparse, csv, numpy as np
from concurrent.futures import ThreadPoolExecutor
for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2search as K
class Data:
    def __init__(s, folder, k2=True, kep=True):
        s.at = {}; s.f = []; s.star = {}
        for r in csv.DictReader(open(os.path.join(folder, 'stars.csv'))): s.star[int(r['epic'])] = r
        p = os.path.join(folder, 'stars_kep.csv')
        if os.path.exists(p):
            for r in csv.DictReader(open(p)): s.star[int(r['epic'])] = r
        for fn in sorted(glob.glob(os.path.join(folder, 'k2_c*.npz')) if k2 else []):
            with np.load(fn) as z: d = {k: z[k] for k in z.files}
            j = len(s.f); s.f.append(d); c = int(d['camp'])
            for i, e in enumerate(d['epic']): s.at.setdefault(int(e), []).append((c, j, i))
        for fn in sorted(glob.glob(os.path.join(folder, 'kep_*.npz')) if kep else []):
            with np.load(fn) as z: d = {k: z[k] for k in z.files}
            j = len(s.f); s.f.append(d)
            for i, e in enumerate(d['epic']): s.at.setdefault(int(e), []).append((-1, j, i))
    @staticmethod
    def dec(f, step, code, base): g = code > 0; w = np.where(g, 1/(base*2.0**((code.astype('f8')-1)/24))**2, 0.); return f.astype('f8')*step, w
    def get(s, e):
        E, S = [], []; kind = 'k2'
        for c, j, i in sorted(s.at.get(e, [])):
            d = s.f[j]
            if c >= 0:
                m = len(d['tref']); x = 2*np.arange(m)/(m-1.)-1; q = d['tc'][i]; t = d['tref']+q[0]+q[1]*x+q[2]*x*x+q[3]*x**3
                for v, o in (('E', E), ('S', S)):
                    r, w = s.dec(d['f'+v][i], d['s'+v][i], d['c'+v][i], d['b'+v][i])
                    if (w > 0).sum() >= 300: o.append((c, t, r, w))
            else:
                kind = 'kep'; a, b = d['off'][i], d['off'][i+1]; cad = np.cumsum(d['dcad'][a:b].astype(np.int64)); t0 = d['kref'][cad]; ph = float(d['kw'])*t0; q = d['tc'][i]; t = t0+q[0]+q[1]*np.cos(ph)+q[2]*np.sin(ph)+q[3]*np.cos(2*ph)+q[4]*np.sin(2*ph)
                r, w = s.dec(d['f'][a:b], d['s'][i], d['c'][a:b], d['b'][i])
                if (w > 0).sum() >= 1500: E.append((0, t, r, w))
        return kind, E, S
def scramble(x, rng, days):
    c, t, r, w = x; n = len(r)
    b = int(round(days/K.EXP)); o = rng.permutation(int(np.ceil(n/b))); i = np.concatenate([np.arange(j*b, min((j+1)*b, n)) for j in o]); return c, t, r[i], w[i]
def work(a):
    D, e, mode, seed = a; kind, E, S = D.get(e); st = D.star[e]; R, M = float(st['R']), float(st['M'])
    if mode == 'flip': E = [(c, t, -r, w) for c, t, r, w in E]; S = [(c, t, -r, w) for c, t, r, w in S]
    if mode == 'scramble':
        d = 30. if kind == 'kep' else 4.; E2 = []; S2 = []
        for v, o in ((E, E2), (S, S2)):
            for x in v: o.append(scramble(x, np.random.default_rng([seed, e, max(x[0], 0)]), d))   # same shuffle for both versions of a campaign
        E, S = E2, S2
    try:
        info, res = K.star(E, S, R, M, kind, pmax=42. if kind == 'k2' else 60.)
        for x in res: x['camps'] = info['camps']
        if kind == 'k2' and len({x[0] for x in E+S}) > 1:   # several campaigns: also each one alone (transit-time variations, uneven quality)
            for c in sorted({x[0] for x in E+S}):
                i2, r2 = K.star([x for x in E if x[0] == c], [x for x in S if x[0] == c], R, M, kind, niter=4)
                for x in r2: x['camps'] = str(c); x['alone'] = 1
                res = res+r2; info = info or i2
    except Exception as z: return dict(epic=e, mode=mode, err=f'{type(z).__name__} {z}', info=None, sig=[])
    return dict(epic=e, mode=mode, info=info, sig=res)
def main():
    p = argparse.ArgumentParser(); p.add_argument('data'); p.add_argument('out'); p.add_argument('threads', type=int); p.add_argument('--flip', action='store_true'); p.add_argument('--scramble', action='store_true'); p.add_argument('--what', default='all'); p.add_argument('--limit', type=int, default=0); p.add_argument('--seed', type=int, default=1); p.add_argument('--epic', default=''); a = p.parse_args(); mode = 'flip' if a.flip else ('scramble' if a.scramble else 'real')
    t0 = time.time(); D = Data(a.data, a.what != 'kepler', a.what in ('all', 'kepler')); done = set(); pos = 0
    if os.path.exists(a.out):
        with open(a.out, 'rb') as f:
            while True:
                try: x = pickle.load(f); done.add(x['epic']); pos = f.tell()
                except Exception: break
        with open(a.out, 'r+b') as f: f.truncate(pos)
    ids = [e for e in D.at if e in D.star and e not in done]; nc = {e: len(D.at[e]) for e in ids}; iskep = {e: D.at[e][0][0] < 0 for e in ids}
    if a.epic: want = {int(v) for v in a.epic.split(',')}; ids = [e for e in ids if e in want]
    if a.what == 'single': ids = [e for e in ids if nc[e] == 1]
    if a.what == 'multi': ids = [e for e in ids if nc[e] > 1]
    ids.sort(key=lambda e: (not iskep[e], -nc[e])); ids = ids[:a.limit] if a.limit else ids   # long jobs first
    print(f'{mode}: {len(ids)} stars to do, {len(done)} done before, data read in {time.time()-t0:.0f} s', flush=True); t0 = tl = time.time(); n = ns = 0; err = 0
    with open(a.out, 'ab') as f, ThreadPoolExecutor(a.threads) as ex:
        for i in range(0, len(ids), 4096):
            for x in ex.map(work, [(D, e, mode, a.seed) for e in ids[i:i+4096]]):
                pickle.dump(x, f); n += 1; ns += len(x['sig']); err += 'err' in x
                if 'err' in x and err <= 5: print(x['epic'], x['err'], flush=True)
                if time.time()-tl > 20: tl = time.time(); f.flush(); print(f'{n}/{len(ids)} stars, {ns} signals, {err} errors, {time.time()-t0:.0f} s', flush=True)
    print(f'DONE {n} stars, {ns} signals, {err} errors, {time.time()-t0:.0f} s', flush=True)
if __name__ == '__main__': main()
