# compact text tables from the search output.
#   python rank.py <data folder> real.pkl [flip.pkl scramble.pkl ...] [--smin 6.5] [--max 500] [--two] [--all]
# prints (1) for every file, how many signals pass at each S/N, (2) for the first file, the ranked list of signals that pass the number tests (known ones marked), (3) with --two, two-transit signals
import sys, os, pickle, csv, argparse, numpy as np
def load(fn):
    out = []
    with open(fn, 'rb') as f:
        while True:
            try: out.append(pickle.load(f))
            except Exception: break
    return out
def main():
    p = argparse.ArgumentParser(); p.add_argument('data'); p.add_argument('files', nargs='+'); p.add_argument('--smin', type=float, default=6.5); p.add_argument('--max', type=int, default=500); p.add_argument('--two', action='store_true'); p.add_argument('--all', action='store_true'); a = p.parse_args()
    star = {}
    for n in ('stars.csv', 'stars_kep.csv'):
        q = os.path.join(a.data, n)
        if os.path.exists(q): star.update({int(r['epic']): r for r in csv.DictReader(open(q))})
    known = {}
    for r in csv.DictReader(open(os.path.join(a.data, 'known_by_star.csv'))): known.setdefault(int(r['epic']), []).append((float(r['period']) if r['period'] else np.nan, r['name']))
    num = lambda r, k: float(r[k]) if r.get(k) not in (None, '', 'nan') else np.nan
    def table(recs):
        rows = []
        for x in recs:
            if not x.get('info'): continue
            s = star[x['epic']]; R, M, T = num(s, 'R'), num(s, 'M'), num(s, 'Teff'); R1 = R*1.06/(4.2083*M**(1/3.))
            for y in x['sig']:
                y = dict(y); P = y['P']; y.update(epic=x['epic'], camps=y.get('camps', x['info']['camps']), src=x['info']['src'], sig=x['info']['sig'], rot=x['info'].get('rotP', 0), R=R, Kp=num(s, 'Kp'), Rp=np.sqrt(max(y['depth'], 0))*R/0.0091577, ins=R**2*(T/5772.)**4/((P/365.25)**(4/3.)*M**(2/3.)), dfrac=y['dur']/(P/np.pi*np.arcsin(min(1, R1*P**(-2/3.)))))
                n = y['ntr']; npf = y['npos']/max(n, 1); uni = y['S']-max(y['S3'], y['Sup']); oe = y['oe'] if y['oe'] == y['oe'] else 0
                y['p0'] = y['kind'] == 'multi' and uni > (2.2 if P < 3 else 1.5) and 0.2 < y['dfrac'] < 1.42 and npf >= (0.99 if n <= 5 else 0.72) and y['fmax'] < (.75 if n <= 4 else .6) and oe < 3.5 and y['S2'] < 0.6*y['S'] and y['depth'] > 0
                y['p1'] = y['p0'] and (y['oS'] > 0.33*y['S'] and 0.45 < y['dr'] < 2.2 if y['oS'] == y['oS'] else x['epic'] < 2e8); rows.append(y)
        have = {}
        for y in rows:
            if not y.get('alone') and y['kind'] == 'multi' and y['sc'] >= 5.5: have.setdefault(y['epic'], []).append(y['P'])
        return [y for y in rows if not (y.get('alone') and any(abs(y['P']/(p*f)-1) < 0.003 for p in have.get(y['epic'], []) for f in (1, 2, 0.5, 3, 1/3.)))]
    bins = [5.5, 6, 6.5, 7, 7.5, 8, 9, 10, 12, 1e9]; keep = None
    print('signals per S/N bin (score sc). p0 = number tests; p1 = also present in the second light-curve version')
    for fn in a.files:
        recs = load(fn); rows = table(recs); ns = sum(1 for x in recs if x.get('info')); nsr = sum(1 for x in recs if x.get('info') and x['info']['snr15'] >= 6)
        print(f'\n{os.path.basename(fn)}: {len(recs)} stars read, {ns} with data, {nsr} sensitive enough and searched')
        print('  sc from       '+' '.join(f'{b:5.1f}' for b in bins[:-1]))
        for nm, t in (('all', lambda y: y['kind'] == 'multi'), ('p0', lambda y: y['p0']), ('p1', lambda y: y['p1']), ('p1 P<1', lambda y: y['p1'] and y['P'] < 1), ('p1 1-3 d', lambda y: y['p1'] and 1 <= y['P'] < 3), ('p1 3-10 d', lambda y: y['p1'] and 3 <= y['P'] < 10), ('p1 >10 d', lambda y: y['p1'] and y['P'] >= 10), ('two', lambda y: y['kind'] == 'two')):
            v = np.array([y['S'] if nm == 'two' else y['sc'] for y in rows if t(y)]); print(f'  {nm:12s}  '+' '.join(f'{c:5d}' for c in np.histogram(v, bins)[0]))
        if keep is None: keep = rows
    rows = keep; cand = [y for y in rows if y['sc'] >= 5.8 and y['kind'] == 'multi']
    def shared(y): return sum(1 for z in cand if z['epic'] != y['epic'] and set(z['camps'].split('/')) & set(y['camps'].split('/')) and abs(z['P']/y['P']-1) < 0.0016 and abs((z['T0']-y['T0']+y['P']/2) % y['P']-y['P']/2) < 0.06)
    def mark(y):
        e, P = y['epic'], y['P']; o = []
        for p_, n in known.get(e, []):
            h = next((f'{i}:{j}' for i, j in ((1, 1), (1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2)) if p_ == p_ and abs(P/(p_*i/j)-1) < 0.004), '')
            o.append((0 if h else 1, f'{n}{"" if h in ("", "1:1") else " "+h}' if h else f'({n} {p_:.3f})'))
        o.sort(); return '; '.join(dict.fromkeys(x[1] for x in o[:2]))[:46]
    def show(sel, title):
        print(f'\n{title}: {len(sel)}'); print('epic      camp    Kp   R     P          T0        h    ppm    S    sc   rn   n/np    oe  hh  S3   Su   oS   dr   Rp   ins   sh  known (other signals on the star in brackets)')
        for y in sel[:a.max]: print(f"{y['epic']:9d} {y['camps']:7s} {y['Kp']:4.1f} {y['R']:.2f} {y['P']:9.5f} {y['T0']:9.3f} {y['dur']*24:4.2f} {y['depth']*1e6:6.0f} {y['S']:5.1f} {y['sc']:5.1f} {y['rn']:4.2f} {y['ntr']:3d}/{y['npos']:<3d} {y['oe']:4.1f} {y['hh']:3.1f} {y['S3']:4.1f} {y['Sup']:4.1f} {y['oS']:4.1f} {y['dr']:5.2f} {y['Rp']:4.2f} {y['ins']:6.2f} {shared(y):2d}  {mark(y)}{'  ['+y['per']+']' if y.get('per') else ''}")
    show(sorted([y for y in rows if y['sc'] >= a.smin and (y['p1'] or a.all and y['p0'])], key=lambda y: -y['sc']), 'signals that pass'+(' (p0)' if a.all else ' (p1)'))
    if a.two: show(sorted([y for y in rows if y['kind'] == 'two' and y['S'] >= 8 and (y['oS'] > 0.4*y['S'] and 0.5 < y['dr'] < 2)], key=lambda y: -y['S']), 'two-transit signals seen in both versions')
if __name__ == '__main__': main()
