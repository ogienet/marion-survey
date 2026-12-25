# The per-sector table shifts.csv and a per-dip table dips.csv.  Minutes from the given strict clock; positive = late.
from direct import *

FILES = {1: ('1_B_opt_v2', '1_A_opt_big'), 2: ('2_B_opt', '2_A_opt'), 3: ('3_B_opt', '3_A_opt'), 4: ('4_B_opt', '4_A_opt'), 5: ('5_B_opt', '5_A_opt')}


def low_high(L):
    """68 per cent interval of the normalised likelihood"""
    p = np.exp(L - L.max()); c = np.cumsum(p) / p.sum(); return np.interp([.1587, .8413], c, SH)


def table():
    rows, dips = [], []; x = np.load(OUT + 'direct_sys1_final.npy') if os.path.exists(OUT + 'direct_sys1_final.npy') else None
    for k, (fb, fa) in FILES.items():
        B, A = (pickle.load(open(OUT + 'res_%s.pkl' % f, 'rb')) for f in (fb, fa)); grav = {}
        if k == 1 and x is not None:
            D = Data(B); M = Direct(D); m = M.model(x); nb_ = len(D.g['b'][0]); grav = {('b', s): v for s, v in zip(D.g['b'][3], m[:nb_])}; grav.update({('c', s): v for s, v in zip(D.g['c'][3], m[nb_:])})
        for p in 'bc':
            tb = sector_times(B, p)
            for j, s in enumerate(B['secs']):
                r = dict(system=k, name=SYS[k]['name'], planet=p, sector=int(s), n_dips=int(B[p]['n'][j]), mean_time_btjd=round(float(tb[j]), 3) if B[p]['n'][j] else '')
                if B[p]['n'][j]:
                    b, m, sd = summary(B[p]['L'][j]); lo, hi = low_high(B[p]['L'][j]); r.update(shift_min=round(m, 1), err_min=round(sd, 1), best_min=round(float(b), 0), low68_min=round(lo, 1), high68_min=round(hi, 1), constrained='yes' if sd < 15 else 'no')
                if A[p]['n'][j]:
                    b, m, sd = summary(A[p]['L'][j]); r.update(n_dips_check=int(A[p]['n'][j]), shift_check_min=round(m, 1), err_check_min=round(sd, 1))
                if (p, s) in grav:
                    r['gravity_model_min'] = round(float(grav[(p, s)]), 1)
                rows.append(r)
                for e in B['ev'][p][s]:
                    q = e[2] / B[p]['bt'][j]; b, m, sd = summary(q); dips.append(dict(system=k, planet=p, sector=int(s), epoch=e[0], strict_time_btjd=round(e[1], 4), best_shift_min=float(b), mean_shift_min=round(m, 1), err_min=round(sd, 1), lnL_drop_at_zero=round(float(q.max() - np.interp(0, SH, q)), 2)))
    T = pd.DataFrame(rows); T.to_csv(OUT + 'shifts.csv', index=False); pd.DataFrame(dips).to_csv(OUT + 'dips.csv', index=False); return T


if __name__ == '__main__':
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30); pd.set_option('display.max_rows', 200); print(table().drop(columns=['name']).to_string(index=False))
