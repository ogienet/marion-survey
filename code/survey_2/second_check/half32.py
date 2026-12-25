import run_sig as rs
from run_sig import *
def table(e,P,T0,dur,label=''):
    rows=list(LIST[LIST.epic==e].itertuples()); cs=camps(rows[0]); ch=CH[str(e)]
    own=[own_campaign(e,c,ch[str(c)]) for c in cs]; S=[sff_campaign(e,c,ch[str(c)]) for c in cs]
    L=lcset(own,dur); F=lcset(S,dur); so=stats(L,P,T0,dur,300); sf=stats(F,P,T0,dur,300); print(label,e,'P',P,'own %.0f+-%.0f sig %.1f deepest other %.0f rank %d/%d | sff %.0f+-%.0f sig %.1f deepest other %.0f rank %d/%d'%(so['depth']*1e6,so['err']*1e6,so['sig'],so['deepest_other']*1e6,so['rankd'],so['n_other'],sf['depth']*1e6,sf['err']*1e6,sf['sig'],sf['deepest_other']*1e6,sf['rankd'],sf['n_other']))
    a=dips(L,P,T0,so['rand_std']); b={(x[0],x[1]):x for x in dips(F,P,T0,sf['rand_std'])}
    for x in a:
        y=b.get((x[0],x[1])); q=[q for q in own if f'c{q.c}'==x[0]][0]; n=np.sum(np.abs(q.t-x[2])<dur/2); bad=np.sum((np.abs(q.t-x[2])<dur/2)&~q.good); near=np.min(np.abs(q.thr-x[2]))*24
        print('   %s k=%d t=%.3f own %6.0f+-%4.0f cov %.2f | sff %s | cadences %d clipped %d, nearest thruster %.1f h'%(x[0],x[1],x[2],x[3]*1e6,x[4]*1e6,x[5],'%6.0f+-%4.0f'%(y[3]*1e6,y[4]*1e6) if y else '-',n,bad,near))
    return own,S,L,F
if __name__=='__main__':
    own,S,L,F=table(210931946,18.946,3003.816,1.5/24,'claimed'); table(210931946,9.473,3003.816,1.5/24,'half')
    # best period near 9.473
    for P0 in (9.473,18.946):
        Ps=np.arange(P0*0.985,P0*1.015,0.0005); z=[np.nanmax((lambda r:r[0]/r[1])(clock_fast(L,p,3003.816+np.arange(-0.08,0.081,0.01)))) for p in Ps]; zf=[np.nanmax((lambda r:r[0]/r[1])(clock_fast(F,p,3003.816+np.arange(-0.08,0.081,0.01)))) for p in Ps]
        print('near',P0,'own best P %.4f z %.1f ; sff best P %.4f z %.1f'%(Ps[np.argmax(z)],np.max(z),Ps[np.argmax(zf)],np.max(zf)))
