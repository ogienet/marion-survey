import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
for no in (818,820):
    e,c=EP[no]; o=load_tpf(e,c); fin=np.isfinite(o.t); print(no,e,c,'time',o.t[fin][0],o.t[fin][-1]); t=o.t[o.ok]; g=np.where(np.diff(t)>.3)[0]; print('  gaps >0.3 d in good points:',[(round(t[i],2),round(t[i+1],2)) for i in g])
    for x in TIMES[no]:
        m=fin&(np.abs(o.t-x)<.3); print('  around',x,'cadences',int(m.sum()),'good',int((m&o.ok).sum()),'flags',sorted(set(o.q[m].tolist()))[:12]); 
        b=np.where(~fin)[0]; near=np.argmin(np.abs(np.where(fin,o.t,1e9)-x)); print('   nearest time',o.t[near],'cadence',o.cad[near])
    C,Q,own=curves(e,c,ts=TIMES[no])
    for x in TIMES[no]: m=np.abs(Q.t-x)<.3; print('  my curve near',x,int(m.sum()),'points, good',int((m&Q.good).sum()))
