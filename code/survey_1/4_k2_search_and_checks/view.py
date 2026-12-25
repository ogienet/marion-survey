# quick-look sheets. usage: view.py out.png epic[:it] ...   uses the saved search signals
import sys,os; sys.path.insert(0,'/home/claude/marion/k2/code'); import post,srun,sheet,k2pipe as G,pandas as pd,numpy as np
try: exec(open('/root/.claude/plugins/synced/'+[d for d in os.listdir('/root/.claude/plugins/synced')][0]+'/claude-science/skills/sci-core-figure-style/kernel.py').read()); apply_figure_style()
except Exception as e: print('helpers not loaded',type(e).__name__)
import matplotlib.pyplot as plt; plt.rcParams.update({'savefig.dpi':110,'savefig.bbox':'standard'})
s=pd.read_parquet(post.W+'sample_k2.parquet').set_index('epic'); I,q=post.load('real')
def curves(e,camps,mask=()):
    st=ST; out=[]
    for src in('E','S'):
        p=[st.get(e,int(c),src) for c in str(camps).split('/')]; p=[x for x in p if x is not None]
        if not p: out.append(None); continue
        A=G.LCurve(np.concatenate([x[0] for x in p]),np.concatenate([x[1] for x in p]),np.concatenate([x[2] for x in p]),float(s.R[e]),float(s.M[e])); 
        for P,T0,du in mask: A.mask(P,T0-A.tref,du)
        if len(mask): g=A.den>0; A.t,A.r,A.w,A.num,A.den=A.t[g],A.r[g],A.w[g],A.num[g],A.den[g]; A.t=np.ascontiguousarray(A.t); A.num=np.ascontiguousarray(A.num); A.den=np.ascontiguousarray(A.den); A.n=len(A.t)
        out.append(A)
    return out
if __name__=='__main__':
    rows=[]
    for a in sys.argv[2:]:
        e=int(a.split(':')[0]); x=q[q.epic==e].sort_values('it'); x=x[x.kind=='multi'] if ':' not in a else x[x.it==int(a.split(':')[1])]; x=x.iloc[0].to_dict(); x['label']=f"{e} C{x['camps']} Kp{s.Kp[e]:.1f} R{s.R[e]:.2f}"; prev=q[(q.epic==e)&(q.kind=='multi')&(q.it<x['it'])]; x['mask']=[(p.P,p.T0,p.dur) for p in prev.itertuples()]; rows.append(x)
    ST=srun.Store(sorted({int(c) for x in rows for c in str(x['camps']).split('/')})); print(sheet.sheets(rows,lambda x:curves(x['epic'],x['camps'],x['mask']),sys.argv[1]))
