import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); sys.path.insert(0,'/home/claude/marion/known'); import cand,pandas as pd,numpy as np; from check import known
s,I,q=cand.table('real',6.5); x=q[q.pass1&(q.known=='')].sort_values('sc',ascending=False).head(int(sys.argv[1]) if len(sys.argv)>1 else 30); k=pd.read_parquet(cand.post.W+'k2pandc.parquet')
for y in x.itertuples():
    d=known(ra=float(y.ra),dec=float(y.dec),period=float(y.P),pmra=float(np.nan_to_num(s.pmra[y.epic])),pmdec=float(np.nan_to_num(s.pmdec[y.epic])),epoch=2017.5); kk=k[k.epic_hostname.astype(str).str.contains(str(y.epic))|k.epic_candname.astype(str).str.contains(str(y.epic))]
    print(y.epic,f'P={y.P:.4f} S={y.S:.1f}','|',d.attrs.get('status'),'|',d.attrs.get('verdict')[:230],'| mentions',len(d.attrs.get('mentions') or []),'| in k2pandc by EPIC',len(kk),'| eclipse flag',d.attrs.get('eclipse_flag'),flush=True)
