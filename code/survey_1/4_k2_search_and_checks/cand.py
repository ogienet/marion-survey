# ranked list of unlisted signals that pass the number tests. usage: cand.py [smin] [all|new]
import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import post,pandas as pd,numpy as np
pd.set_option('display.width',240); pd.set_option('display.max_columns',50); pd.set_option('display.max_colwidth',60); pd.set_option('display.max_rows',400)
def table(mode='real',smin=6.5,known=True):
    s=pd.read_parquet(post.W+'sample_k2.parquet').set_index('epic'); I,q=post.load(mode); q=post.enrich(q,s); q['nsh']=post.shared(q); npf=q.npos/q.ntr; roll=q.P/0.245167; q['roll']=np.abs(roll-np.round(roll))*0.245167*q.ntr/np.maximum(q.dur,0.02)   # drift against the 5.884 h thruster cycle over the data, in transit lengths
    q['uni']=q.S-np.maximum(q.S3,q.Sup); q['okSF']=(q.oS.fillna(0)>0.33*q.S)&q.dratio.between(0.45,2.2)
    a=(q.kind=='multi')&(q.sc>=smin)&(q.uni>np.where(q.P<3,2.2,1.5))&(q.dfrac<1.42)&(q.dfrac>0.2)&(npf>=np.where(q.ntr<=5,0.99,0.72))&(q.fmax<np.where(q.ntr<=4,.75,.6))&(q.oe.fillna(0)<3.5)&(q.S2<0.6*q.S)&(q.depth>0); q['pass0']=a; q['pass1']=a&q.okSF
    return s,I,(post.mark_known(q,s) if known else q)
if __name__=='__main__':
    smin=float(sys.argv[1]) if len(sys.argv)>1 else 6.5; s,I,q=table('real',smin); print('stars',len(I),'signals',len(q),'pass numbers',q.pass0.sum(),'and seen in second light curve',q.pass1.sum())
    x=q[q.pass1].sort_values('sc',ascending=False); kn=x[x.known!='']; print('known recovered',len(kn),'on',kn.epic.nunique(),'stars'); n=x[x.known==''] if (len(sys.argv)<3 or sys.argv[2]=='new') else x
    print(n[['epic','it','camps','Kp','R','MKu','P','T0','dur','dfrac','S','sc','ntr','npos','chf','S3','Sup','oS','dratio','Rp','S_e','roll','nsh','known','star_has']].round(3).assign(known=n.known.str.slice(0,40),star_has=n.star_has.str.slice(0,50)).to_string(index=False))
