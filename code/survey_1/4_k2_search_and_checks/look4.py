import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import post,pandas as pd,numpy as np
pd.set_option('display.width',250); pd.set_option('display.max_columns',50); pd.set_option('display.max_colwidth',70); pd.set_option('display.max_rows',300)
mode=sys.argv[1] if len(sys.argv)>1 else 'real'; smin=float(sys.argv[2]) if len(sys.argv)>2 else 7.; kind=sys.argv[3] if len(sys.argv)>3 else 'multi'
s=pd.read_parquet(post.W+'sample_k2.parquet').set_index('epic'); I,q=post.load(mode); q=post.enrich(q,s); print('stars',len(I),'signals',len(q)); q=q[(q.kind==kind)&(q.sc>=smin)&(q.S3<0.8*q.S)&(q.Sup<0.8*q.S)]
q=post.mark_known(q,s) if mode=='real' else q.assign(known='',star_has=''); q['nsh']=post.shared(q); q['known']=q.known.str.slice(0,60); q['star_has']=q.star_has.str.slice(0,50)
c=['epic','camps','Kp','R','P','T0','dfrac','S','sc','ntr','npos','chf','S3','Sup','oS','dratio','Rp','S_e','nsh','known','star_has']; q=q.sort_values('sc',ascending=False); print(q[c].round(3).head(int(sys.argv[4]) if len(sys.argv)>4 else 80).to_string(index=False))
