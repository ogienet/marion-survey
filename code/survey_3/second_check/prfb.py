"""place of the lost light for list B: the image fit of prf2.py with the dips given by their times; fakes at random good times of the same curve.  usage: prfb.py no ..."""
import os; os.environ['K2LIST']='out/list_b.csv'
from two import *
src=open(B+'code/prf2.py').read(); src=src[:src.index("if __name__=='__main__':")]
def rep(a,b):
    global src
    assert src.count(a)==1,(src.count(a),a); src=src.replace(a,b)
rep("oth=CUT[int(no)]","oth=CB.get(no,[]); dur=HB[no]/24")
rep("own=[own_campaign(e,c,ch[str(c)]) for c in cs]; L=lcset","own=[regood(own_campaign(e,c,ch[str(c)]),TIMES[no]) for c in cs]; L=lcset")
rep("k,tk=events(P,T0,l.tc[0],l.tc[-1]); n_=len(tk);","tk=np.array([t for t in TCB[no] if l.tc[0]<t<l.tc[-1]]); k=np.arange(len(tk)); n_=len(tk);")
rep("Dt=Dt,n=n,reg=best[1],Iimg=I.reshape(o.img.shape))","Dt=Dt,n=n,reg=best[1],Iimg=I.reshape(o.img.shape),tt=tt[ok])")
rep("k,t1=events(P1,T1,p['l'].tc[0],p['l'].tc[-1]); t1=t1[~in_dips(t1,[(P,T0,dur)],dur/2+.03)];","t1=rng.choice(p['tt'],p['n'],replace=False);")
rep("pickle.dump(out,open(f'{B}out/prf{no}.pkl','wb'))","pickle.dump(out,open(f'{B}out/prfb{no}.pkl','wb'))")
import types; HB={};TCB={}
M=types.ModuleType('prfbm'); M.__dict__.update(dict(HB=HB,TCB=TCB,CB=CB,TIMES=TIMES,regood=regood)); exec(src,M.__dict__)
def prep_(no): R=pickle.load(open(f'{B}out/two{no}.pkl','rb')); HB[no]=R['H']; TCB[no]=[b[2] for b in R['dips']]; return R
if __name__=='__main__':
    import io,contextlib
    for a in sys.argv[1:]:
        no=int(a); prep_(no)
        try:
            M.go(no,9.,20.)
            for part in ('first','second'):
                f=io.StringIO()
                with contextlib.redirect_stdout(f): M.go(no,9.,20.,part=part,nn=300,save=False)
                L=f.getvalue().splitlines(); print(f"      {part}: {L[0].split('alone:')[1].strip()} | {[l for l in L if 'free place' in l][0].strip()[:200]}",flush=True)
        except Exception as ex:
            import traceback; traceback.print_exc()
