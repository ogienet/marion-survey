# which of the allowed years does TESS favor? depth of its light at every date that a year predicts
import sys,json,numpy as np; sys.path.insert(0,'/home/claude/marion/sib'); import tesslong as TL
def years(tic,t1,t2,ns,h,depth,verbose=True):
    """t1,t2 in BKJD"""
    D=TL.load(tic); H=h/24; o=TL.scan(D,H); by={}
    for k,(c,d,s) in o.items():
        if k[0]=='QLP' and any((q,k[1]) in o for q in ('SPOC','TESS-SPOC')): continue
        if k[1] not in by or s<by[k[1]][1]: by[k[1]]=(k,s,c,d)
    if verbose: print('TIC',tic,'light used:',{s:(v[0][0],round(v[1]*1e6),round(float(v[2][0]),1),round(float(v[2][-1]),1)) for s,v in sorted(by.items())})
    a,b=t1-2167.,t2-2167.; LL={}; txt={}
    for n in ns:
        P=(b-a)/n; L=0.; s_=[]
        for s,(k,sc,c,d) in sorted(by.items()):
            t=D[k][0]
            for m in range(int(np.ceil((t[0]-a)/P)),int(np.floor((t[-1]-a)/P))+1):
                tc=a+m*P; q=TL.dep(*D[k],tc,H)
                if q is None: continue
                off=float(np.median([0.])); x=q[0]; L+=-.5*((x-depth*1e-6)**2-x**2)/sc**2; s_.append(f'S{s} {tc:.2f}: {x*1e6:.0f}+-{sc*1e6:.0f}')
        LL[n]=float(L); txt[n]=s_
        if verbose and s_: print(f'  {n}: {P:.2f} d  ln odds {L:+.2f} |',' ; '.join(s_))
    return LL,txt
if __name__=='__main__':
    J=[(178943458,2411.290,3371.3825,list(range(1,19)),2.8,2400*.93),(46378204,2312.97,3294.31,[1,2,3,4,5,8,9,10,11],8.4,670*.93),(437030979,2328.83,3442.29,list(range(1,22)),6.0,570*.93),(178973368,2459.24,3395.84,list(range(1,13)),4.7,820*.65)]; R={}
    for j in J: R[j[0]]=years(*j)[0]
    json.dump({str(k):v for k,v in R.items()},open('/home/claude/marion/sib/tessyears.json','w'))
