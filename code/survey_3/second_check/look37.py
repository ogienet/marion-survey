import run_sig as rs
from run_sig import *
from where import lossfun
np.set_printoptions(linewidth=220,suppress=True,precision=1)
e,c=220651921,8; q=own_campaign(e,c,CH[str(e)][str(c)]); G=gaia_px(q.o,e,EPOCH[c]); print('star at',CH[str(e)][str(c)]['cen'],'wcs',G.px[0],G.py[0]); print('mean image'); print(np.round(np.where(q.o.val,q.o.img,np.nan))); print('aperture'); print(q.ap.astype(int))
w=q.o.wcs.wcs; M=np.array(w.pc)*np.array(w.cdelt)[:,None]*3600; print('one pixel in +x is E,N =',M[:,0],' +y =',M[:,1]); print('7 arcsec E is (dx,dy) =',np.linalg.inv(M)@np.array([7,0]))
rng=np.random.default_rng(3)
for no,P,T0,dur in ((33,7.02808,2599.286,2.0/24),(37,3.9474,2602.146,1.7/24)):
    oth=[(7.02808,2599.286,2.0/24)] if no==37 else [(3.9474,2602.146,1.7/24)]; L=lcset([q],dur,oth)[0]; f,shp=lossfun(q,L,dur); k,tk=events(P,T0,L.tc[0],L.tc[-1])
    def nul(n,m=300):
        N=[]
        while len(N)<m:
            P1=P*(1+rng.uniform(-.12,.12)); kk,t1=events(P1,T0+rng.uniform(0,P1),L.tc[0],L.tc[-1]); ph=(t1-T0+P/2)%P-P/2; t1=t1[np.abs(ph)>dur+.03][:n]; N.append(f(t1)*np.sqrt(len(t1)/n))
        return np.array(N).std(0).reshape(shp)
    for lab,t in (('all',tk),('first half',tk[:len(tk)//2]),('second half',tk[len(tk)//2:]),('odd',tk[::2]),('even',tk[1::2])):
        I=f(t).reshape(shp); s=nul(len(t)); print(f'#{no} {lab} n={len(t)}: lost light e/s (rows y=0..)'); print(np.round(I,1)); 
        if lab in('all','first half','second half'): print(' in sigma:'); print(np.round(I/s,1))
