"""line 902: final version of the test 'which star dips'.  Settings are chosen by the scatter at other times only; then the change of the light centre X at the two dips, and the same for dips planted on A or on B."""
from cen3 import *
NEW=[236321791,236387871,236312646,236312383,236312601,236374204,236337515,236384254]
if __name__=='__main__':
    H=4.2; RES={}
    for c in (111,112):
        o=load_tpf(e,c); roll_pos(o); G=gaia_px(o,e,EPOCH[c]); X,F=cen(o,G); g=o.g0; cad=o.cad[g]; t=o.t[g]; tc=TD[c]; y=X[g]-np.median(X[g])
        base=[k for k,q in pool(c) if k!=e and k!=234541521 and q.scat<1.2e-3 and str(k)[:3] in ('236','234')]; b236=[k for k in base if str(k).startswith('236')]
        best=[]
        for sel,lab in ((base,'old 10'),(b236+NEW,'channel 40, 13 stars'),(base+NEW,'all 18')):
            use=[]
            for k in sel:       # leave out a star that would cost more than 3% of the cadences
                try: Z,q2,ok_=buildq(c,[k],cad,5,2,3)
                except Exception as ex: print('   ',k,type(ex).__name__,str(ex)[:60]); continue
                if ok_.mean()>.97 and ok_[np.abs(t-tc)<.25].mean()>.9: use.append(k)
                else: print('    left out',k,round(float(ok_.mean()),3),round(float(ok_[np.abs(t-tc)<.25].mean()),2))
            for n1,n2,nq in ((15,3,60),(20,4,150),(20,5,250)):
                Z,q2,ok_=buildq(c,use,cad,n1,n2,nq)
                for dt in (1.0,2.0):
                    S=spline_basis(t,dt)
                    for l1,l2 in ((1e-4,1e-3),(1e-3,1e-2),(1e-2,1e-1)):
                        A,pen=solve(t,y,S,Z,q2,l1,l2,None); gd,sg,_=pld.clip(np.where(ok_,y,0),A,pen,6.0); gd|=np.abs(t-tc)<.2; gd&=ok_; l,v=boxr(t,y,A,pen,gd,H); m=np.isfinite(v)&(np.abs(l.tc-tc)>H/24+.05); w=v[m]
                        if m.sum()<200: continue
                        s1=float(np.std(w[np.abs(w-np.median(w))<4*1.4826*np.median(np.abs(w-np.median(w)))])); i=int(round((tc-l.tc[0])/l.step)); best.append((s1,lab,len(use),Z.shape[1],q2.shape[1],dt,l1,float(v[i]),float(l.D[i]/l.full),int(gd.sum())))
            b=min(x for x in best if x[1]==lab); print(f"C{c} {lab} ({b[2]} used): quietest {b[3]}+{b[4]} terms dt {b[5]} penalty {b[6]:g}: error {b[0]*1e6:.1f}e-6 px (D {b[8]:.2f}, points {b[9]})",flush=True)
        best.sort(); RES[c]=best
    pickle.dump(RES,open(B+'out/cen4.pkl','wb')); print('now the dips:')
    for c in RES:
        for b in RES[c][:6]: print(f"C{c} {b[1]} {b[3]}+{b[4]} dt{b[5]} {b[6]:g}: X in the dip {b[7]*1e6:+.0f}+-{b[0]*1e6:.0f}e-6 px (A dips: -56, B dips: +79)")
