import rebound,numpy as np,math
GMS=2.9591220828559115e-4; ME=3.0034893e-6
def run(Ms,mb,mc,Pb,Tb,kb,hb,Pc,Tc,kc,hc,t0,t1):
    sim=rebound.Simulation(); sim.G=GMS; sim.add(m=Ms); sim.t=t0
    S=[]
    for m,P,T,k,h in ((mb*ME,Pb,Tb,kb,hb),(mc*ME,Pc,Tc,kc,hc)):
        gm=GMS*(Ms+m); e=math.hypot(k,h); w=math.atan2(h,k); a=(gm*(P/2/math.pi)**2)**(1/3); ft=math.pi/2-w; Et=2*math.atan2(math.sqrt(1-e)*math.sin(ft/2),math.sqrt(1+e)*math.cos(ft/2)); M=Et-e*math.sin(Et)+2*math.pi*(t0-T)/P; E=M
        for _ in range(60): E-=(E-e*math.sin(E)-M)/(1-e*math.cos(E))
        n=2*math.pi/P; X=a*(math.cos(E)-e); Y=a*math.sqrt(1-e*e)*math.sin(E); r=a*(1-e*math.cos(E)); U=-a*a*n/r*math.sin(E); V=a*a*n/r*math.sqrt(1-e*e)*math.cos(E); c,s=math.cos(w),math.sin(w); S.append((m,c*X-s*Y,s*X+c*Y,c*U-s*V,s*U+c*V))
    for m,x,y,u,v in S: sim.add(m=m,x=x,y=y,vx=u,vy=v)   # positions relative to the star, which sits at the origin at rest
    sim.move_to_com(); sim.integrator='ias15'; p=sim.particles; out=[]
    for i in (1,2):
        s2=sim.copy(); p=s2.particles; T=[]
        while s2.t<t1:
            xo=p[i].x-p[0].x; to=s2.t; s2.integrate(s2.t+.4); xn=p[i].x-p[0].x
            if xo>0 and xn<=0 and p[i].y-p[0].y>0:
                a,b=to,s2.t; tn=s2.t
                for _ in range(30):
                    dx=p[i].x-p[0].x; dv=p[i].vx-p[0].vx; tn=s2.t-dx/dv; s2.integrate(tn)
                    if abs(dx/dv)<1e-10: break
                T.append(s2.t); s2.integrate(s2.t+.2)
        T=np.array(T); n=np.arange(len(T)); c=np.polyfit(n,T,1); out.append((T-np.polyval(c,n))*1440)
    return out
for lab,q in (('circular start',(0.,0.,0.,0.)),('e=0.02 and 0.01',(.02,0.,-.006,.008))):
    b,c=run(.2351,2.15,4.71,4.86847,1638.0,q[0],q[1],6.519824,1640.0,q[2],q[3],1636.,4180.); print(lab,len(b),len(c)); print(' b',b[::52].round(2).tolist(),'amp',round(np.ptp(b)/2,2)); print(' c',c[::39].round(2).tolist(),'amp',round(np.ptp(c)/2,2))
