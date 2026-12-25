from others import *
def show(c,x,dt,W,ids):
    print(f'C{c} {x}: 1.5 h means from {-W*24:.0f} h')
    for e,t,y in stars(c):
        if e not in ids: continue
        A=spl(t,dt); m=np.abs(t-x)<.25; g=np.ones(len(t),bool)
        for _ in range(6): k=np.linalg.lstsq(A[g&~m],y[g&~m],rcond=None)[0]; r=y-A@k; s=1.4826*np.median(np.abs(r[g&~m])); g=np.abs(r)<4*s
        print('  ',e,f'noise {s*1e6:.0f}',' '.join(f'{np.median(r[(t>=u)&(t<u+.0625)])*1e6:.0f}' if ((t>=u)&(t<u+.0625)).any() else '.' for u in np.arange(x-W,x+W-.01,.0625)))
show(17,3395.84,1.0,.5,(212398610,212597898,212802141,251510445,251616418,212563850))
show(5,2344.18,1.0,.5,(211306754,211715508,211953609,212070170,212111535,211821192))
show(5,2319.67,1.0,.5,(211411324,211486966,211608313,211679117,211711685,212157852))
