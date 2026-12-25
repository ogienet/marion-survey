import time,sys; from lib import *
no=int(sys.argv[1]); r=LIST[LIST.no==no].iloc[0]; PK=json.load(open(B+'picks.json')); tic=int(r.tic)
g=gaia_of(tic,r.ra_2016,r.dec_2016,r.Tmag); print(g[g.is_t][['source_id','T','sep','phot_g_mean_mag','ruwe']], r.Tmag, len(g)); print(g[(g.sep<60)][['sep','T']].sort_values('sep').head(8))
cl=[(r.period_d,r.t0_btjd,r.dur_h)]
Ss=[]
for s in PK[str(tic)]:
    t0=time.time(); S=load(tic,s,g,r); n0=len(S.t); S=clean(S,cl); S=design(S,0.7,cl); S=prep(S)
    h=np.median(np.diff(S.t))
    print(s,S.kind,'exp',round(S.exp*86400),'n',n0,len(S.t),'scale %.2f dx %.2f dy %.2f'%(S.scale,S.dx,S.dy),'nap',len(S.ap),'fracT %.2f'%S.fracT,'sig1 %.0f ppm'%(S.sig*1e6), 'per hr %.0f'%(S.sig*1e6*np.sqrt(S.exp*24)),'freqs',[(round(a,3),round(b*1e6)) for a,b in S.freqs],'K',S.K,'%.1fs'%(time.time()-t0))
    for w in ('f2','f3'):
        prep(S,w); print('    ',w,'%.0f'%(S.sig*1e6),end='')
    print(); prep(S,'f1'); Ss.append(S)
t0=time.time(); d,e,E=clock(Ss,*cl[0]); print('depth %.0f +- %.0f ppm n=%d'%(d*1e6,e*1e6,len(E)),time.time()-t0)
