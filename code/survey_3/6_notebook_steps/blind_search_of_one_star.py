# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
def blind(e,cut,grp='k2e',n=5,pmax=42.):
    """search with the listed clocks cut out: cut = list of (P,T0 BKJD,dur days)"""
    x=smp[grp].loc[e]; D=lcs(e,grp); o={}
    for v in 'ES':
        lc=KP.LCurve(*D[v],x.R,x.M)
        for P,T0,du in cut: lc.mask(P,T0-lc.tref,du)
        gS,gP,gT,gW,gD=lc.search(pmin=.4,pmax=pmax); pk=KP.peaks(gS,gP,n=n,sep=.004); o[v]=[(round(float(gP[i]),4),round(float(gS[i]),1),round(float(gD[i]*1e6)),round(float(gT[i]+lc.tref),3),round(float(gW[i]*24),1)) for i in pk]
    return o
allk2e={q['epic']:q['sig'] for q in pickle.load(open(K2E+'out/all.pkl','rb'))}
for e in (220290988,212881943,212004162,251329823,246414707,249712509,211765695,245953702,247562358,246270904):
    cut=[(s['P'],s['T0'],s['dur']) for s in allk2e[e]]; o=blind(e,cut); print(e,'cut',[round(c[0],3) for c in cut]); [print('   ',v,o[v][:4]) for v in 'ES']