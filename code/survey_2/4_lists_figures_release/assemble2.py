# Data Release 2: orange dwarfs watched by K2, and two larger candidates from the fifth TESS batch
# same rules as assemble.py; numbers go on from Marion-78 and Marion-G42 and are never changed once given
import sys,json,os,numpy as np,pandas as pd; H='/home/claude/marion/final/'; sys.path.insert(0,H); import newfinds as N
from hz import zone
VER=['/home/claude/skeptic/k2o/verdicts.csv']; VERE=['/home/claude/skeptic/k2e/verdicts.csv','/home/claude/skeptic/k2e/verdicts_more.csv']; NUM=H+'numbers_r2.json'
FIRST=json.load(open(H+'first_r2.json')) if os.path.exists(H+'first_r2.json') else {}   # signals that others reported first: key epic:period -> who
# notes on single stars, and signals that we set aside by hand (reason)
NOTE=json.load(open(H+'notes_r2.json')) if os.path.exists(H+'notes_r2.json') else {}
OUT=json.load(open(H+'out_r2.json')) if os.path.exists(H+'out_r2.json') else {}
TESS=[dict(tic=197793664,P=3.1334100,eP=7e-6,T0=2453.3432,eT0=.0023,b=.75,dur=.94,Rp=2.41,up=.40,lo=.27,depth=4852,S=8.58,n=69,own_ppm=5065,own=8.7,other=5.5,ind_ppm=5071,ind=10.2,ver='STANDS'),
 dict(tic=46313382,P=3.4386580,eP=1.2e-5,T0=3359.4092,eT0=.0038,b=.20,dur=1.38,Rp=2.04,up=.17,lo=.17,depth=3600,S=8.97,n=46,own_ppm=3282,own=8.8,other=5.3,ind_ppm=3809,ind=9.7,ver='STANDS')]
ORDER={'strong':0,'fair':1,'thin':2}
# bright star whose dips come out five times too shallow in our own light, those of its known planet too: size and clock from the EVEREST light
EVFIT={206119924}
SAT={206119924}   # saturated: our own pixel measurement fails there, so the second check, which added up the overflowing columns, stands in for it
# the EVEREST light eats part of its small dips: sizes brought to the mean of four versions of the folded light (EVEREST, K2SFF, K2SC, second check); value: factor in size, its relative error.
# the known planet b, measured in the same way, comes out at 0.71 Earth radii; published: 0.69
EVFAC={(206119924,3.23):(1.365,.055),(206119924,4.01):(1.200,.023),(206119924,5.62):(1.028,.048)}
def evfit(K,base='k2e'):
    import glob
    W=f'/home/claude/marion/{base}/'; pm=lambda q:(q[2]-q[1])/2
    for i in K.index[K.id.isin(EVFIT)&(K.nofit!=True)]:
        for f in glob.glob(W+f"out/top/{int(K.at[i,'id'])}_*_everest_fit.json"):
            j=json.load(open(f))
            if abs(j['P'][0]/K.at[i,'P']-1)<2e-3:
                for k,v in dict(P=round(j['P'][0],6),eP=pm(j['P']),T0=round(j['T0_bjd'][0],4),eT0=pm(j['T0_bjd']),dur=round(j['T14_h'][0],2),depth=round(j['k'][0]**2*1e6),Rp=j['Rp'][0],up=j['Rp'][2]-j['Rp'][0],lo=j['Rp'][0]-j['Rp'][1],Rp_fit=j['Rp'][0],b=j['b'][0],graz=j['graz']).items(): K.at[i,k]=v
                fa,re_=next((v for (e_,p_),v in EVFAC.items() if e_==int(K.at[i,'id']) and abs(p_/j['P'][0]-1)<3e-3),(1.,0.)); R0=K.at[i,'Rp']*fa; K.at[i,'up']=R0*np.hypot(K.at[i,'up']*fa/R0,re_); K.at[i,'lo']=R0*np.hypot(K.at[i,'lo']*fa/R0,re_); K.at[i,'Rp']=R0; K.at[i,'depth']=round(K.at[i,'depth']*fa**2)
    return K
# further signals of stars that already have one: weaker in the search than our limit, but passed by both checks (the second checker noticed them by itself, blind)
BYHAND={(212065078,3.65),(201390048,12.72),(206119924,3.23)}
def tess(): return N.tessrows(TESS,pd.read_parquet('/home/claude/marion/pc/batche1.parquet').drop_duplicates('tid').set_index('tid'))
def rows():
    K=N.k2rows('k2d',VER); K['grp']='orange'
    if os.path.exists(VERE[0]): E=evfit(N.k2rows('k2e',VERE)); E['grp']='sun-like'; K=pd.concat([K,E],ignore_index=True)
    K=K[(K.nofit!=True)|(K.own>=5)].copy(); K.loc[K.id.isin(SAT),'own']=np.nan; K=K[~((K.id==201390048)&(K.P.between(9.4,9.5)))&~((K.id==246112708)&(K.P>21))&~K.id.isin([247047370])].copy(); K['drop']=[OUT.get(f'{int(i)}:{P:.2f}','') or ('' if v=='STANDS' else 'second check: '+str(v).lower()) for i,P,v in zip(K.id,K.P,K.ver)]
    num=lambda c:pd.to_numeric(K[c],errors='coerce')
    for c,f,w in (('own',num('own')<5,'too weak in our own pixels'),('sc',num('sc')<7,'below our limit in the search'),('oe',num('oe')>=3.2,'odd and even dips differ'),('half',num('half')>=3.5,'second dip half way'),('fake',num('fake')<.003,'the light is lost off the star')): K.loc[(K['drop']=='')&f&~((w[:5]=='below')&pd.Series([(int(i),round(float(P),2)) in BYHAND for i,P in zip(K.id,K.P)],index=K.index)),'drop']=w
    T=tess(); T['drop']=''; A=pd.concat([T,K],ignore_index=True); A['hz']=[zone(a,b) for a,b in zip(A.sun,A.Teff)]; A['note']=[NOTE.get(f'{int(i)}:{P:.2f}',NOTE.get(str(int(i)),'')) for i,P in zip(A.id,A.P)]; return A
def main(keep=False):
    A=rows(); K=A[A['drop']==''].copy(); small=set(K[K.Rp.round(2)<=1.85].id); fix=json.load(open(NUM)) if os.path.exists(NUM) else {}
    def number(B,start,pre):
        st=sorted((0 if (g.tel=='TESS').all() else 1,min(ORDER[s] for s in g.strength),-max(g.ind.fillna(0)),int(i)) for i,g in B.groupby('id')); n=start; R=[]; used={v for v in fix.values() if v.startswith(pre+' ')}
        for *_,i in st:
            k=str(i)
            if k not in fix:
                while f'{pre} {n}' in used: n+=1
                fix[k]=f'{pre} {n}'; used.add(fix[k])
            no=int(fix[k].split()[1]); g=B[B.id==i].sort_values('P').copy(); g['no']=no; g['name']=[f"Marion-{'G' if pre=='G' else ''}{no} {chr(98+j)}" for j in range(len(g))]; R.append(g)
        return pd.concat(R,ignore_index=True).sort_values(['no','P']) if R else B
    M=number(K[K.id.isin(small)],78,'M'); G=number(K[~K.id.isin(small)],42,'G')
    if keep: json.dump(fix,open(NUM,'w'),indent=0)
    M['size']=np.where(M.Rp.round(2)<=1.60,'rocky size',np.where(M.Rp.round(2)<=1.85,'borderline','larger')); M.to_csv(H+'marion_r2.csv',index=False); G.to_csv(H+'marion_g_r2.csv',index=False); A[A['drop']!=''].to_csv(H+'set_aside_r2.csv',index=False); return M,G,A
if __name__=='__main__':
    M,G,A=main('--keep' in sys.argv); f=lambda r:f"{r['name']:13s} {r.star:15s} ly{r.ly:.0f} m{r.mag:.1f} R{r.Rs:.2f} T{r.Teff:.0f} P{r.P:.4f} Rp{r.Rp:.2f}+{r.up:.2f}-{r.lo:.2f} (ev {r.get('Rp_ev',np.nan):.2f}) b{r.b:.2f} S{r.sun:.1f} n{r.dips:.0f}/{r.get('ndip',np.nan):.0f} sc{r.sc:.1f} own{r.own:.1f} ev{r.second:.1f} ind{r.ind:.1f} oe{r.get('oe',np.nan)} half{r.get('half',np.nan)} fake{r.get('fake',np.nan)} ruwe{r.get('ruwe',np.nan)} sh{r.get('share',np.nan)} {r.strength} {r.note}"
    for _,r in M.iterrows(): print(f(r))
    print()
    for _,r in G.iterrows(): print(f(r))
    print(len(M),'signals on',M.no.nunique(),'stars',M.strength.value_counts().to_dict(),M['size'].value_counts().to_dict(),'| larger',len(G),'on',G.no.nunique(),G.strength.value_counts().to_dict()); print('dropped:'); print('\n'.join(f"  {r.star} {r.P:.4f} {r['drop']} | {str(r.get('why',''))[:140]}" for _,r in A[A['drop']!=''].iterrows()))
