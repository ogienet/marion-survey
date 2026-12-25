# puts the numbered lists together: the first 49 stars as they were, then the finds of the later searches from Marion-50 and Marion-G13 on
# rule: a number, once given, is never changed or used again
import sys,json,os,numpy as np,pandas as pd; H='/home/claude/marion/final/'; sys.path.insert(0,H); import newfinds as N
from hz import zone
NOTE={247335183:'beside a published candidate at 8.39 d',210495066:'beside a published candidate at 3.74 d',247444723:'pair of stars 0.4 arcsec apart; another signal at 1.63 d comes from the same pair',212094353:'pair of equal stars 0.2 arcsec apart',246313886:'beside a published candidate at 1.83 d; odd and even dips differ a little',246851148:'beside a published candidate at 18.90 d',228983588:"beside Santoni's candidate at 9.33 d",248731669:"beside others' candidates at 2.62 and 21.95 d; its dips grow shallower through the campaign",206344313:'beside a published candidate at 5.23 d',220556827:'beside a published candidate at 6.53 d',220522664:'beside the known planet K2-149 b at 11.33 d and a published candidate at 16.37 d',212836621:"beside Aggarwal's candidate at 2.79 d",211797214:"beside Aggarwal's candidate at 15.57 d",251384468:'beside a published candidate at 5.42 d',212401545:'Gaia sees the star wobble: it may be a close pair',246402240:'Gaia sees the star wobble a little: it may be a close pair',201304636:'fainter star 1.2 arcsec away',211525593:'an earlier search had this signal at half the period, marked as junk',68765545:'a star 2.5 arcsec away is unlikely to cause the dip but not fully ruled out',198280477:'a faint star 5.4 arcsec away is unlikely to cause the dip but not fully ruled out'}
# signals that the second check accepts but that fail one of our own rules, or that somebody else reported first
OUT={(251533018,.497):'the light is lost 2 arcsec off the star',(211999750,.573):'odd and even dips differ',(235125598,25.63):'a second, weaker dip may sit half way between the dips',(220266255,20.32):'reported first by A. Paliwal, October 2026',(211407435,18.732):'only grazes its star: could be a giant planet or a small star',(202137680,18.67):'only two dips',(205974080,.947):'pair of stars that eclipses',(215819745,1.539):'our two checks disagree on which star of a wide pair dims',(59653852,3.4244):'the light is lost at another star 9.6 arcsec away',(251580674,11.0):'our two checks disagree on whether the light is lost at the star',(205224877,1.777):'our two checks disagree on whether the light is lost at the star',(205911796,2.2016):'weak; the second check finds a better period, 2.2010 d, and a further signal at 5.13 d'}
def out(i,P): return next((w for (a,b),w in OUT.items() if a==i and abs(P/b-1)<3e-3),None)
def new():
    T=N.tess(); L=[T]
    for b,v in (('k2b','/home/claude/skeptic/k2n/verdicts.csv'),('k2c','/home/claude/skeptic/k2m/verdicts.csv')):
        if os.path.exists(v): K=N.k2rows(b,[v]); L.append(K[K.nofit!=True])
    if os.path.exists(H+'extra_tess.csv'): L.append(pd.read_csv(H+'extra_tess.csv'))
    A=pd.concat(L,ignore_index=True); A['drop']=[out(int(i),P) or ('' if v=='STANDS' else 'second check: '+str(v).lower()) for i,P,v in zip(A.id,A.P,A.ver)]
    k=A.tel=='K2'; A.loc[k&(A['drop']=='')&(A.own<5),'drop']='too weak in our own pixels'; A.loc[k&(A['drop']=='')&(pd.to_numeric(A.oe,errors='coerce')>=3.2),'drop']='odd and even dips differ'; A.loc[k&(A['drop']=='')&(pd.to_numeric(A.half,errors='coerce')>=3.5),'drop']='second dip half way'; A.loc[k&(A['drop']=='')&(pd.to_numeric(A.fake,errors='coerce')<.003),'drop']='the light is lost off the star'
    # the one candidate from the original Kepler field: fit on its quarter, scaled to the raw-pixel depths of the finder and the second checker
    f=json.load(open('/home/claude/marion/k2c/out/top/9136993_1_own_fit.json')); q=np.mean([1,1965/1720,2230/1720]); s=np.sqrt(q); e=np.std([1,1965/1720,2230/1720],ddof=1)/np.sqrt(3)/q/2; R=f['Rp'][0]*s
    A=pd.concat([A,pd.DataFrame([dict(tel='Kepler',star='KIC 9136993',id=9136993,ra=282.88803,dec=45.519321,ly=3261.56/3.2943,mag=16.72,Rs=.431,Ms=.426,Teff=3753.,P=f['P'][0],eP=(f['P'][2]-f['P'][1])/2,T0=f['T0_bjd'][0],eT0=(f['T0_bjd'][2]-f['T0_bjd'][1])/2,dur=f['T14_h'][0],depth=f['k'][0]**2*1e6*q,Rp=R,up=R*np.hypot((f['Rp'][2]-f['Rp'][0])/f['Rp'][0],e),lo=R*np.hypot((f['Rp'][0]-f['Rp'][1])/f['Rp'][0],e),Rp_fit=f['Rp'][0],b=f['b'][0],graz=f['graz'],sun=.431**2*(3753/5772)**4/((.426*(f['P'][0]/365.25)**2)**(1/3))**2,dips=7,own=9.1,second=np.nan,ind=10.7,ver='STANDS',strength='thin',score=3,sc=8.7,drop='',camps='Q7')])],ignore_index=True); A.loc[A.id.isin([248731669,246313886]),'strength']='fair'; A['hz']=[zone(a,b) for a,b in zip(A.sun,A.Teff)]; A['note']=[NOTE.get(int(i),'') for i in A.id]; return A
ORDER={'strong':0,'fair':1,'thin':2}
def main():
    D=pd.read_csv(H+'marion.csv'); G=pd.read_csv(H+'marion_g.csv'); A=new(); K=A[A['drop']==''].copy(); small=set(K[K.Rp.round(2)<=1.85].id)
    fix=json.load(open(H+'numbers_new.json')) if os.path.exists(H+'numbers_new.json') else {}   # star -> number, kept once given
    def number(B,start,pre):
        st=[]
        for i,g in B.groupby('id'): st.append((min(ORDER[s] for s in g.strength),-max(g.ind.fillna(0)),int(i)))
        st.sort(); n=start; rows=[]; used={v for k,v in fix.items() if v.startswith(pre+' ')}
        for _,_,i in st:
            k=str(i)
            if k not in fix:
                while f'{pre} {n}' in used: n+=1
                fix[k]=f'{pre} {n}'; used.add(fix[k])
            no=int(fix[k].split()[1]); g=B[B.id==i].sort_values('P').copy(); g['no']=no; g['name']=[f"Marion-{'G' if pre=='G' else ''}{no} {chr(98+j)}" for j in range(len(g))]; rows.append(g)
        return pd.concat(rows,ignore_index=True).sort_values(['no','P']) if rows else B
    R=number(K[K.id.isin(small)],50,'M'); L=number(K[~K.id.isin(small)],13,'G')
    if '--keep' in sys.argv: json.dump(fix,open(H+'numbers_new.json','w'),indent=0)
    # what later work changed in the first list
    a=D.name=='Marion-1 b'; D.loc[a,['Rp','up','lo','depth']]=[1.33,.12,.11,2400.]; a=D.name=='Marion-1 c'; D.loc[a,['Rp','up','lo','depth']]=[1.56,.13,.13,3120.]; D.loc[D.no==1,'note']='the two planets pull on each other: about 2.2 and 4.8 Earth masses'
    a=D.name=='Marion-18 b'; D.loc[a,'strength']='thin'; D.loc[a,'note']='close pair of stars, 0.3 arcsec apart; the dips look much deeper to TESS, so the size is not safe'
    for n,P,e in (('Marion-5 b',5.257523,2e-5),('Marion-20 b',.4915317,1.5e-6)): D.loc[D.name==n,['P','eP']]=[P,e]
    for n,P,e in (('Marion-G10 b',7.541484,2.5e-5),('Marion-G4 b',9.435729,4e-5)): G.loc[G.name==n,['P','eP']]=[P,e]
    D.loc[D.name=='Marion-20 b','note']='TESS sees the same dips years later; period close to a rhythm of the K2 telescope itself'; G.loc[G.name.isin(['Marion-G4 b','Marion-G10 b']),'note']='TESS sees the same dips years later'
    M=pd.concat([D,R],ignore_index=True); GG=pd.concat([G,L],ignore_index=True); M['size']=np.where(M.Rp.round(2)<=1.60,'rocky size',np.where(M.Rp.round(2)<=1.85,'borderline','larger')); M.to_csv(H+'marion_all.csv',index=False); GG.to_csv(H+'marion_g_all.csv',index=False); A[A['drop']!=''].to_csv(H+'set_aside_new.csv',index=False); return M,GG,A
if __name__=='__main__':
    M,GG,A=main(); f=lambda r:f"{r['name']:13s} {r.star:15s} ly{r.ly:.0f} m{r.mag:.1f} R{r.Rs:.2f} P{r.P:.4f} Rp{r.Rp:.2f}+{r.up:.2f}-{r.lo:.2f} b{r.b:.2f} S{r.sun:.2f} {str(r.hz)[:4] if isinstance(r.hz,str) else ''} n{r.dips:.0f} own{r.own:.1f} 2nd{r.second:.1f} ind{r.ind:.1f} {r.strength} {r.note if isinstance(r.note,str) else ''}"
    for _,r in M[M.no>=50].iterrows(): print(f(r))
    print()
    for _,r in GG[GG.no>=13].iterrows(): print(f(r))
    print(len(M),'signals on',M.no.nunique(),'stars',M.strength.value_counts().to_dict(),M['size'].value_counts().to_dict(),'| larger',len(GG),'on',GG.no.nunique(),GG.strength.value_counts().to_dict()); print('dropped:'); print('\n'.join(f"  {r.star} {r.P:.4f} {r['drop']}" for _,r in A[A['drop']!=''].iterrows()))
