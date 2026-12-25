# Data Release 4: planets with long years around stars that K2 watched in two or more campaigns, and further planets of the stars on our own lists
# same rules as the lists before; numbers go on from Marion-132 and Marion-G73 and are never changed once given; a further planet of a listed star keeps the star's number and takes the next letter
# a signal gets a number only if we found no sign that anybody had seen it before
import sys,json,os,glob,pickle,numpy as np,pandas as pd; H='/home/claude/marion/final/'; sys.path.insert(0,H)
from hz import zone,lim
SIB='/home/claude/marion/sib/'; FIT=pickle.load(open(SIB+'fits4.pkl','rb')); NUM=H+'numbers_r4.json'; BK=2454833.
V1,K1='/home/claude/skeptic/k2v/verdicts.csv',SIB+'key_k2v.json'; V2,K2='/home/claude/skeptic/k2w/verdicts.csv',SIB+'key_k2w.json'
OD=pd.read_csv(H+'odds_r4.csv').set_index('key') if os.path.exists(H+'odds_r4.csv') else None
FOLD={211904757:'k2',211407372:'k2',212621588:'k2',211828663:'k2b',211694226:'k2b',212563850:'k2c',206344313:'k2c',211970147:'k2d',248604454:'k2d',201542987:'k2d',211754117:'k2d',211711685:'k2e',211514919:'k2e',212157852:'k2e',211808916:'k2e',211351097:'k2e'}
GRP={**{e:'red' for e in (211904757,211407372,212621588,211828663,211694226,206344313)},**{e:'orange' for e in (212563850,211970147,248604454,201542987,211754117)},**{e:'sun-like' for e in (211711685,211514919,212157852,211808916,211351097)}}
TEFF={211904757:3554.,211407372:3706.,212621588:3549.9,211828663:3695.}
LIM={'red':6.2,'orange':5.0,'sun-like':5.0}
STAR={211904757:('Marion-4','c'),206344313:('Marion-G15','c'),201542987:('Marion-G45','c'),248604454:('Marion-83','c')}   # stars that have a number already
FIRST={211970147:'c'}   # the star has a confirmed planet b
# key: star, name of the fit in fits4 (None: fit of the usual kind in out/top), number of dips, own sigma, EVEREST sigma, list and number in the second check, campaigns, how it was found
S={'211904757c':(211904757,'211904757',3,10.9,15.0,(1,972),'5/16/18','box'),'211407372b':(211407372,'211407372',3,14.3,17.4,(1,965),'5/18','box'),'211711685b':(211711685,'211711685',5,8.3,11.0,(1,953),'5/16/18','box'),
   '211711685c':(211711685,'211711685L',2,float(np.hypot(13.8,16.7)),20.4,(2,1003),'5/16','pair'),'212621588b':(212621588,'212621588',2,float(np.hypot(11.5,5.8)),26.2,(2,1025),'6/17','pair'),'211514919b':(211514919,'211514919',3,12.8,15.0,(2,1019),'16/18','single dips'),
   '211970147c':(211970147,'211970147',3,10.6,11.7,(1,961),'5/16/18','box'),'206344313c':(206344313,None,7,7.3,6.5,(1,973),'3','own stars'),'248604454c':(248604454,None,19,7.3,4.4,(1,971),'14','own stars'),
   '212157852b':(212157852,'212157852',3,12.0,12.7,(2,1011),'5/16/18','single dips'),'212563850c':(212563850,'212563850',2,float(np.hypot(10.6,7.8)),14.6,(2,1016),'6/17','pair'),'211351097b':(211351097,'211351097',2,float(np.hypot(8.8,11.4)),17.4,(2,1009),'5/18','pair'),
   '211828663b':(211828663,'211828663',4,6.1,9.8,(1,979),'5/16/18','box'),'201542987c':(201542987,None,8,6.8,5.8,(1,955),'1','own stars'),'211808916b':(211808916,None,5,5.7,6.8,(1,969),'5/16/18','box'),'211754117d':(211754117,None,3,4.5,8.7,(1,966),'5/16/18','box'),'211694226c':(211694226,None,4,5.0,7.9,(1,951),'5/16/18','box')}
PP={'206344313c':10.8872,'248604454c':4.1409,'201542987c':9.9722,'211808916b':39.847,'211754117d':65.720,'211694226c':58.668}   # years of the signals without a fit in fits4
OTHER={'212157852b':'other teams followed the star','212563850c':'Hidalgo Soto 2020 (without a year) and ProtoJeb21 2021','211351097b':'LaCourse & Jacobs 2018 (one dip) and Dholakia et al. 2020 (both dips)','211711685c':'Kovacs 2020 (one more dip of the star in campaign 5, without a date)'}
HAND=json.load(open(H+'hand_r4.json')) if os.path.exists(H+'hand_r4.json') else {}
def verd():
    out={}
    for n,(v,k) in enumerate(((V1,K1),(V2,K2)),1):
        if os.path.exists(v):
            t=pd.read_csv(v); c='no' if 'no' in t else t.columns[0]
            for r in t.itertuples(): out[(n,int(getattr(r,c)))]=r
    return out
def rows():
    W=verd(); out=[]
    for key,(e,ft,nd,own,ev,chk,camps,how) in S.items():
        x=pd.read_parquet(f'/home/claude/marion/{FOLD[e]}/data/sample_k2.parquet').drop_duplicates('epic').set_index('epic').loc[e]; T=TEFF.get(e,float(x.Teff)); R,M=float(x.R),float(x.M); g=GRP[e]; v=W.get(chk); ver='' if v is None else str(v.verdict); ind=np.nan if v is None else float(getattr(v,'sigma_own',getattr(v,'joint_sigma',np.nan)))
        q=dict(key=key,tel='K2',star=f'EPIC {e}',id=e,grp=g,ra=float(x.ra),dec=float(x.dec),epoch=float(x.ref_epoch),ly=float(x.dist)*3.26156,mag=float(x.Kp),Rs=round(R,4),Ms=round(M,4),Teff=T,ndip=nd,own=round(own,1),second=ev,ind=ind,ver=ver,camps=camps,how=how,ruwe=float(x.ruwe) if x.ruwe==x.ruwe else np.nan)
        if ft:
            o=FIT[ft]; tw='years' in o;
            if tw: y=max(o['years'],key=lambda z:z[2]); P,eP,t0,et=y[1],o['gap'][1]/y[0],o['tc'][1][0],o['tc'][1][1]; q.update(gap=o['gap'][0],e_gap=o['gap'][1],t1=o['tc'][0][0]+BK,e_t1=o['tc'][0][1],n_years=len(o['years']),w_year=y[2]); b=o['b_w']
            else: (P,eP),(t0,et),b=o['P'],o['T0'],o['b']
            q.update(P=P,eP=eP,T0=t0+BK,eT0=et,dur=o['T14_h'][0],depth=((o['Rp'][0]/(q['Rs']*109.076))**2*1e6),Rp=o['Rp'][0],up=o['Rp'][2]-o['Rp'][0],lo=o['Rp'][0]-o['Rp'][1],b=b[0],graz=o['graz'],two=tw)
        elif key in PP:
            P=PP[key]; o=next((json.load(open(f)) for f in glob.glob(f'/home/claude/marion/{FOLD[e]}/out/top/{e}_*_own_fit.json') if abs(json.load(open(f))['P'][0]/P-1)<2e-3),None)
            if o is None: q.update(P=P,two=False)
            else: pm=lambda z:(z[2]-z[1])/2; q.update(P=o['P'][0],eP=pm(o['P']),T0=o['T0_bjd'][0],eT0=pm(o['T0_bjd']),dur=o['T14_h'][0],depth=o['k'][0]**2*1e6,Rp=o['Rp'][0],up=o['Rp'][2]-o['Rp'][0],lo=o['Rp'][0]-o['Rp'][1],b=o['b'][0],graz=o['graz'],two=False)
        a=(M*(q['P']/365.25)**2)**(1/3); q['a_au']=a; q['sun']=R**2*(T/5772)**4/a**2; q['hz']=zone(q['sun'],T); many='/' in camps; st=ver=='STANDS'; ow=own if own==own else ind
        sc=sum((ev>=8.25,ow>=6.95,many or (ow>=9.95 and ev>=9.95),st,st and ind>=6.95)); q['score']=sc; q['strength']=HAND.get(key,{}).get('strength','strong' if sc==5 else 'fair' if sc==4 else 'thin')
        d=''
        if key in OTHER: d='seen by others: '+OTHER[key]
        elif own<LIM[g]: d=f'{own:.1f} sigma in our own pixels, below the limit of {LIM[g]}'
        elif ver not in ('','STANDS'): d='second check: '+ver.lower()
        q['drop']=HAND.get(key,{}).get('drop',d); q['year_list']='' if not q.get('two') else ' '.join(f'{y[1]:.2f}:{y[2]:.4f}' for y in FIT[ft]['years'])
        if OD is not None and key in OD.index: q.update(odds_false=OD.odds_false[key],odds_pair=OD.odds_pair[key],odds_other=OD.odds_other[key])
        out.append(q)
    return pd.DataFrame(out)
ORDER={'strong':0,'fair':1,'thin':2}; START_M,START_G=133,74
def main(keep=False):
    A=rows(); K=A[A['drop']==''].copy(); fix=json.load(open(NUM)) if os.path.exists(NUM) else {}; nm={}
    new=K[~K.id.isin(STAR)]; small=set(new[new.Rp.round(2)<=1.85].id)
    for pre,ids,n in (('M',small,START_M),('G',set(new.id)-small,START_G)):
        st=sorted((min(ORDER[s] for s in g.strength),-max(g.ind.fillna(0)),int(i)) for i,g in new[new.id.isin(ids)].groupby('id')); used={v for v in fix.values() if v.startswith(pre+' ')}
        for *_,i in st:
            if str(i) not in fix:
                while f'{pre} {n}' in used: n+=1
                fix[str(i)]=f'{pre} {n}'; used.add(fix[str(i)])
    for i,g in K.groupby('id'):
        if i in STAR: base,l0=STAR[i]
        else: p,no=fix[str(i)].split(); base,l0='Marion-'+('G' if p=='G' else '')+no,FIRST.get(i,'b')
        for j,k in enumerate(g.sort_values('P').key): nm[k]=f'{base} {chr(ord(l0)+j)}'
    A['name']=A.key.map(nm).fillna(''); K=A[A.name!=''].copy(); num=lambda s:int(''.join(c for c in s.split('-')[1].split()[0] if c.isdigit())); K['no']=K.name.map(num); K['list']=np.where(K.name.str.contains('-G'),'larger','main')
    if keep: json.dump(fix,open(NUM,'w'),indent=0)
    M=K[K.list=='main'].sort_values(['no','name']); G=K[K.list=='larger'].sort_values(['no','name']); M.to_csv(H+'marion_r4.csv',index=False); G.to_csv(H+'marion_g_r4.csv',index=False); A[A.name==''].to_csv(H+'set_aside_r4.csv',index=False); return M,G,A
if __name__=='__main__':
    M,G,A=main('--keep' in sys.argv); f=lambda r:f"{r['name']:13s} {r.star:15s} {r.grp:8s} ly{r.ly:.0f} m{r.mag:.1f} R{r.Rs:.2f} T{r.Teff:.0f} P{r.P:.4f}+-{r.eP:.4f} T{r.dur:.2f}h {r.depth:.0f}ppm Rp{r.Rp:.2f}+{r.up:.2f}-{r.lo:.2f} b{r.b:.2f} graz{r.graz:.2f} S{r.sun:.2f} {r.hz} n{r.ndip} own{r.own:.1f} ev{r.second:.1f} ind{r.ind} {r.ver} {r.strength}({r.score}) {r['drop']}"
    for t in (M,G,A[A.name=='']):
        for _,r in t.iterrows(): print(f(r) if r.get('Rp')==r.get('Rp') else f"{r.star} P{r.P} {r['drop']}")
        print()
