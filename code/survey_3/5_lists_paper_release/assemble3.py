# Data Release 3: fainter signals of the red dwarfs that K2 watched, and planets with long years seen two or three times
# same rules as assemble.py and assemble2.py; numbers go on from Marion-117 and Marion-G63 and are never changed once given
import sys,json,os,glob,numpy as np,pandas as pd; H='/home/claude/marion/final/'; sys.path.insert(0,H); import newfinds as N
from hz import zone
VS=['/home/claude/skeptic/k2r/verdicts.csv','/home/claude/skeptic/k2r/verdicts_c.csv']; VT=['/home/claude/skeptic/k2r/verdicts_two.csv']; NUM=H+'numbers_r3.json'
jl=lambda f: json.load(open(H+f)) if os.path.exists(H+f) else {}
FIRST=jl('first_r3.json')   # signals that others reported first: key epic:period -> who
NOTE=jl('notes_r3.json'); OUT=jl('out_r3.json')   # notes on single stars, and signals set aside by hand (reason)
ORDER={'strong':0,'fair':1,'thin':2}; START_M,START_G=117,63
# orange dwarfs and sun-like stars among the stars with long years; all others are red dwarfs
GRP={212885541:'orange',248789049:'orange',229037753:'orange',245989879:'orange',210708830:'sun-like',228739306:'sun-like'}
HAND={'210708830:31.50':'fair'}   # grade lowered by hand: the two dips differ in depth in our light and in EVEREST
def two_verdicts(files):
    """the list of long years has columns of its own: brought to the names that newfinds.k2rows reads"""
    out=[]
    for f in files:
        if not os.path.exists(f): continue
        v=pd.read_csv(f).rename(columns={'spacing_d':'period_d','joint_sigma':'sigma_own'}); g=H+'_two_verdicts.csv'; v.to_csv(g,index=False); out.append(g)
    return out
def rows():
    A=N.k2rows('k2s',VS); A['grp']='red'; A['long']=False
    B=N.k2rows('k2t',two_verdicts(VT)); B['grp']=[GRP.get(int(i),'red') for i in B.id]; B['long']=True
    A=A[(A.nofit!=True)|(A.own>=5)]; A=pd.concat([A,B],ignore_index=True)
    A['drop']=[OUT.get(f'{int(i)}:{P:.2f}','') or ('' if v=='STANDS' else 'second check: '+str(v).lower()) for i,P,v in zip(A.id,A.P,A.ver)]
    num=lambda c:pd.to_numeric(A[c],errors='coerce')
    # 47 upside-down signals of the same kind, measured in the same way: ten reach 5 sigma in our own pixels and one passes 6.2, so 6.2 is the limit here
    for f,w in ((num('own')<5,'too weak in our own pixels'),(num('own')<6.2,'no stronger in our own pixels than noise can be'),((num('sc')<7)&~A.long,'below our limit in the search'),(num('oe')>=3.2,'odd and even dips differ'),(num('half')>=3.5,'second dip half way'),(num('fake')<.003,'the light is lost off the star')): A.loc[(A['drop']=='')&f,'drop']=w
    for i,P in zip(A.id,A.P):
        k=f'{int(i)}:{P:.2f}'
        if k in FIRST: A.loc[(A.id==i)&(A.P==P),'drop']='first reported by '+FIRST[k]
    for i,P in zip(A.id,A.P):
        k=f'{int(i)}:{P:.2f}'
        if k in HAND: A.loc[(A.id==i)&(A.P==P),'strength']=HAND[k]
    A['hz']=[zone(a,b) if a==a else '' for a,b in zip(A.sun,A.Teff)]; A['note']=[NOTE.get(f'{int(i)}:{P:.2f}',NOTE.get(str(int(i)),'')) for i,P in zip(A.id,A.P)]; return A
def main(keep=False):
    A=rows(); K=A[A['drop']==''].copy(); small=set(K[K.Rp.round(2)<=1.85].id); fix=json.load(open(NUM)) if os.path.exists(NUM) else {}
    def number(B,start,pre):
        st=sorted((min(ORDER[s] for s in g.strength),-max(g.ind.fillna(0)),int(i)) for i,g in B.groupby('id')); n=start; R=[]; used={v for v in fix.values() if v.startswith(pre+' ')}
        for *_,i in st:
            k=str(i)
            if k not in fix:
                while f'{pre} {n}' in used: n+=1
                fix[k]=f'{pre} {n}'; used.add(fix[k])
            no=int(fix[k].split()[1]); g=B[B.id==i].sort_values('P').copy(); g['no']=no; g['name']=[f"Marion-{'G' if pre=='G' else ''}{no} {chr(98+j)}" for j in range(len(g))]; R.append(g)
        return pd.concat(R,ignore_index=True).sort_values(['no','P']) if R else B
    M=number(K[K.id.isin(small)],START_M,'M'); G=number(K[~K.id.isin(small)],START_G,'G')
    if keep: json.dump(fix,open(NUM,'w'),indent=0)
    M['size']=np.where(M.Rp.round(2)<=1.60,'rocky size',np.where(M.Rp.round(2)<=1.85,'borderline','larger')); M.to_csv(H+'marion_r3.csv',index=False); G.to_csv(H+'marion_g_r3.csv',index=False); A[A['drop']!=''].to_csv(H+'set_aside_r3.csv',index=False); return M,G,A
if __name__=='__main__':
    M,G,A=main('--keep' in sys.argv); f=lambda r:f"{r['name']:13s} {r.star:15s} ly{r.ly:.0f} m{r.mag:.1f} R{r.Rs:.2f} T{r.Teff:.0f} P{r.P:.4f} Rp{r.Rp:.2f}+{r.up:.2f}-{r.lo:.2f} (ev {r.get('Rp_ev',np.nan):.2f}) b{r.b:.2f} graz{r.graz:.2f} S{r.sun:.2f} {r.hz} n{r.dips:.0f}/{r.get('ndip',np.nan):.0f} sc{r.sc:.1f} own{r.own:.1f} ev{r.second:.1f} ind{r.ind:.1f} oe{r.get('oe',np.nan)} half{r.get('half',np.nan)} fake{r.get('fake',np.nan)} ruwe{r.get('ruwe',np.nan)} sh{r.get('share',np.nan)} {r.strength} {r.note}"
    for _,r in M.iterrows(): print(f(r))
    print()
    for _,r in G.iterrows(): print(f(r))
    print(len(M),'signals on',M.no.nunique(),'stars',M.strength.value_counts().to_dict(),M['size'].value_counts().to_dict(),'| larger',len(G),'on',G.no.nunique(),G.strength.value_counts().to_dict()); print('dropped:'); print('\n'.join(f"  {r.star} {r.P:.4f} {r['drop']} | {str(r.get('why',''))[:140]}" for _,r in A[A['drop']!=''].iterrows()))
