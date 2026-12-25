# facts and notes for the third paper, taken from the final lists and the saved tables; writes facts.json
import json,re,datetime as dt,numpy as np,pandas as pd
from astropy.time import Time
B='/home/claude/marion/paper3/'; F='/home/claude/marion/final/'; SK='/home/claude/skeptic/k2r/'; D=B+'data/'
M=pd.read_csv(F+'marion_r3.csv'); G=pd.read_csv(F+'marion_g_r3.csv'); A=pd.concat([M,G],ignore_index=True); X=pd.read_csv(F+'set_aside_r3.csv'); Od=pd.read_csv('/home/claude/marion/fpp/odds_r3.csv').set_index('name')
W=lambda n:('zero one two three four five six seven eight nine ten eleven twelve'.split()[n] if n<13 else str(n)); WC=lambda n:W(n).capitalize() if n<13 else str(n)
R=lambda e,P:A[(A.id==e)&((A.P/P-1).abs()<3e-3)].iloc[0]
def join(L): return ', '.join(L[:-1])+' and '+L[-1] if len(L)>1 else L[0]
def names(L):
    """'Marion-46 b, 49 b and 59 b' from full names"""
    L=list(L); return join([L[0]]+[x.replace('Marion-','') for x in L[1:]])
Q={}
# ---- Section 1 and 2: the faint signals and the noise test
f=pd.read_csv(D+'faint_signals.csv'); u=pd.read_csv(D+'noise_test.csv'); s=f.sigma_own; b2=json.load(open('/home/claude/marion/paper2/base.json'))
Q.update(n62=len(f),n62stars=f.star.nunique(),sc_lo=float(f.search_score.min()),sc_hi=float(f.search_score.max()),quiet2=int(round(b2['quiet_all'],-2)),f_lt5=int((s<5).sum()),f_med_lo=float(s[s<5].median()),f_ge62=int((s>=6.2).sum()),f_mid=int(((s>=5)&(s<6.2)).sum()))
red=u.group.str.contains('red'); z=u.sigma_upside_down
Q.update(nup=len(u),nup5=int((z>=5).sum()),nupred=int(red.sum()),nup5red=int((z[red]>=5).sum()),up_k2x=int((u.group=='smaller red dwarfs').sum()),up62=int((z>=6.2).sum()))
Q['t1']=[(g,int(k.sum()),int((z[k]>=5).sum()),int((z[k]>=6.2).sum()),float(z[k].max())) for g,k in (('Smaller red dwarfs, up to 0.46 Sun radii',u.group=='smaller red dwarfs'),('Larger red dwarfs',u.group=='larger red dwarfs'),('Orange and sun-like stars',u.group=='orange and sun-like stars'))]
E=pd.concat([pd.read_csv(F+x).assign(rel=n) for x,n in (('marion_all.csv',1),('marion_g_all.csv',1),('marion_r2.csv',2),('marion_g_r2.csv',2))],ignore_index=True); E=E[E.tel=='K2']; lo=E[E.own<6.2]; assert (lo.strength=='thin').all()
key=lambda n:(n.startswith('Marion-G'),int(re.search(r'\d+',n)[0]),n); L=sorted(lo.name,key=key); m_=[x for x in L if 'G' not in x]; g_=[x for x in L if 'G' in x]; Q.update(n12=len(E),n12lt=len(lo),n12names=names(m_)+' on the main list, and '+names(g_)+' on the list of larger ones')
print('K2 candidates of papers I and II:',len(E),'below 6.2 sigma:',len(lo),'nan',int(E.own.isna().sum()))
# ---- Section 3: pairs of single dips
I=pd.read_csv(D+'fake_planets_long_years.csv'); J=I[I.dips_in_the_light>=2]; rb=(1,1.4,1.8,2.4,3.1,4); fd=J.found=='yes'
Q['t2inj']=[(nm,[int(round(100*fd[k&(J.planet_radius_earth>=a)&(J.planet_radius_earth<c)].mean())) for a,c in zip(rb,rb[1:])]) for nm,k in (('Red dwarfs',J.group.str.contains('red')),('Red dwarfs brighter than magnitude 14.5',J.group.str.contains('red')&(J.kepler_magnitude<14.5)),('Orange dwarfs',J.group=='orange dwarfs'),('Sun-like stars',J.group=='sun-like stars'))]
p=pd.read_csv(D+'pairs_real_light.csv'); d=pd.read_csv(D+'pairs_upside_down.csv'); w=pd.read_csv(D+'pairs_measured_in_raw_pixels.csv'); both=lambda q,v:int(((q.sigma1_everest>=v)&(q.sigma2_everest>=v)).sum()); w5=w[w.sigma_own>=5]
Q.update(two_stars=80110,two_red=47630,two_orange=15592,two_sun=16888,inj_n=len(I),pu5=len(p),pu5s=p.star.nunique(),pd5=len(d),pd5s=d.star.nunique(),pu6=676,pd6=2,pu7=492,pd7=0,pm=len(w),pms=w.star.nunique(),pm5=len(w5),pm5s=w5.star.nunique()); print('pairs at 6 and 7 sigma after rounding:',both(p,6),both(d,6),both(p,7),both(d,7)); assert (both(p,6),both(d,6),both(p,7),both(d,7))==(676,2,492,0)
assert Q['two_stars']==Q['two_red']+Q['two_orange']+Q['two_sun']
Q.update(rs_known=18,rs_weak=4,rs_other=2,rs_left=11,two_stand_s=8,two_new=6); assert Q['rs_known']+Q['rs_weak']+Q['rs_other']+1+Q['rs_left']==Q['pm5s'],Q['pm5s']
ib=pd.read_csv(D+'dates_in_between.csv'); two=A[A.dips==2]; ib=ib[ib.star.isin(two.star)&ib.apply(lambda r:any(abs(r.spacing_d/P-1)<3e-3 for P in two.P[two.star==r.star]),axis=1)]; assert ib.star.nunique()==6 and (ib.dates_seen>0).all() and len(ib)==30; Q['ib_min']=float(np.floor(ib.full_dip_excluded_sigma.min())); print('dates in between:',len(ib),ib.full_dip_excluded_sigma.min())
# ---- Section 4: second check, clocks, third version, odds
v=pd.read_csv(SK+'verdicts.csv'); t=pd.read_csv(SK+'verdicts_two.csv'); c=pd.read_csv(SK+'verdicts_c.csv')
for q,k in ((v,'key_k2r.json'),(t,'key_k2r_two.json'),(c,'key_k2r_c.json')): kk=json.load(open(F+k)); q['kind']=[kk[str(n)][1] for n in q['no']]
V=pd.concat([v,t,c],ignore_index=True); cls=np.where(V.kind.str.startswith('fake'),'fake',np.where(V.kind.str.startswith('known'),'known','real')); n=lambda a,b=None:int(((cls==a)&((V.verdict==b) if b else True)).sum())
Q.update(chk_real=n('real'),chk_fake=n('fake'),chk_known=n('known'),chk_kpass=n('known','STANDS'),chk_stand=n('real','STANDS'),chk_doubt=n('real','DOUBTFUL'),chk_fall=n('real','FALLS')); assert n('fake','FALLS')==n('fake') and n('known')-n('known','STANDS')==1
Q.update(clk_n=173,clk_tce=28029,n_oth=4,n_oths=3)
k=pd.read_csv(F+'k2sc_check.csv'); k=k[(k.release==3)&k.name.isin(A.name)]; Q.update(sc_n=len(k),sc_5=int((k.sigma_k2sc>=5).sum()),sc_first=int((pd.to_numeric(k.rank_in_blind_search,errors='coerce')==1).sum())); r=k[k.sigma_k2sc<5].set_index('name').sigma_k2sc; assert set(r.index)=={'Marion-131 b','Marion-G66 b'}
Q['sc_text']=f"The two exceptions are Marion-131 b, with {r['Marion-131 b']:.1f}σ, and Marion-G66 b, for which K2SC holds only one of the two dips, in noisy light."
o=Od.odds_false; Q['odds_text']=f"They run from {max(1,round(100*o.min()))}% ({o.idxmin()}) to {round(100*o.max())}% ({o.idxmax()}). Added up, we expect fewer than one pair of eclipsing stars among the {len(A)} candidates, and two or three planets that circle another star than we think."; print('odds sums',Od.odds_pair.sum(),Od.odds_other_star.sum()); assert Od.odds_pair.sum()<1 and 2<=Od.odds_other_star.sum()<=3
# ---- Section 5: notes on single stars
N=[]
def note(e,P,tx): q=R(e,P); N.append((A.index[A['name']==q['name']][0],f"- **{q['name']}** "+tx))
q=R(210396566,1.60067); note(210396566,1.60067,f"circles the nearest star of the list, {q.ly:.0f} light-years away. TESS has watched the star too, and at the predicted times its light shows a dip of the right depth, at 3.3σ. One random clock in six does as well, so this decides nothing.")
note(247991373,29.506,f"has the longest year among the candidates with three or more transits, {R(247991373,29.506).P:.1f} days.")
note(216372661,.73945,f"has the highest odds of being false, {round(100*o['Marion-124 b'])}%. Only 45% of the light in our aperture comes from its star. We corrected the depth for that.")
note(228729463,14.84,"rests on five transits. In a blind search of the K2SC light it is the strongest signal of its star.")
note(212145282,5.14614,"belongs to a pair of red dwarfs that are almost equally bright and 1.4″ apart. It could circle either. The second check passed it, but not by much.")
note(248145258,5.0697,f"is the weakest candidate that passed the second check, at {R(248145258,5.0697).ind:.1f}σ. A faint star lies 2.7″ from its own.")
note(212885541,34.061,"is the only candidate of this paper with strong evidence.")
note(210708830,31.498,"has a star with another candidate, at 5.74 days ([del Ser et al. 2022](https://arxiv.org/abs/2210.10805)). In our light the first dip is 0.131% ± 0.008% deep and the second 0.077% ± 0.008%, and the thrusters fired during the second. The second check found the two alike.")
note(228739306,25.96,"would be the second planet of K2-248, whose planet b has a year of 7.17 days. The thrusters fired at the start of both dips.")
note(202137680,18.653,"comes from campaign 0, the test run of the mission, with only 36 days of good data.")
g=[x for x in A[(A.b>=.92)|(A.up>1)].name]; assert g==['Marion-G69 b','Marion-G71 b'],g
N.append((A.index[A['name']==g[0]][0],f"- **{g[0]}** and **{g[1].replace('Marion-','')}** only graze their stars."))
Q['notes']='\n'.join(x for _,x in sorted(N))
ds_v=pd.read_csv(SK+'verdicts_d.csv').set_index('epic').loc[236344753]; assert ds_v.verdict=='STANDS'; ds=json.load(open(F+'double_star_fit.json')); mean=lambda w,k:(ds[w+'_E'][k][0]+ds[w+'_S'][k][0])/2; Q['ds_text']=f"EPIC 236344753 (TIC 83168309) is a star of magnitude 10.7 about 310 light-years away. Gaia splits it into two orange dwarfs of similar brightness. They lie 1.85″ apart, about 176 times the distance from Earth to the Sun, and move together. K2 recorded two dips of 0.047%, each {mean('brighter','T14'):.1f} hours long, on October 7 and November 10, 2016, {mean('brighter','P'):.2f} days apart (Figure 5). Half way between them the light is steady. The image of so bright a star overflows, so our own aperture loses most of each dip, as it did for K2-116 in the second paper. The second checker got the star on a separate list of four bright stars and added up whole columns of pixels instead. It measured the two dips together at {ds_v.joint_sigma:.0f}σ, ruled out every shorter fraction of the time between them, and placed the lost light on the brighter star, at about 4σ against the fainter one. If one planet makes both dips, it has about {mean('brighter','Rp'):.1f} Earth radii and gets about ten times as much light as Earth. We give it no name of ours, because other teams were on its track long before us. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=83168309) shows a spectrum of July 2017 and sharp images of April 2018, but no result, and we found none published. TESS watched the star in one sector, in April 2025, and the dip expected then most likely fell into a gap in the data."
# ---- Section 8
j0=Time(dt.datetime(2027,1,1),scale='utc').tdb.jd; e=pd.Series([np.hypot(r.eT0,np.ceil((j0-r['T0'])/r.P)*r.eP)*24 for _,r in A.iterrows()],index=A.name); tw=e[two.name]; Q['e27_two']=f"{tw.min():.0f} to {tw.max():.0f} hours"
gd=A[A.camps=='5/18'].name; assert (e[gd]<=1).all() and (e[~e.index.isin(gd)]>1).all(); Q.update(e27_good=len(gd),e27_names=names(gd),n_partA=int((f.name.fillna('')!='').sum()))
y=A.sort_values('depth',ascending=False).head(3); Q['deep_text']=join([f"{r['name']} ({r.depth/1e4:.2f}%)" for _,r in y.iterrows()])
json.dump(Q,open(B+'facts.json','w'),indent=0,ensure_ascii=False)
for a,b in Q.items(): print(a,':',b)
