# all published K2 periods in one table: out/k2_lit.parquet (epic, P, T0, depth, disp, src, kind)
import sys,re,glob,numpy as np,pandas as pd; sys.path.insert(0,'/home/claude/marion/k2/code'); import k2lit as Q
D=Q.D; W='/home/claude/marion/k2/'; R=[]
num=lambda s:pd.to_numeric(s.astype(str).str.strip(),errors='coerce'); ep=lambda s:pd.to_numeric(s.astype(str).str.extract(r'(2\d{8})')[0],errors='coerce')
def add(t,ec,pc,src,kind,tc=None,dc=None,disp=None,toff=0.):
    d=pd.DataFrame(dict(epic=ep(t[ec]),P=num(t[pc]),T0=(num(t[tc])+toff) if tc else np.nan,depth=num(t[dc]) if dc else np.nan,disp=t[disp].astype(str).str.strip() if isinstance(disp,str) and disp in t else (disp or ''),src=src,kind=kind)); d=d[d.epic.notna()&d.P.notna()]; R.append(d); print(f'{src:44s} {kind:15s} {len(d)}')
T=lambda f:Q.tables(D+f+'.tsv')
y=T('J_AJ_156_22'); add(y['J_AJ_156_22_candidates'],'Name','Per','Yu 2018 C16 candidates (tables 1-2)','candidate','T0','(Rp/R*)2','Cand'); add(y['J_AJ_156_22_table3'],'Name','Per','Yu 2018 C16 eclipsing binaries (table 3)','false positive','T0','(Rp/R*)2','Com'); add(y['J_AJ_156_22_table4'],'Name','Per','Yu 2018 C16 variables (table 4)','variable',disp='Com')
c=T('J_ApJS_239_5'); add(c['J_ApJS_239_5_table2'],'EPIC','Per','Crossfield 2018 C17 candidates','candidate','T0',disp='Notes'); add(c['J_ApJS_239_5_table3'],'EPIC','Per','Crossfield 2018 C17 eclipsing binaries','false positive','Epoch',toff=-2454833,disp='Comm'); add(c['J_ApJS_239_5_table4'],'EPIC','Per','Crossfield 2018 C17 variables','variable',disp='Comm')
b=Q.tables(glob.glob(D+'J_A*594_A100.tsv')[0]); k=list(b); add(b[k[0]],'Epic','Per','Barros 2016 candidates','candidate','Epoch','Depth',toff=-4833.); add(b[k[1]],'Epic','Per','Barros 2016 eclipsing binaries','false positive','Epoch','Depth',toff=-4833.)
d=T('J_AJ_154_207'); add(d['J_AJ_154_207_table3'],'EPIC','Per-K2SFF','Dressing 2017 cool dwarfs','candidate','t0-K2SFF',disp='New-disp')
p=T('J_AJ_155_21'); add(p['J_AJ_155_21_table1'],'K2OI','Per','Petigura 2018 C5-8','candidate','T0',disp='Com')
l=T('J_AJ_156_277'); add(l['J_AJ_156_277_table23'],'Cand','Per','Livingston 2018b C5-8','candidate','T0',disp='Disp')
l=T('J_AJ_156_78'); add(l['J_AJ_156_78_table1'],'EPIC','Porb','Livingston 2018a C10','candidate','T0','Depth')
m=T('J_AJ_155_136'); add(m['J_AJ_155_136_Planets'],'EPIC','Per','Mayo 2018 C0-10','candidate','T0',disp='Disp')
t=T('J_AJ_157_169'); add(t['J_AJ_157_169_table1'],'EPIC','Per','Dattilo 2019 C12 new','candidate','T0'); u=t['J_AJ_157_169_table3']; lab={'C':'candidate','E':'false positive','J':'raw'}; u['lab']=u.Label.astype(str).str.strip()
print('Dattilo labels',u.lab.value_counts().to_dict())
for a in u.lab.unique(): add(u[u.lab==a],'EPIC','Per','Dattilo 2019 training set '+a,lab.get(a,'raw'),'Time',disp='lab')
z=Q.tables(D+'part_J_AJ_159_154.tsv'); add(z['J_AJ_159_154_table3'],'EPIC','Period','Zink 2020 C5','candidate','t0'); z=Q.tables(D+'part_J_AJ_162_259.tsv'); add(z['J_AJ_162_259_table1'],'EPIC','Per','Zink 2021 all campaigns','candidate','t0')
v=T('J_ApJS_222_14'); add(v['J_ApJS_222_14_table1'],'ID','Per','Vanderburg 2016','candidate','T0','Depth'); v=T('J_ApJS_226_7'); add(v['J_ApJS_226_7_table8'],'EPIC','Per','Crossfield 2016','candidate','T0',disp='Disp'); v=T('J_ApJ_809_25'); add(v['J_ApJ_809_25_table3'],'Planet','Per','Montet 2015','candidate','Epoch',disp='Disp')
for f in('J_MNRAS_452_3561','J_AJ_154_224','J_MNRAS_463_1780','J_AJ_158_239','J_AJ_159_19','J_ApJS_255_6','J_AJ_166_33','J_AJ_157_143','J_ApJ_829_L9','J_AJ_155_119','J_AJ_160_209','J_ApA_677_A33','J_MNRAS_456_2260','J_ApA_579_A19'):
    g=glob.glob(D+f+'.tsv') or glob.glob(D+f.replace('J_Ap','J_A*')+'.tsv')
    for q in g:
        x=Q.tables(q)
        for k,w in x.items(): print('  ??',f,k,len(w),'|',' '.join(w.columns)[:200],'|',' ; '.join(map(str,w.iloc[0].tolist()))[:150])
A=pd.concat(R,ignore_index=True); A['epic']=A.epic.astype('int64'); A['disp']=A.disp.astype(str); A.to_parquet(W+'out/k2_lit.parquet'); print(len(A),A.epic.nunique())
def more():
    global A; R.clear(); x=T('J_MNRAS_452_3561')
    for k in('J_MNRAS_452_3561_table1','J_MNRAS_452_3561_table2','J_MNRAS_452_3561_table6'): add(x[k],'EPIC','Per','LaCourse 2015 C0 eclipsing binaries','false positive','BJD0')
    x=T('J_AJ_154_224'); add(x['J_AJ_154_224_Transit'],'EPIC','Per','Rizzuto 2017 clusters','candidate','T0','Depth',disp='Com',toff=2400000-2454833.); x=T('J_AJ_155_119'); add(x['J_AJ_155_119_Candidates'],'EPIC','Per','Bayliss 2018 HATS-K2 C7','candidate','Tc',disp='Class')
    x=Q.tables(glob.glob(D+'J_A*579_A19.tsv')[0]); w=list(x.values())[0]; add(w,'EPIC','Per','Armstrong 2015 C0-1 variables','variable',disp='Type')
    x=T('J_MNRAS_456_2260')
    for a,b in(('4','5'),('6','7')):
        u=x['J_MNRAS_456_2260_table'+a]; v=x['J_MNRAS_456_2260_table'+b].copy(); v['cl']=u.Class.astype(str).str.strip().values; assert (u.ID.values==v.ID.values).all(); v=v[v.cl.isin(['EA','EB'])]; add(v,'ID','Per1','Armstrong 2016 C0-4 '+a,'false positive',disp='cl')
    B=pd.concat(R,ignore_index=True); B['epic']=B.epic.astype('int64'); B['disp']=B.disp.astype(str); A=pd.concat([A,B],ignore_index=True); A.to_parquet(W+'out/k2_lit.parquet'); print(len(A),A.epic.nunique())
more()
