# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
AA3=pd.concat([M3,G3],ignore_index=True); FD3={}
FO.light=lambda r:(lambda d:(d.time_bjd.values[d.flux.notna()],d.flux.values[d.flux.notna()]-1,d.error.values[d.flux.notna()],d.campaign.values[d.flux.notna()],.49))(pd.read_csv(f"/home/claude/marion/{'k2t' if r.long else 'k2s'}/out/top/{int(r.id)}.csv"))
Zall=A3[A3['T0'].notna()].copy(); Zall['name']=[next(iter(AA3[(AA3.id==i)&((AA3.P/P-1).abs()<1e-3)]['name']),f'{int(i)}:{P:.2f}') for i,P in zip(Zall.id,Zall.P)]; Zall['no']=0
for _,r in AA3.iterrows():
    r=r.copy(); r['no']=0; FD3[r['name']]=FO.fold(r,Zall)
print(len(FD3)); print('\n'.join(f"{k:14s} scale {v['scale']:.2f} depth of the fitted dip {-v['m'].min():.3f} % deepest point {v['y'].min():.3f} T {v['T']:.2f} h, points {len(v['x'])}" for k,v in FD3.items()))
pickle.dump(FD3,open('/home/claude/marion/final/folds_r3.pkl','wb'))