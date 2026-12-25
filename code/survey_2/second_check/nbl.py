from analyse import *
seen=set()
for r in LIST.itertuples():
    e=int(r.epic)
    if e in seen: continue
    seen.add(e); c=camps(r)[0]; o=load_tpf(e,c); G=gaia_px(o,e,EPOCH[c]); H=G[(G.sep>0)&(G.sep<22)].sort_values('sep'); H=H[(H.phot_g_mean_mag-G.phot_g_mean_mag[0]<8.5)|~np.isfinite(H.phot_g_mean_mag)]
    print(e,'lines',[int(x.no) for x in LIST.itertuples() if x.epic==e],'G %.2f BP-RP %.2f plx %.2f ruwe %.2f'%(G.phot_g_mean_mag[0],G.phot_bp_mean_mag[0]-G.phot_rp_mean_mag[0],G.parallax[0],G.ruwe[0]),'sat' if len(satcols(o)) else '','| neighbours:',' '.join(f"{a:.1f}\"({m-G.phot_g_mean_mag[0]:+.1f}; plx {p:.1f})" for a,m,p in list(zip(H.sep,H.phot_g_mean_mag,H.parallax))[:9]),(len(H)-9 if len(H)>9 else ''))
