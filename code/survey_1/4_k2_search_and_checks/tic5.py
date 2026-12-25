import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import pandas as pd,numpy as np,glob
s=pd.read_parquet('/home/claude/marion/k2/data/sample_k2.parquet').set_index('epic'); m=pd.read_pickle('/home/claude/marion/mdwarfs.pkl'); z=np.load('/home/claude/marion/tl_ids.npz'); E=[int(x) for x in sys.argv[1:]] or [248440276,211672588,248760401,247094147,228740289]
for e in E:
    x=s.loc[e]; d=np.hypot((m.ra-x.c_ra)*np.cos(np.radians(x.c_dec)),m.dec-x.c_dec)*3600; j=d.idxmin(); ok=d[j]<8; t=int(m.tid[j]) if ok else None
    print(e,f"RA {x.ra:.5f} Dec {x.dec:.5f} G {x.G:.2f} Kp {x.Kp:.2f} BP-RP {x.bprp:.2f} K {x.K:.2f} dist {x.dist:.1f} pc R {x.R:.3f} M {x.M:.3f} Teff {x.Teff:.0f} pm {np.hypot(x.pmra,x.pmdec):.0f} mas/yr RUWE {x.ruwe:.2f} Gaia DR4 {x.source_id}",'| TIC',t,(f"Tmag {m['T'][j]:.2f} sectors in TESS-SPOC lists: "+' '.join(k[1:] for k in z.files if t in z[k])) if ok else 'not in the TESS lane list (nearest %.0f arcsec)'%d[j])
