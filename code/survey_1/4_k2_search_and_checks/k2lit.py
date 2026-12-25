# every period that a published K2 table gives for an EPIC star -> one list (epic, P, T0, depth, rp, disp, src)
import re,os,glob,io,numpy as np,pandas as pd
D='/home/claude/marion/k2/lit/'
def tables(f):
    """VizieR tab-separated file -> {table name: DataFrame of strings}"""
    out={}; name=None; hdr=None; rows=[]; st=0
    def flush():
        nonlocal rows,hdr
        if name and hdr is not None and rows: out[name]=pd.DataFrame(rows,columns=hdr)
        rows=[]; hdr=None
    for l in open(f,encoding='utf-8',errors='replace'):
        l=l.rstrip('\n')
        if l.startswith('#Table'): flush(); name=l.split('\t')[1].rstrip(':') if '\t' in l else l[7:]; st=0; continue
        if l.startswith('#'): continue
        if not l.strip(): continue
        v=l.split('\t')
        if st==0: hdr=v; st=1; continue
        if st==1: st=2; continue
        if st==2:
            st=3
            if set(l)<=set('- \t'): continue
        rows.append((v+['']*len(hdr))[:len(hdr)])
    flush(); return out
if __name__=='__main__':
    for f in sorted(glob.glob(D+'J_*.tsv')):
        if os.path.getsize(f)<2000: continue
        if 'J_AJ_159_154' in f or 'J_AJ_162_259' in f:
            t={}; b=io.StringIO(); n=0      # only the first table (candidates) of the two very large files
            with open(f,encoding='utf-8',errors='replace') as h:
                k=0
                for l in h:
                    k+=l.startswith('#Table')
                    if k>1: break
                    b.write(l)
            g=D+'part_'+os.path.basename(f); open(g,'w').write(b.getvalue()); t=tables(g)
        else: t=tables(f)
        for k,v in t.items(): print('##',k,len(v),'|',' '.join(v.columns)[:330]); print('   ',' ; '.join(map(str,v.iloc[0].tolist()))[:330])
