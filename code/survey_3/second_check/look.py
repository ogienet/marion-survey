"""pictures for the lines that need a closer look: fold, single dips, loss image, with the usual pixels.py figure"""
import run_sig as rs
from run_sig import *
import pixels, pickle, io, contextlib
want=[int(x) for x in sys.argv[1:]]
for e in dict.fromkeys(int(LIST[LIST.no==n].epic.iloc[0]) for n in want):
    with contextlib.redirect_stdout(io.StringIO()): R=analyse_star(e,rand=100)
    for i,r in enumerate(R['res']):
        if r['no'] not in want: continue
        try:
            pixels.fitpix(r,R['own'],e); pixels.figure(R,i,f"{B}plots/sig{r['no']}_{e}.png"); print(r['no'],'drawn',flush=True)
        except Exception as ex: print(r['no'],'failed',type(ex).__name__,ex,flush=True)
