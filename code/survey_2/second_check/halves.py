import prf2,io,contextlib,sys
for no in [int(x) for x in sys.argv[1:]]:
    for part in ('first','second','even','odd'):
        f=io.StringIO()
        with contextlib.redirect_stdout(f): prf2.go(no,part=part,nn=300,save=False)
        L=f.getvalue().splitlines(); print(f"#{no} {part}: {L[0].split('listed star alone:')[1].strip()} | {[l for l in L if 'free place' in l][0].strip()[:220]}",flush=True)
