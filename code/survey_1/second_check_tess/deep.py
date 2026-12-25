import sys; from run import *
PA=json.load(open(B+'picks_all.json')); PK=json.load(open(B+'picks.json'))
for a in sys.argv[1].split(','):
    no=int(a); tic=str(int(LIST[LIST.no==no].tic.iloc[0]))
    try:
        o,_=analyse(no,secs=PA.get(tic,PK[tic]),tag='_deep'); save(o,'_deep'); show(o); os.system(sys.executable+' '+B+'code/compile.py >/dev/null 2>&1')
    except Exception as ex:
        import traceback; print('L',a,'ERROR',repr(ex)); traceback.print_exc()
    sys.stdout.flush()
