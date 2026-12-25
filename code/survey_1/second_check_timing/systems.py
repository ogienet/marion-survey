# The ephemerides as given (strictly regular), and star sizes.  P days, T0 BTJD, D hours, depth ppm.
OUT = '/home/claude/skeptic/ttv/'
SYS = {
    1: dict(tic=42515308, name='TIC 42515308', R=0.263, M=0.235, secs=(12, 38, 65, 99, 100, 101, 102, 103),
            pl=dict(b=(4.86847, 3498.9306, 1.32, 1917.), c=(6.519824, 3501.7553, 1.41, 2959.))),
    2: dict(tic=401854047, name='TIC 401854047', R=0.262, M=0.234, secs=(8, 9, 35, 36, 62, 63, 89, 90, 111),
            pl=dict(b=(2.030822, 2788.3409, 0.97, 2348.), c=(4.117295, 2811.0213, 1.12, 2622.))),
    3: dict(tic=118391363, name='TIC 118391363', R=0.3235, M=0.3037, secs=(18, 42, 43, 44, 58, 70, 71, 85),
            pl=dict(b=(12.250868, 2781.1074, 1.92, 1783.), c=(25.938344, 2665.2478, 2.05, 1994.))),
    4: dict(tic=None, csv='synthetic_1.csv', name='synthetic 1', R=0.263, M=0.235, secs=None,
            pl=dict(b=(4.86847, 1631.61, 1.32, 1917.), c=(6.519824, 1633.20, 1.41, 2959.))),
    5: dict(tic=None, csv='synthetic_2.csv', name='synthetic 2', R=0.263, M=0.235, secs=None,
            pl=dict(b=(4.86847, 1630.52, 1.32, 1917.), c=(6.519824, 1635.77, 1.41, 2959.))),
}
