import sys; sys.path.insert(0,'code'); import gtap,time
Q="""SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE CONTAINS(POINT(ra,dec),CIRCLE(130.16,16.83,8.3))=1 AND parallax>1.6 AND parallax_over_error>5 AND phot_g_mean_mag<19.5 AND bp_rp>1.9 AND phot_g_mean_mag+5*LOG10(parallax)-10>9.3"""
t0=time.time(); r=gtap.run(Q,tmax=400); print(r,time.time()-t0,flush=True)
