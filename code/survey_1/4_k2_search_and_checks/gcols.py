import sys; sys.path.insert(0,'code'); import gtap
r=gtap.run("SELECT column_name FROM tap_schema.columns WHERE table_name='gaiadr4.gaia_source'",tmax=200); print(len(r),' '.join(r.column_name.astype(str)))
r=gtap.run("SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4%'",tmax=200); print(' '.join(r.table_name.astype(str)))
