# Gaia DR4 facts for a list of candidates: neighbours, binary flags, eclipsing binaries nearby
import sys; sys.path.insert(0,'/home/claude/marion/k2/code'); import gtap,pandas as pd,numpy as np
def cols(t): r=gtap.run(f"SELECT column_name FROM tap_schema.columns WHERE table_name='gaiadr4.{t}'",tmax=200); return [] if r is None else list(r.column_name)
def neighbours(ra,dec,rad=40.):
    q=f"SELECT source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,astrometric_excess_noise,phot_variable_flag,phot_variable_best_class,radial_velocity,radial_velocity_error,rv_nb_transits,fraction_double_lined,teff,logg,ref_epoch FROM gaiadr4.gaia_source WHERE CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{rad/3600:.6f}))=1"
    return gtap.run(q,tmax=300)
def ebs(ra,dec,rad=300.):
    q=f"SELECT e.*, g.ra, g.dec, g.phot_g_mean_mag FROM gaiadr4.vari_eclipsing_binary AS e JOIN gaiadr4.gaia_source AS g ON e.source_id=g.source_id WHERE CONTAINS(POINT(g.ra,g.dec),CIRCLE({ra},{dec},{rad/3600:.6f}))=1"
    return gtap.run(q,tmax=300)
def flags(ids):
    l=','.join(str(int(i)) for i in ids); out={}
    for t in('nss_two_body_orbit','nss_acceleration_astro','nss_non_linear_spectro','gaia_exoplanet_candidates','vari_planetary_transit','vari_eclipsing_binary','vari_flaring_star','vari_rotation_modulation','rvs_two_body_orbit','nss_multiplicity'):
        r=gtap.run(f"SELECT * FROM gaiadr4.{t} WHERE source_id IN ({l})",tmax=300); out[t]=r
    return out
if __name__=='__main__':
    for t in('vari_eclipsing_binary','nss_two_body_orbit','gaia_exoplanet_candidates','vari_planetary_transit','nss_multiplicity','gaia_source_environment'): print(t,' '.join(cols(t)))
