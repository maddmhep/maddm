"""Shared selection for propagated charged cosmic ray tables."""
from pathlib import Path
import math
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]
SPECIES = ('pbar', 'dbar', 'positron')
SCHEMES = ('QUAINT', 'BIG', 'SLIM')
SETS = ('MIN', 'MED', 'MAX')
BENCHMARKS = tuple(scheme+'-'+setup for scheme in SCHEMES for setup in SETS)
# Local DM density [GeV/cm^3] of the CosmiXs/PPPC propagated tables and of the
# precomputed AMS-02 antiproton limits; they are rescaled as (rhoDM/TABLE_RHO_GEVCM3)^2.
TABLE_RHO_GEVCM3 = 0.4


PROFILE_NAMES = ('SHM', 'SHM_beta', 'SHM_wLMC', 'Lisanti')
# RAPIDD calc_halo inputs, with beta=1 making SHM_beta the smooth-cutoff choice.
PROFILE_INPUTS = (
    ('halo_beta', 1., 'SHM_beta: smooth-cutoff parameter in [0, 1]'),
    ('halo_lisanti_k', 1.5, 'Lisanti: dimensionless tail-shape parameter'),
    ('halo_lmc_fraction', .006, 'SHM_wLMC: local LMC density fraction in [0, 1]'),
    ('halo_lmc_vb', 570., 'SHM_wLMC: Galactic bulk speed [km/s]'),
    ('halo_lmc_sigb', 100., 'SHM_wLMC: Maxwellian scale about the bulk [km/s]'),
    ('halo_lmc_vcut', 200., 'SHM_wLMC: cutoff about the bulk [km/s]'),
    ('halo_lmc_cosb', -.71, 'SHM_wLMC: cosine between the LMC bulk and the lab velocity (direct detection only)'),
)



def value(card, name, default):
    try: return card[name]
    except KeyError: return default


def selection(card):
    profile = str(value(card, 'cr_halo_profile', 'NFW'))
    scheme = str(value(card, 'cr_propagation_scheme', 'QUAINT')).upper()
    setup = str(value(card, 'cr_propagation_set', 'MED')).upper()
    profiles = {p.lower(): p for p in ('NFW', 'Einasto', 'Burkert')}
    if profile.lower() not in profiles or scheme not in SCHEMES + ('USER',) or setup not in SETS:
        raise ValueError('Require cr_halo_profile=NFW/Einasto/Burkert, cr_propagation_scheme=QUAINT/BIG/SLIM/USER, cr_propagation_set=MIN/MED/MAX')
    return dict(halo=profiles[profile.lower()], scheme=scheme, setup=setup,
                propagation='USER' if scheme == 'USER' else scheme+'-'+setup)


def table_path(species, card):
    if species not in SPECIES: raise ValueError('Unknown propagated species')
    s = selection(card)
    if s['scheme'] == 'USER':
        raise ValueError('USER propagation requires indirect=flux_earth; CosmiXsPPPC tables require QUAINT, BIG or SLIM')
    path = ROOT/'ExpData/CR_flux'/(species+'_flux_'+s['scheme']+'_'+s['setup']+'_'+s['halo']+'.dat.gz')
    if not path.is_file():
        hint = (' Run `install cosmixs_flux` at the main MadDM prompt.'
                if species in ('pbar', 'dbar') else '')
        raise ValueError('Missing propagated table: ' + str(path) + '.' + hint)
    return path


def secondary_path(card, species='pbar', required=True, *, user_scheme=None):
    """Resolve each species' own secondary table for the selected scheme.

    The antiproton override accepts auto, a scheme name, or a file path;
    it does not change the propagation scheme of the DM signal or Dbar.
    """
    if species not in SPECIES: raise ValueError('Unknown propagated species')
    s = selection(card)
    override = str(value(card, 'pbar_secondary_file', 'auto')).strip() if species == 'pbar' else 'auto'
    if override.lower() == 'auto' or override.upper() in SCHEMES:
        scheme = s['scheme'] if override.lower() == 'auto' else override.upper()
        if scheme == 'USER':
            if user_scheme not in SCHEMES:
                raise ValueError('Set secondary_scheme in the [USER] section of propagation_card.dat')
            scheme = user_scheme
        directory = ROOT/('ExpData/AMS02_'+species)
        path = directory/('secondary_'+scheme+'_IS.txt')
    else:
        path = Path(override).expanduser().resolve()
    if not path.is_file():
        if required: raise ValueError('Missing secondary spectrum: '+str(path))
        return None
    return path


def native_channel_limits(card):
    s = selection(card)
    defaults = [('pbar_phi_min',0.),('pbar_phi_max',2.),('pbar_pivot',10.),('pbar_rigidity_min',0.)]
    if not (s['halo']=='NFW' and s['propagation']=='QUAINT-MED'
            and str(value(card,'pbar_secondary_file','auto')).lower()=='auto'
            and all(float(value(card,k,v))==v for k,v in defaults)
            and float(value(card,'pbar_rigidity_max',-1.))<=0):
        return False
    try:
        manifest = json.loads((ROOT/'ExpData/AMS02_pbar_channel_limits.json').read_text())
        expected = manifest['calculation']['input_and_core_sha256']['ams02_pbar/data/secondary_QUAINT_IS.txt']
        actual = hashlib.sha256(secondary_path(card).read_bytes()).hexdigest()
    except (OSError, KeyError, ValueError, TypeError):
        return False
    return actual == expected


def local_density(card):
    """Local DM density rhoDM [GeV/cm^3], shared by direct detection and the
    Milky Way signals; dwarf J factors are independent inputs.

    Legacy pbar_rho_sun/gce_rho_sun/rho_sun card entries are accepted by
    MadDM for old cards but do not override this common normalization.
    """
    rho = float(value(card, 'rhoDM', .3))
    if not math.isfinite(rho) or rho <= 0:
        raise ValueError('Require positive finite rhoDM in GeV/cm^3')
    return rho
