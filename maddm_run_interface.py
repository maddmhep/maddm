from __future__ import division
from __future__ import absolute_import
from __future__ import print_function
import collections
from contextlib import nullcontext
import glob
import math
import logging
from multiprocessing import process
import os
import re
import sys
import subprocess

from . import auxiliary as aux
from . import data_install, scan_parameters, direct_references
from .indirect import cr_config, indirect_compat, profile_stats
import stat
import tempfile
import shutil
import warnings
from copy import copy, deepcopy

from . import MGoutput
from madgraph import MadGraph5Error
try:
    # MadGraph7 moved the MG5_aMC top-level 'models' package to 'madgraph.models'
    import madgraph.models.check_param_card as check_param_card
except ImportError:
    from models import check_param_card

MG5MODE = True
import madgraph
import madgraph.madevent.sum_html as sum_html
import madgraph.various.misc as misc
import madgraph.interface.extended_cmd as cmd
import madgraph.various.banner as banner_mod
import madgraph.interface.common_run_interface as common_run
import madgraph.interface.madevent_interface as me5_interface
import madgraph.iolibs.files as files
param_card_mod = check_param_card

#import darkmatter as darkmatter

logger = logging.getLogger('madgraph.plugin.maddm')

# Diagram generation and card export must work without the numerical stack.
HAS_NUMPY = False
HAS_SCIPY = False
_NUMERICAL_LOADED = False


def load_numerical_dependencies():
    """Load numerical modules only after a calculation has requested them."""
    global np, interp1d, quad, brute, fmin, minimize_scalar, bisect, gammainc, stats
    global pbar_interface, dbar_interface, gce_interface, cr_earth, halo_model, fermi_profile, source_transport
    global PROFILES, jfactor_gc, HAS_NUMPY, HAS_SCIPY, _NUMERICAL_LOADED
    global line_experiments_regions_of_interest
    if _NUMERICAL_LOADED:
        return
    import numpy as np
    from scipy.interpolate import interp1d
    from scipy.integrate import quad
    from scipy.optimize import brute, fmin, minimize_scalar, bisect
    from scipy.special import gammainc
    from scipy import stats
    from .indirect import pbar_interface, dbar_interface, gce_interface, cr_earth, halo_model, fermi_profile, source_transport
    from .jfactor_gc import PROFILES, jfactor_gc
    line_experiments_regions_of_interest = _line_regions()
    HAS_NUMPY = HAS_SCIPY = _NUMERICAL_LOADED = True


class ModuleMissing(Exception): pass


INDIRECT_BOUNDS_OFF_WARNING = (
    'All continuum indirect-detection bounds/fit analyses are turned off '
    '(dwarfs, AMS-02 antiprotons and GCE). Continuing with sigmav and other enabled '
    'results; no bounds or GCE fit will be produced by these three analyses.')

pjoin = os.path.join

logger_tuto = logging.getLogger('tutorial_plugin')
#logger.setLevel(10) #level 20 = INFO

MDMDIR = os.path.dirname(os.path.realpath( __file__ ))

# MG5_aMC >= 3.8.0 added AskRun.get_cardcmd_for_reweight, which returns None for
# reweight modes provided by plugins (e.g. MadDM's 'reweight=indirect'), making
# ControlSwitch.get_cardcmd crash with "'NoneType' object is not iterable".
# Wrap it so that it always returns a list (no extra commands, as in MG5 <= 3.6).
if hasattr(me5_interface.AskRun, 'get_cardcmd_for_reweight'):
    _mg5_get_cardcmd_for_reweight = me5_interface.AskRun.get_cardcmd_for_reweight
    def _get_cardcmd_for_reweight(self, value):
        return _mg5_get_cardcmd_for_reweight(self, value) or []
    me5_interface.AskRun.get_cardcmd_for_reweight = _get_cardcmd_for_reweight

#Is there a better definition of infinity?
__infty__ = float('inf')
__mnestlog0__ = -1.0E90

# targets of the RAPIDD recoil spectra (maddm_card direct_nucleon_targets, direct_electron_targets)
DD_NUCLEON_TARGETS = ('xe', 'ge', 'ar', 'f')
DD_ELECTRON_TARGETS = ('xe', 'ar', 'si')
# targets of the DM-electron references (rapidd.references: XENONnT (2026), DAMIC-M, DarkSide-50 and the fogs), always
# computed
DD_ELECTRON_REFERENCE_TARGETS = ('xe', 'si', 'ar')

# DM-electron scattering: sigma_e is compared with the published XENONnT (2026, S2-only), DAMIC-M and DarkSide-50
# upper limits (heavy mediator, F_DM = 1; ExpConstraints.DMe_max; DAMIC-M and DarkSide-50 below 40 MeV, where XENONnT
# has no limit) and, for each of them, with the limit rescaled to the model, lim_sigma_e_<E>_rescaled = sigma_e / R_DD_e_<E>,
#     R_DD_e_<E> = N_model,E / N_ref,E(sigma_lim,E),
# N_model: the rates of the model (all its DM-electron couplings, RAPIDD responses Catena2019 / QCDark2, halo of the
# card) in the signal window of E; N_ref/sigma: the reference-count tables of RAPIDD (rapidd.references
# XENONnT_2026_e, DAMICM2025, DarkSide50), built with the inputs of the collaboration (responses Essig2017 / QCDark1 /
# Catena2019, SHM of arXiv:2105.00599, efficiency or window; the XENONnT ER signal efficiency is set to 1, not yet
# reported). The neutrino fogs of arXiv:2312.04303 give R_fog_e_<T> = N_model,T / N_ref,T(sigma_fog,T) (coarse
# references Fog_e_Carew2023_<T>). sigma_e is also compared with the XENON10 S2-only data
# (arXiv:1703.00910: p-value of the most constraining S2 bin and the equivalent upper limit on sigma_e) and the XENON1T
# S2-only data (arXiv:1907.11485: p-value in the region of interest of the DM mass, with the published background),
# with R_DD_e_XENON10 = max_bins s/mu_up and R_DD_e_XENON1T = s/s_up. XENON10 and XENON1T are computed from the recoil
# spectrum of the model (any operator).
__dme_use_xenon10_pvalue__ = True
__dme_use_xenon1t_pvalue__ = True
__dme_xenon10_cl__ = 0.9  # confidence level of the XENON10 limit (excluded if p-value < 1 - CL)
__dme_xenon1t_cl__ = 0.9  # confidence level of the XENON1T test (excluded if p-value < 1 - CL), as arXiv:1907.11485

# DM-nucleon direct detection: the report shows the cross sections of the model as defined by its couplings,
# sigmaN_<SI_p|SI_n|SD_p|SD_n> (always all four), and for each experiment E the published 90% CL limit rescaled to
# the model, lim_sigmaN_<X>_resc_<E> = sigma_X / R_E, with one ratio of expected event numbers per experiment
#     R_E = N_model,E / N_ref,E(sigma_lim,E) = N_model,E / (sigma_lim,E N_ref,E/sigma)
# (expected signal of the full model over the signal of the reference model of the published limit at the limit).
# N_model: RAPIDD chiral EFT, SI + SD, protons and neutrons, interference and two-body currents included, with the
# halo of the card, integrated with the efficiency of E (rapidd.chiral_eft.model_counts); N_ref/sigma: the
# reference-count tables of RAPIDD (rapidd.references.reference_table), built with the inputs of the collaboration
# (reference signal model, responses, halo, efficiency; rapidd.calc_dRdE.nucleon_counts_mdm). The model is excluded
# by E iff R_E > 1, the same verdict for every X. The comparison is exact when the recoil spectrum of the model has
# the shape of the reference one.
#  - LZ 2024 (xenon, LZ NR efficiency): R from the limit whose reference model is closest to the signal of the model
#    (SI if the SI signal dominates, else SD_p or SD_n), recorded in DD_LZ_limit; fallback to another limit when it has
#    no value at the DM mass. Reference models: Helm (SI) and HMS central (SD), SHM of arXiv:2105.00599.
#  - PICO-60 (19F, step efficiency at the 3.29 keV threshold, an approximation): SD_p limit. Reference model: the
#    one-body Sigma' + Sigma'' responses of Fitzpatrick et al. (arXiv:1203.3542), the PICO-60 signal model, 1.31 times
#    the HMS rate on 19F, with the PICO-60 halo (v0 = 220, vesc = 544, vEarth = 232 km/s).
#  - XENONnT (2025) (arXiv:2409.17868) and XENONnT (2026) (S2-only, arXiv:2601.11296): xenon, the NR efficiencies of
#    the data releases in [0.5, 5] keV, SI (Helm) and SD_n limits (no SD_p limit: an SD_p-dominated model uses SD_n),
#    reference models Klos et al. 2013 (2025) and HMS central (2026) for SD_n, SHM of arXiv:2105.00599. The limits
#    are published for 3 - 12 GeV (2025) and 3 - 8 GeV (2026): no extrapolation in mass, no limit outside.
#  - XLZD projection (xlzd_limits = 200ty or 1000ty): the LZ 2024 inputs (the XLZD efficiency is not published); a
#    projected sensitivity, never in the MultiNest likelihood.
#  - xenon neutrino fog (arXiv:2109.03116): R_fog_Xe = N_model^fog / N_ref,X^fog(sigma_fog,X), X the reference model
#    of R_DD_LZ, with the reference Fog_Xe_OHare2021 (LZ signal models, the NeutrinoFog halo, efficiency 1 on
#    [1e-4, 200] keV: a coarse reference).
# Special values: R_E = -1 and rescaled limits -1 when no limit is available (mass outside the limit table, no
# reference table or signal, no DM-quark process); R_E = 0 (model without signal in E: ALLOWED) and rescaled limits
# -2 (no sensitivity); a zero cross section sigma_X = 0 has an undefined rescaled limit (-2).
# The limits and the fog are rescaled by 0.3/rhoDM and N_model is computed at rho = 0.3 GeV/cm^3, so rhoDM cancels.
# The thermal fraction xsi acts on the model side only (Thermal verdict xsi R_E, Thermal column xsi sigma_X).
# Scan output (and MultiNest default observables): sigmaN_<X>, R_DD_<E> with the code of the limit of R
# (DD_<E>_limit_code, PICO-60 always SD_p), DD_LZ_SI_fraction (fraction of the LZ signal of the model from its
# SI couplings), R_fog_Xe, the published limits lim_sigmaN_<X>_<E> (those of E) and the fog SigmaN_fog_<SI|SD_p|SD_n>;
# the rescaled limits are sigma_X / R_E.
DD_MODEL_KEYS = ('SI_p', 'SI_n', 'SD_p', 'SD_n')
# published limit of each cross section of the model (the SI limits are on the isoscalar cross section)
DD_MODEL_LIMIT = {'SI_p': 'SI', 'SI_n': 'SI', 'SD_p': 'SD_p', 'SD_n': 'SD_n'}
# experiment key -> (name, target); XLZD uses the LZ inputs with its own limits
DD_EXPERIMENTS = collections.OrderedDict((('LZ', ('LZ 2024', 'Xe')), ('PICO', ('PICO-60', 'F')),
                                          ('XENONnT_2025', ('XENONnT (2025)', 'Xe')),
                                          ('XENONnT_2026', ('XENONnT (2026)', 'Xe')),
                                          ('XLZD', ('XLZD', 'Xe'))))
# RAPIDD reference (rapidd.references) of each experiment and of the xenon fog ('fog')
DD_REFERENCES = collections.OrderedDict((('LZ', 'LZ2024'), ('PICO', 'PICO60'), ('XENONnT_2025', 'XENONnT_2025'),
                                         ('XENONnT_2026', 'XENONnT_2026'), ('fog', 'Fog_Xe_OHare2021')))
# experiments shown on screen only when the DM mass is inside the range of their limits (always in MadDM_results.txt)
DD_SCREEN_IN_RANGE_ONLY = ('XENONnT_2025', 'XENONnT_2026')
# numeric code of the limit of R in the scan output (DD_<E>_limit_code): -1 none
DD_LIMIT_CODES = {'SI': 1, 'SD_n': 2, 'SD_p': 3}
# explanations of the scan columns, written below the numbered header of the scan file
SCAN_COLUMN_NOTES = (
    ('R_DD_', 'R_DD_<experiment>: expected signal of the model / signal of the reference model of the published '
              'limit at its 90% CL value, N_model/N_ref(sigma_lim) (excluded if > 1; -1 no limit, 0 no signal); '
              'R_DD_PICO always uses the PICO-60 SD_p limit, whose reference model is the one-body NREFT rate of '
              'Fitzpatrick et al. used by PICO-60; R_DD_XENONnT_2025, R_DD_XENONnT_2026 use the SI or SD_n limit '
              '(no SD_p limit published), defined only at 3 - 12 GeV and 3 - 8 GeV (no extrapolation), with the '
              'integrated NR efficiency in [0.5, 5] keV instead of the binned likelihood of the analyses'),
    ('DD_', 'DD_<experiment>_limit_code: published limit used for R_DD_<experiment>: 1 SI, 2 SD_n, 3 SD_p, -1 none'),
    ('DD_LZ_SI_fraction', 'DD_LZ_SI_fraction: fraction of the expected LZ signal of the model from its SI couplings, '
                          'N_SI / (N_SI + N_SD) (-1 no signal)'),
    ('R_fog_Xe', 'R_fog_Xe: signal of the model / signal at the xenon neutrino fog of the reference model of '
                 'R_DD_LZ, N_model/N_ref(sigma_fog) (below the fog if < 1; a reference, not a limit; -1 unavailable)'),
    ('lim_sigmaN_', 'lim_sigmaN_<X>_<experiment>: published 90% CL limit [cm^2] on the reference cross section of '
                    'sigmaN_<X> (SI for SI_p and SI_n) at rhoDM (-1 none; only the limits published by the experiment); the '
                    'limit on sigmaN_<X> rescaled to the model is sigmaN_<X> / R_DD_<experiment>'),
    ('SigmaN_fog_', 'SigmaN_fog_<X>: xenon neutrino fog [cm^2] of the reference model X at rhoDM (-1 unavailable)'),
    ('R_DD_e_', 'R_DD_e_<experiment>: expected signal of the model / signal of the reference model of the '
                'collaboration at the published limit, N_model/N_ref(sigma_lim) (XENONnT_2026, DAMICM, DS50; excluded if '
                '> 1; -1 no limit or no model rate, 0 no signal); XENON10: max over the S2 bins of s/mu_up, XENON1T: '
                's/s_up (90% CL upper limits of the S2-only data)'),
    ('Sigma_e_fog_', 'Sigma_e_fog_<target>: DM-electron neutrino fog [cm^2] of the target (Xe, Si, Ar; heavy mediator, '
                     'arXiv:2312.04303) at rhoDM (-1 unavailable)'),
    ('R_fog_e_', 'R_fog_e_<target>: signal of the model / signal at the DM-electron neutrino fog of the target, '
                 'N_model/N_ref(sigma_fog) (below the fog if < 1; a reference, not a limit; -1 unavailable)'),
    ('lim_sigma_e_', 'lim_sigma_e_<experiment>: published 90% CL upper limit on sigma_e (-1 outside the mass range); '
                     '_rescaled: rescaled to the model, sigma_e / R_DD_e_<experiment> (-1 no limit, -2 no signal of '
                     'the model in the window of the experiment); XENON10, XENON1T: equivalent upper limits from the '
                     'recoil spectrum of the model and the S2-only data'))


def dd_signal_ratio(counts, limit, sigma):
    """R = N_model / (sigma N_ref/sigma) of one limit from the counts of a reference ({'model': N_model,
    'ref_per_sigma': {limit: N_ref/sigma}}); -1 if sigma <= 0, the limit is missing, the reference counts are <= 0 or
    not finite, or the model counts are not finite or negative; 0 for a model without signal"""
    if not counts or sigma is None or not sigma > 0:
        return -1.
    ref, model = counts.get('ref_per_sigma', {}).get(limit), counts.get('model')
    if ref is None or not math.isfinite(ref) or not ref > 0 or model is None or not math.isfinite(model) or model < 0:
        return -1.
    if model == 0:
        return 0.
    return model / (sigma * ref)


def dd_ratio(counts, published):
    """(R, limit) of one experiment: R = dd_signal_ratio of the first limit of counts['limits'] (ordered by
    preference) with R >= 0 at the published limit (published = {limit: sigma_lim}); (-1, '') otherwise or without
    counts"""
    if not counts:
        return -1., ''
    for limit in counts.get('limits', ()):
        R = dd_signal_ratio(counts, limit, published.get(limit, -1.))
        if R >= 0:
            return R, limit
    return -1., ''


def dd_fog_ratio(fog_counts, limit, sigma_fog):
    """R_fog = N_model^fog / N_ref,limit^fog(sigma_fog): the signal of the model over the signal at the neutrino fog
    of the reference model limit; -1 if unavailable"""
    if not limit:
        return -1.
    return dd_signal_ratio(fog_counts, limit, sigma_fog)


def dd_measurement_ratios(inputs, measured):
    """R_DD_meas_<X> = N_model^LZ / N_ref,X^LZ(sigma_meas,X) for X = SI, SD_p, SD_n (measured = {X: sigma_meas}) of
    the gaussian DM-nucleon likelihood; -1 if unavailable"""
    lz = (inputs or {}).get('LZ')
    return dict(('R_DD_meas_' + X, dd_signal_ratio(lz, X, measured.get(X, -1.))) for X in ('SI', 'SD_p', 'SD_n'))


def dd_model_columns(xsi):
    """(labels, factors) of the model columns of the direct detection reports: Model (Thermal) = xsi * Model (All DM)
    only for a thermal relic below the Planck value (0 < xsi < 1), else Model (All DM) alone"""
    if xsi is not None and 0 < xsi < 1:
        return ['Model (Thermal)', 'Model (All DM)'], [xsi, 1.]
    return ['Model (All DM)'], [1.]


def dd_scaled(value, factor):
    """signal-side quantity of the model (cross section, R_DD, R_fog) times factor (xsi); 0 and the negative codes
    (-1, -2) unchanged"""
    return value * factor if value is not None and value > 0 else value


def dd_rescaled_limit(sigma, R):
    """limit on the cross section sigma of the model rescaled with R: sigma / R; -1 no limit (R < 0) or no
    prediction (sigma < 0); -2 no sensitivity (R = 0) or zero cross section"""
    if R < 0 or sigma < 0:
        return -1.
    if R == 0 or sigma == 0:
        return -2.
    return sigma / R


def dd_rescaled_results(inputs, published, sigmas):
    """R_DD_<E>, DD_<E>_limit (and its code), the published limits lim_sigmaN_<X>_<E> and the rescaled limits
    lim_sigmaN_<X>_resc_<E> of the experiments of published ({E: {limit: published limit}}) from the counts of the
    references (inputs = {E: counts of rapidd.calc_dRdE.nucleon_counts_mdm}, None without DM-quark process; XLZD
    uses the LZ counts) and the cross sections of the model sigmas ({X: sigma_X})"""
    out = {}
    for exp, lims in published.items():
        counts = (inputs or {}).get('LZ' if exp == 'XLZD' else exp)
        R, limit = dd_ratio(counts, lims)
        out['R_DD_' + exp] = R
        out['DD_%s_limit' % exp] = limit
        out['DD_%s_limit_code' % exp] = DD_LIMIT_CODES.get(limit, -1)
        for X in DD_MODEL_KEYS:
            value = lims.get(DD_MODEL_LIMIT[X], -1.)
            out['lim_sigmaN_%s_%s' % (X, exp)] = value if value is not None and value > 0 else -1.
            out['lim_sigmaN_%s_resc_%s' % (X, exp)] = dd_rescaled_limit(sigmas.get(X, -1.), R)
    return out


# DM-electron experiments with a published limit: suffix of lim_sigma_e_<suffix> -> (experiment of DMe_max, RAPIDD
# reference, target of the model rate); the experiment name is also the name of the rows of the reports
DME_EXPERIMENTS = collections.OrderedDict((('XENONnT_2026', ('XENONnT_2026', 'XENONnT_2026_e', 'Xe')),
                                           ('DAMICM', ('DAMIC-M', 'DAMICM2025', 'Si')),
                                           ('DS50', ('DarkSide-50', 'DarkSide50', 'Ar'))))
# footnote (*) of the DM-electron limits rescaled to the model in the reports
DME_RESCALED_NOTE = ('rescaled to the model: sigma_e/R_DD_e, R_DD_e = N_model/N_ref(sigma_lim); N_model from the rates '
                     'of the model with the halo of the card, N_ref from the inputs of the collaboration (responses, '
                     'halo, efficiency)')
# DM-electron neutrino fogs: target -> RAPIDD reference
DME_FOG_REFERENCES = collections.OrderedDict((('Xe', 'Fog_e_Carew2023_Xe'), ('Si', 'Fog_e_Carew2023_Si'),
                                              ('Ar', 'Fog_e_Carew2023_Ar')))


def dme_rescaled_results(counts, published, sigma_e):
    """R_DD_e_<E> = N_model / N_ref(published limit) and lim_sigma_e_<E>_rescaled = sigma_e / R of the experiments of
    DME_EXPERIMENTS from their counts ({E: {'model', 'ref_per_sigma': {'e': ...}, 'limits': ('e',)} or None}) and the
    published limits ({E: sigma_lim})"""
    out = {}
    for exp in DME_EXPERIMENTS:
        R, _ = dd_ratio((counts or {}).get(exp), {'e': published.get(exp, -1.)})
        out['R_DD_e_' + exp] = R
        out['lim_sigma_e_%s_rescaled' % exp] = dd_rescaled_limit(sigma_e if sigma_e is not None else -1., R)
    return out


def dd_s2_ratios(results):
    """R_DD_e_XENON10 = max over the S2 bins of s/mu_up (mu_up: 90% CL upper limit for the observed counts) and
    R_DD_e_XENON1T = s/s_up (s_up: 90% CL upper limit on the signal with the published background) from the S2
    signals of the results; -1 when unavailable. sigma_e / R is the equivalent upper limit on sigma_e."""
    out = {'R_DD_e_XENON10': -1., 'R_DD_e_XENON1T': -1.}
    if 'Xenon10_signal' not in results and 'Xenon1T_signal' not in results:
        return out
    from rapidd.stats import poisson_upper_limit, poisson_upper_limit_signal
    if 'Xenon10_signal' in results:
        sig = np.asarray(results['Xenon10_signal'], dtype=float)
        mu_up = poisson_upper_limit(np.asarray(results['Xenon10_obs']), __dme_xenon10_cl__)
        out['R_DD_e_XENON10'] = float(np.max(sig / mu_up)) if sig.size else -1.
    if 'Xenon1T_signal' in results and results.get('Xenon1T_obs', -1) != -1:
        s_up = poisson_upper_limit_signal(results['Xenon1T_obs'], results['Xenon1T_bkg'], __dme_xenon1t_cl__)
        out['R_DD_e_XENON1T'] = float(results['Xenon1T_signal'] / s_up) if s_up > 0 else -1.
    return out


class DDMediatorCheck:
    """Validity of the heavy-mediator (contact) approximation of the direct detection results.

    MadDM projects the full model on contact operators with all the external particles at rest (q = 0): a
    t-channel mediator of mass M gives alpha = g g'/M^2 instead of g g'/(M^2 + q^2), so the rates and the cross
    sections compared with the (heavy-mediator) limits are overestimated by (1 + q^2/M^2)^2. The particles exchanged
    in the DD diagrams are found at generation time (maddm_interface.dd_exchanged_particles, proc_characteristics
    dd_<t|su>_<nucleon|electron>_<mediators|fermions>); their masses are read from the param_card at each point.
    Light-mediator rates are not implemented: this class only produces warnings and a flag (bit mask):
      1  a t-channel mediator is lighter than T_CHANNEL_FACTOR q_ref (or massless: results invalid);
      2  several t-channel mediators: not combined, the user must check that all of them are >> q;
      4  an s/u-channel mediator (DM-fermion-mediator vertex) is nearly degenerate with DM + fermion (resonance),
         where the contact treatment at the quark (hadronic scale) or electron (atomic scale) level breaks down.
    s/u-channel mediators do not depend on q (propagator 1/(s - M^2), s ~ (m_chi + m_f)^2): no q warning for them.
    Constants are class attributes (the unit tests exec the class alone).
    """
    T_CHANNEL_FACTOR = 5.            # warn if M < 5 q_ref: rate overestimate (1 + 1/25)^2 ~ 8%
    E_REF_NUCLEUS_GEV = 1.e-5        # typical nuclear recoil energy (10 keV): q ~ sqrt(2 m_T E_R) ~ 50 MeV for Xe
    Q_ELECTRON_GEV = 10. * 7.2973525643e-3 * 0.51099895e-3   # 10 alpha m_e ~ 37 keV (inner shells, Umklapp)
    SU_DEGENERACY_QUARK_GEV = 1.     # hadronic scale: |M - m_chi - m_q| below it
    SU_DEGENERACY_ELECTRON_GEV = 1.e-3   # atomic scale: |M - m_chi - m_e| below it
    C_KMS = 299792.458
    AMU_GEV = 0.93149410372
    # nuclear targets (mean atomic mass, u): the direct_nucleon_targets and xenon (LZ and XENONnT limits)
    TARGET_MASS_AU = {'xe': 131.293, 'ge': 72.630, 'ar': 39.948, 'f': 18.998403}
    FERMION_MASS_GEV = {1: 4.67e-3, 2: 2.16e-3, 3: 0.0934, 4: 1.27, 5: 4.18, 6: 172.7, 11: 0.51099895e-3}
    MASSLESS = (21, 22)              # gauge bosons without a mass entry in the param_card
    FLAG_LIGHT, FLAG_SEVERAL, FLAG_SU_DEGENERATE = 1, 2, 4

    @classmethod
    def v_max(cls, card):
        """largest DM speed in the lab frame [c]: vescape + |v_Sun| (vMP + vSun_*) + vEarth_mod"""
        v_sun = math.sqrt(card['vSun_r']**2 + (card['vMP'] + card['vSun_phi'])**2 + card['vSun_theta']**2)
        return (card['vescape'] + v_sun + card['vEarth_mod']) / cls.C_KMS

    @classmethod
    def q_ref_nucleus(cls, mdm, v_max, targets=('xe',)):
        """typical momentum transfer [GeV] of DM-nucleus scattering: max over the targets T (and xenon) of
        min(2 mu_T v_max, sqrt(2 m_T E_REF_NUCLEUS_GEV))"""
        q = 0.
        for t in set(str(x).lower() for x in targets) | {'xe'}:
            if t not in cls.TARGET_MASS_AU:
                continue
            m_T = cls.TARGET_MASS_AU[t] * cls.AMU_GEV
            mu = mdm * m_T / (mdm + m_T)
            q = max(q, min(2. * mu * v_max, math.sqrt(2. * m_T * cls.E_REF_NUCLEUS_GEV)))
        return q

    @classmethod
    def q_ref_electron(cls, mdm, v_max):
        """typical momentum transfer [GeV] of DM-electron scattering: min(2 mdm v_max, 10 alpha m_e)"""
        return min(2. * mdm * v_max, cls.Q_ELECTRON_GEV)

    @classmethod
    def check(cls, kind, mdm, q_ref, t_channel, su_channel):
        """
        kind: 'nucleon' or 'electron'; t_channel: list of (name, mass [GeV]) of the t-channel mediators;
        su_channel: list of (name, mass [GeV], SM fermion mass [GeV]) of the s/u-channel mediators.
        Returns (flag, invalid, messages): invalid is True if a t-channel mediator is massless (the q = 0
        projection diverges: the DD results of this kind are set to -1).
        """
        target = 'DM-nucleon' if kind == 'nucleon' else 'DM-electron'
        flag, invalid, messages = 0, False, []
        light = []
        for name, mass in t_channel:
            if mass <= 0.:
                invalid = True
                light.append('%s is massless: the contact (q = 0) projection diverges and the %s results are set '
                             'to -1' % (name, target))
            elif mass < cls.T_CHANNEL_FACTOR * q_ref:
                light.append('%s (M = %.3g GeV) is lighter than %g q_ref (q_ref = %.3g GeV): the rates are '
                             'overestimated by about (1 + q_ref^2/M^2)^2 = %.3g'
                             % (name, mass, cls.T_CHANNEL_FACTOR, q_ref, (1. + (q_ref / mass)**2)**2))
        if light:
            flag |= cls.FLAG_LIGHT
        if len(t_channel) > 1:
            flag |= cls.FLAG_SEVERAL
            text = ('%s scattering has several t-channel mediators (%s): MadDM does not combine them and assumes '
                    'all of them much heavier than the momentum transfer (q_ref = %.3g GeV); check that the model '
                    'is consistent with the heavy-mediator approximation.'
                    % (target, ', '.join('%s M = %.3g GeV' % (n, m) for n, m in t_channel), q_ref))
            if light:
                text += ' Below the threshold: ' + '; '.join(light) + '.'
            messages.append(text)
        elif light:
            messages.append('%s scattering: the t-channel mediator %s.' % (target, light[0]))
        if light and not invalid:
            messages[-1] += (' MadDM uses the heavy-mediator (contact) approximation: its rates and the comparison '
                             'with the limits (all heavy-mediator) are unreliable; light mediators are not implemented.')
        threshold = cls.SU_DEGENERACY_QUARK_GEV if kind == 'nucleon' else cls.SU_DEGENERACY_ELECTRON_GEV
        for name, mass, m_f in su_channel:
            delta = mass - mdm - m_f
            if abs(delta) < threshold:
                flag |= cls.FLAG_SU_DEGENERATE
                messages.append('%s scattering: the s/u-channel mediator %s (M = %.4g GeV) is nearly degenerate with '
                                'DM + fermion (m_DM = %.4g GeV, M - m_DM - m_f = %.3g GeV, below %g GeV): close to '
                                'the resonance the contact treatment at the %s level breaks down and the %s results '
                                'are unreliable.' % (target, name, mass, mdm, delta, threshold,
                                                     'quark (hadronic scale)' if kind == 'nucleon' else
                                                     'electron (atomic scale)', target))
        return flag, invalid, messages


def rapidd_library_ready():
    """True if the RAPIDD library (git submodule vendor/RAPIDD_for_DM) is compiled."""
    import platform
    lib_name = {'Linux': 'libRAPIDD.so', 'Darwin': 'libRAPIDD.dylib',
                'Windows': 'RAPIDD.dll'}.get(platform.system())
    return bool(lib_name) and os.path.exists(pjoin(MDMDIR, 'vendor', 'RAPIDD_for_DM', 'lib', 'build', lib_name))


class ExpConstraints:

    # exposures of the XLZD projections (maddm_card xlzd_limits)
    XLZD_EXPOSURES = ('200ty', '1000ty')
    # DM-nucleon limits are extrapolated linearly in the DM mass above their tables up to this mass [GeV] (_dd_limit)
    DD_EXTRAPOLATION_MAX = 1.e15
    # limit keys without extrapolation: -1 outside their tables (XENONnT (2025) and (2026), low-threshold analyses
    # with no limit above 12 and 8 GeV)
    DD_NO_EXTRAPOLATION = ('si_xenonnt_2025', 'sd_neutron_xenonnt_2025', 'si_xenonnt_2026', 'sd_neutron_xenonnt_2026')
    # published DM-electron limits besides XENONnT (2026) (heavy mediator): (suffix of lim_sigma_e_<suffix>, key of the
    # limit file, experiment). They are the strongest limits below the XENONnT threshold (40 MeV): DAMIC-M up to
    # ~26 MeV, DarkSide-50 from ~26 to 40 MeV.
    DME_LIMITS = (('DAMICM', 'electron_damicm', 'DAMIC-M'),
                  ('DS50', 'electron_ds50', 'DarkSide-50'))
    # (published, rescaled to the model) suffixes of lim_sigma_e_<suffix> of the same limit: the rescaled ones are
    # sigma_e / R_DD_e_<E> (MADDMRunCmd, dme_rescaled_results)
    DME_RESCALED_PAIRS = (('XENONnT_2026', 'XENONnT_2026_rescaled'), ('DAMICM', 'DAMICM_rescaled'),
                          ('DS50', 'DS50_rescaled'))

    def __init__(self):

        self._settable = ['1.-1', '2.-2', '3.-3', '4.-4', '21.21', '5.-5', '6.-6', '11.-11', '13.-13', '15.-15', '24.-24', '23.23', '25.25']

        self._oh2_planck = 0.1200 # from 1807.06209 Tab. 2 (TT,TE,EE+lowE+lensing) quoted also in abstract
        self._oh2_planck_width = 0.0012

        # direct detection limits are shipped with RAPIDD
        rapidd_exp_dir = pjoin(MDMDIR, 'vendor', 'RAPIDD_for_DM', 'lib', 'experiments')
        self._dd_limit_file = {
            'si'        : pjoin(rapidd_exp_dir, 'lz2024', 'LZ2024_SI.dat'),
            'sd_proton' : pjoin(rapidd_exp_dir, 'PICO60', 'Pico60_sd_proton_2019.dat'),
            'sd_neutron': pjoin(rapidd_exp_dir, 'lz2024', 'LZ2024_SDn.dat'),
            # LZ 2024 SD-p (HEPData ins2841863): stronger than PICO-60 for 17 GeV < mDM < 1 TeV
            'sd_proton_lz': pjoin(rapidd_exp_dir, 'lz2024', 'LZ2024_SDp.dat'),
            # XENONnT (2025) (arXiv:2409.17868, 3 - 12 GeV) and XENONnT (2026) S2-only (arXiv:2601.11296, 3 - 8 GeV):
            # SI and SD-n, power-constrained limits of the papers (lib/experiments/XENONnT/README.md)
            'si_xenonnt_2025': pjoin(rapidd_exp_dir, 'XENONnT', 'XENONnT_2025_SI.dat'),
            'sd_neutron_xenonnt_2025': pjoin(rapidd_exp_dir, 'XENONnT', 'XENONnT_2025_SDn.dat'),
            'si_xenonnt_2026': pjoin(rapidd_exp_dir, 'XENONnT', 'XENONnT_2026_SI.dat'),
            'sd_neutron_xenonnt_2026': pjoin(rapidd_exp_dir, 'XENONnT', 'XENONnT_2026_SDn.dat'),
            # XENONnT (2026) S2-only (arXiv:2601.11296), DM-electron, heavy mediator
            'electron'  : pjoin(rapidd_exp_dir, 'XENONnT', 'XENONnT_2026_DMe_SI.dat'),
            # DAMIC-M 2025 (arXiv:2503.14617, silicon, QCDark, official release), 0.75 MeV - 1 GeV
            'electron_damicm': pjoin(rapidd_exp_dir, 'DAMIC-M', 'DAMIC-M_2025_DMe_heavy_QCDark.dat'),
            # DarkSide-50 2023 (arXiv:2207.11968, argon, digitized), 14 MeV - 1 GeV
            'electron_ds50': pjoin(rapidd_exp_dir, 'DarkSide50', 'DarkSide50_2023_DMe_heavy.dat')
        }
        # XLZD projections (maddm_card xlzd_limits): median 90% CL upper limits for 200 and 1000 tonne-years.
        # SI: XLZD Design Book (arXiv:2410.17137, Fig. 2); SD-p and SD-n: arXiv:2203.02309 (Fig. 7), 5 GeV - 1 TeV
        for exposure in self.XLZD_EXPOSURES:
            for key, name in (('si', 'SI'), ('sd_proton', 'SDp'), ('sd_neutron', 'SDn')):
                self._dd_limit_file['%s_xlzd_%s' % (key, exposure)] = pjoin(rapidd_exp_dir, 'XLZD', 'XLZD_%s_%s.dat' % (name, exposure))

        # local DM density [GeV/cm^3] assumed by each limit: the limits on the cross sections scale as 1/rho,
        # so they are rescaled by rho_limit/rhoDM (rhoDM of the maddm_card, set_rhoDM). All of them use
        # 0.3 GeV/cm^3: PICO-60 (arXiv:1902.04031, stated), XENONnT (2025) and (2026) (arXiv:2409.17868,
        # 2601.11296: wimprates with the conventions of arXiv:2105.00599), LZ 2024 (arXiv:2410.17036: standard halo model with the
        # conventions of arXiv:2105.00599, which LZ follows; the value is not repeated in the paper), DAMIC-M
        # (arXiv:2503.14617: arXiv:2105.00599) and DarkSide-50 (arXiv:2207.11968, stated).
        # The XLZD projections are taken at 0.3 GeV/cm^3 as well (standard halo model, not restated in the papers).
        self._dd_limit_rho = {'si': 0.3, 'sd_proton': 0.3, 'sd_neutron': 0.3, 'sd_proton_lz': 0.3, 'electron': 0.3}
        for key in self._dd_limit_file:
            self._dd_limit_rho.setdefault(key, 0.3)
        self._rhoDM = 0.3

        self._dd_limit_mdm = dict()
        self._dd_limit_sigma = dict()
        self._dd_extrapolated = set()  # limits already reported as extrapolated above their tables

        self._id_limit_file = {
            # cont final states
            '1.-1'  : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_dd.dat'), # same qqx
            '2.-2'  : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_uu.dat'), # same qqx
            '3.-3'  : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_ss.dat'), # same qqx
            '4.-4'  : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_cc.dat'),
            '5.-5'  : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_bb.dat'),
            '6.-6'  : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_tt.dat'),
            '11.-11': pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_ee.dat'),
            '13.-13': pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_mumu.dat'),
            '15.-15': pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_tautau.dat'),
            '12.-12': pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_nuenue.dat'),
            '14.-14': pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_numunumu.dat'),
            '16.-16': pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_nutaunutau.dat'),
            '21.21' : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_gg.dat'),
            '23.23' : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_ZZ.dat'),
            '24.-24': pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_WW.dat'),
            '25.25' : pjoin(MDMDIR, 'ExpData', 'MadDM_Fermi_Limit_hh.dat'),
            # line final states = <final state>_<experiment label><year>R<roi>
            '22.22_hess2013R1'  : pjoin(MDMDIR,'ExpData', 'hess_I_2013_einasto.dat'),
            '22.22_hess2016R1'  : pjoin(MDMDIR,'ExpData', 'hess_2016_einasto.dat'),
            '22.22_hess2018R1'  : pjoin(MDMDIR,'ExpData', 'HESS_2018_lines_R1_Einasto.dat'), # <sigma v> limits
            '22.22_fermi2015R3' : pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R3_NFWcontracted.dat'), # <sigma v> limits
            '22.22_fermi2015R16': pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R16_Einasto.dat'), # <sigma v> limits
            '22.22_fermi2015R41': pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R41_NFW.dat'), # <sigma v> limits
            '22.22_fermi2015R90': pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R90_Isothermal.dat')} # <sigma v> limits

        self._id_limit_file_flux = {
            # line final states
            '22.22_hess2018R1'    : pjoin(MDMDIR,'ExpData', 'HESS_2018_lines_R1_Einasto.dat'), # Flux limits
            '22.22_fermi2015R3'   : pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R3_NFWcontracted.dat'), # Flux limits
            '22.22_fermi2015R16'  : pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R16_Einasto.dat'), # Flux limits
            '22.22_fermi2015R41'  : pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R41_NFW.dat'), # Flux limits
            '22.22_fermi2015R90'  : pjoin(MDMDIR,'ExpData', 'Fermi_2015_lines_R90_Isothermal.dat') # Flux limits
        }
        
        self._id_limit_vel = {
            # cont velocity
            '1.-1':2.0E-5,
            '2.-2':2.0E-5,
            '3.-3':2.0E-5,
            '4.-4':2.0E-5,
            '21.21':2.0E-5,
            '5.-5':2.0E-5,
            '6.-6':2.0E-5,
            '11.-11':2.0E-5,
            '13.-13':2.0E-5,
            '15.-15':2.0E-5,
            '12.-12':2.0E-5,
            '14.-14':2.0E-5,
            '16.-16':2.0E-5,
            '24.-24':2.0E-5,
            '23.23':2.0E-5,
            '25.25':2.0E-5,
            # line velocity
            '22.22_hess2013'    : 1e-3,
            '22.22_hess2016'    : 1e-3,
            '22.22_hess2018R1'  : 1e-3,
            '22.22_fermi2015R3' : 1e-3,
            '22.22_fermi2015R16': 1e-3,
            '22.22_fermi2015R41': 1e-3,
            '22.22_fermi2015R90': 1e-3
        }

        self._id_limit_mdm = dict()
        self._id_limit_sigv = dict()
        self._id_limit_flux = dict()

        #In case there is a measurement of the cross seciton
        self._sigma_SI = -1.0
        self._sigma_SI_width = -1.0
        self._sigma_SDp = -1.0
        self._sigma_SDn = -1.0
        self._sigma_SDp_width = -1.0
        self._sigma_SDn_width = -1.0

        self._sigma_ID = dict()
        self._sigma_ID_width = dict()
        for item in self._id_limit_file.keys():
            self._sigma_ID[item] = -1.0
            self._sigma_ID_width[item] = -1.0

        if HAS_NUMPY:
            self.load_constraints()


        logger.info('Loaded experimental constraints. To change, use the set command')
        logger.info('Omega h^2 = %.4e +- %.4e' %(self._oh2_planck, self._oh2_planck_width))
        if HAS_NUMPY:
            logger.info('Spin Independent cross section: %s' % self._dd_limit_file['si'])
            logger.info('Spin Dependent cross section (p): %s' % self._dd_limit_file['sd_proton'])
            logger.info('Spin Dependent cross section (n): %s' % self._dd_limit_file['sd_neutron'])
            logger.info('Spin Dependent cross section (p, LZ): %s' % self._dd_limit_file['sd_proton_lz'])
            for year in ('2025', '2026'):
                logger.info('XENONnT (%s) SI and SD (n): %s, %s' % (year, self._dd_limit_file['si_xenonnt_' + year],
                                                                   os.path.basename(self._dd_limit_file['sd_neutron_xenonnt_' + year])))
            logger.info('XLZD projections (xlzd_limits): %s' % pjoin(os.path.dirname(self._dd_limit_file['si_xlzd_200ty']), 'XLZD_*.dat'))
            logger.info('DM-electron cross section (XENONnT (2026)): %s' % self._dd_limit_file['electron'])
            for _, key, experiment in self.DME_LIMITS:
                logger.info('DM-electron cross section (%s): %s' % (experiment, self._dd_limit_file[key]))
        else:
            logger.info('Spin (in)dependent not available due to the missing python module: numpy')
#        for chan in self._allowed_final_states:
#            logger.info('Indirect Detection cross section for final state %s at velocity %.2e: %s'\
#                        % (chan, self._id_limit_vel[chan] ,self._id_limit_file[chan]))

    def safe_load_file(self, filename, variables, key, unpack = True, usecols = None, comments = '#'):
        try:
            temp = np.loadtxt(filename, unpack = unpack, usecols = usecols, comments = comments)
            for i, var in enumerate(variables):
                selfvar = getattr(self, var)
                selfvar[key] = temp[i]
        except Exception: # generic error from reading
            logger.warning("Can't read file '%s': missing or corrupted file." % filename)

    def load_constraints(self):
        #Load in direct detection constraints
        self._dd_extrapolated = set()
        for spin_type, limit_file in (self._dd_limit_file).items():
            self.safe_load_file(filename = limit_file, variables = ['_dd_limit_mdm', '_dd_limit_sigma'], key = spin_type)
                                                                                                            
        for channel, limit_file in (self._id_limit_file).items():
            self.safe_load_file(filename = limit_file, variables = ['_id_limit_mdm', '_id_limit_sigv'], key = channel, usecols = (0,1))

        for channel, limit_file in (self._id_limit_file_flux).items():
            self.safe_load_file(filename = limit_file, variables = ['_id_limit_mdm', '_id_limit_flux'], key = channel, usecols = (0,2))

    def set_rhoDM(self, rhoDM):
        ''' local DM density [GeV/cm^3] of the run (maddm_card rhoDM): the direct detection limits are rescaled by
        rho_limit/rhoDM '''
        rhoDM = float(rhoDM)
        if rhoDM <= 0:
            logger.warning('rhoDM = %s: the direct detection limits are not rescaled' % rhoDM)
            rhoDM = 0.3
        self._rhoDM = rhoDM

    def _rho_rescale(self, key, limit):
        ''' limit [cm^2] of the experiment key at the local DM density of the run (-1 is kept) '''
        if limit < 0:
            return limit
        return limit * self._dd_limit_rho.get(key, 0.3) / self._rhoDM

    @classmethod
    def _xlzd_key(cls, key, experiment):
        ''' key of the XLZD projection (experiment = 'XLZD_200ty' or 'XLZD_1000ty') of the limit key '''
        exposure = experiment.split('_', 1)[1] if '_' in experiment else ''
        if exposure not in cls.XLZD_EXPOSURES:
            raise ValueError('unknown XLZD exposure in %s: use one of %s' % (experiment, ', '.join(cls.XLZD_EXPOSURES)))
        return '%s_xlzd_%s' % (key, exposure)

    def _dd_limit(self, key, mdm, what, quiet=False):
        ''' limit [cm^2] of the limit key at the DM mass mdm and at the local DM density of the run: linear interpolation
        of the table, -1 below its lowest mass. Above the highest tabulated mass the limit is extrapolated as
        sigma(m_max) * mdm / m_max up to DD_EXTRAPOLATION_MAX: for mdm >> m_nucleus the recoil spectrum no longer depends
        on mdm and the limit scales as the inverse DM number density rho/mdm (the tabulated limits already have
        slope ~1 at their highest masses). Above DD_EXTRAPOLATION_MAX (multiple scattering in the detector and
        breakdown of the A^4 coherent scaling for the cross sections reached there) -1 is returned. The limits of
        DD_NO_EXTRAPOLATION are -1 above their tables (a debug message: these low-mass analyses have no limit
        there). '''
        if key not in self._dd_limit_mdm:
            return -1
        masses, sigmas = np.asarray(self._dd_limit_mdm[key]), np.asarray(self._dd_limit_sigma[key])
        if mdm < np.min(masses):
            if not quiet:
                logger.warning('Dark matter mass value %s is outside the range of the %s limit' % (mdm, what))
            return -1
        imax = np.argmax(masses)
        if mdm <= masses[imax]:
            return self._rho_rescale(key, np.interp(mdm, masses, sigmas))
        if key in self.DD_NO_EXTRAPOLATION:
            logger.debug('Dark matter mass value %s is above the range of the %s limit (%.4g GeV): no limit'
                         % (mdm, what, masses[imax]))
            return -1
        if mdm > self.DD_EXTRAPOLATION_MAX:
            if not quiet:
                logger.warning('Dark matter mass value %s is above %.0e GeV: no %s limit (multiple scattering regime)'
                               % (mdm, self.DD_EXTRAPOLATION_MAX, what))
            return -1
        if key not in self._dd_extrapolated and not quiet:
            self._dd_extrapolated.add(key)
            logger.info('%s limit extrapolated linearly in the DM mass above %.4g GeV (%s)'
                        % (what, masses[imax], os.path.basename(self._dd_limit_file.get(key, key))))
        return self._rho_rescale(key, sigmas[imax] * mdm / masses[imax])

    def dd_limit_table(self, key, m_max):
        ''' (masses [GeV], limits [cm^2] at the local DM density of the run, highest tabulated mass) of the limit key
        for plotting: the table, extended as in _dd_limit up to min(m_max, DD_EXTRAPOLATION_MAX) when m_max is above
        it (not for DD_NO_EXTRAPOLATION). None if the limit is not loaded. '''
        if key not in self._dd_limit_mdm:
            return None
        masses, sigmas = np.asarray(self._dd_limit_mdm[key], float), np.asarray(self._dd_limit_sigma[key], float)
        order = np.argsort(masses)
        masses, sigmas = masses[order], sigmas[order]
        m_table = masses[-1]
        m_end = min(float(m_max), self.DD_EXTRAPOLATION_MAX)
        if m_end > m_table and key not in self.DD_NO_EXTRAPOLATION:
            masses = np.append(masses, m_end)
            sigmas = np.append(sigmas, sigmas[-1] * m_end / m_table)
        sigmas = sigmas * self._dd_limit_rho.get(key, 0.3) / self._rhoDM
        return masses.tolist(), sigmas.tolist(), float(m_table)

    #Returns a value in cm^2
    def SI_max(self, mdm, experiment=None):
        ''' SI limit on the DM-nucleon cross section: LZ 2024, XENONnT (2025) or (2026) with experiment =
        'XENONnT_2025' or 'XENONnT_2026', or the XLZD projection with experiment = 'XLZD_200ty' or 'XLZD_1000ty' '''
        if not HAS_NUMPY:
            logger.warning("missing numpy module for SI limit")
            return -1

        if experiment and experiment.startswith('XLZD'):
            return self._dd_limit(self._xlzd_key('si', experiment), mdm, 'XLZD SI')
        if experiment in ('XENONnT_2025', 'XENONnT_2026'):
            return self._dd_limit('si_' + experiment.lower(), mdm, 'XENONnT (%s) SI' % experiment[-4:])
        return self._dd_limit('si', mdm, 'SI')

    #Returns a value in cm^2
    def SD_max(self, mdm, nucleon, experiment=None):
        ''' SD limit on the DM-proton (nucleon = 'p': PICO-60, or LZ 2024 with experiment = 'LZ2024') or DM-neutron
        (nucleon = 'n': LZ 2024, or XENONnT (2025) / (2026) with experiment = 'XENONnT_2025' / 'XENONnT_2026', which
        publish no SD-p limit) cross section; experiment = 'XLZD_200ty' or 'XLZD_1000ty' gives the XLZD projection '''
        if not HAS_NUMPY:
            logger.warning("missing numpy module for SD limit")
            return -1

        if nucleon not in ['n','p']:
            logger.error('nucleon can only be p or n')
            return -1
        key = 'sd_proton' if nucleon == 'p' else 'sd_neutron'
        if experiment and experiment.startswith('XLZD'):
            return self._dd_limit(self._xlzd_key(key, experiment), mdm, 'XLZD SD-' + nucleon)
        if experiment in ('XENONnT_2025', 'XENONnT_2026'):
            if nucleon == 'p':
                return -1
            return self._dd_limit(key + '_' + experiment.lower(), mdm, 'XENONnT (%s) SD-n' % experiment[-4:])
        if nucleon == 'p' and experiment == 'LZ2024':
            key = 'sd_proton_lz'
        return self._dd_limit(key, mdm, 'SD-' + nucleon)

    # limit keys of the published DM-nucleon limits of each experiment (XLZD: + _xlzd_<exposure>)
    DD_LIMIT_KEYS = {'LZ': {'SI': 'si', 'SD_n': 'sd_neutron', 'SD_p': 'sd_proton_lz'},
                     'PICO': {'SD_p': 'sd_proton'},
                     'XENONnT_2025': {'SI': 'si_xenonnt_2025', 'SD_n': 'sd_neutron_xenonnt_2025'},
                     'XENONnT_2026': {'SI': 'si_xenonnt_2026', 'SD_n': 'sd_neutron_xenonnt_2026'},
                     'XLZD': {'SI': 'si', 'SD_n': 'sd_neutron', 'SD_p': 'sd_proton'}}

    def dd_limits_at(self, mdm, experiment, xlzd='', quiet=False):
        """{limit: published limit [cm^2] at mdm and at the rhoDM of the run (-1 if none)} of the DM-nucleon
        experiment 'LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026' or 'XLZD' (xlzd = exposure, '200ty' or '1000ty')"""
        out = {}
        for limit, key in self.DD_LIMIT_KEYS[experiment].items():
            if experiment == 'XLZD':
                key = self._xlzd_key(key, 'XLZD_' + xlzd)
            out[limit] = self._dd_limit(key, mdm, '%s %s' % (experiment, limit), quiet=quiet) if HAS_NUMPY else -1
        return out

    def dme_limit_in_range(self, key, mdm):
        ''' True if the DM-electron limit of the limit-file key has a value at mdm '''
        return (HAS_NUMPY and key in self._dd_limit_mdm and
                np.min(self._dd_limit_mdm[key]) <= mdm <= np.max(self._dd_limit_mdm[key]))

    #Returns a value in cm^2
    def DMe_max(self, mdm, experiment='XENONnT_2026'):
        ''' published upper limit on the DM-electron reference cross section sigma_e (heavy mediator) of XENONnT (2026)
        (experiment = 'XENONnT_2026') or of one of the experiments of DME_LIMITS (DAMIC-M, DarkSide-50), at the rhoDM
        of the run; -1 outside the mass range of the limit. The limits rescaled to the model are sigma_e / R_DD_e
        (MADDMRunCmd). '''
        if experiment == 'XENONnT_2026':
            key = 'electron'
        else:
            keys = dict((name, key) for _, key, name in self.DME_LIMITS)
            if experiment not in keys:
                raise ValueError('unknown DM-electron experiment %s: use XENONnT_2026 or one of %s'
                                 % (experiment, ', '.join(keys)))
            key = keys[experiment]

        if not HAS_NUMPY:
            logger.warning("missing numpy module for DM-electron limit")
            return -1

        if key not in self._dd_limit_mdm:
            return -1

        if (mdm < np.min(self._dd_limit_mdm[key]) or mdm > np.max(self._dd_limit_mdm[key])):
            # the other experiments cover only part of the XENONnT range: no warning for them
            (logger.warning if experiment == 'XENONnT_2026' else logger.debug)(
                'Dark matter mass value %s is outside the range of the %s DM-electron limit' % (mdm, experiment))
            return -1
        else:
            # the limit spans several decades with few points: interpolate in log-log
            return self._rho_rescale(key, np.power(10., np.interp(np.log10(mdm), np.log10(self._dd_limit_mdm[key]), np.log10(self._dd_limit_sigma[key]))))

    # Returns a value in cm^3/s
    def ID_max(self, mdm, channel, sigmav = True):
        ''' get the upper limit either for sigmav (sigmav = True) or flux (sigmav = False). '''
        if not HAS_NUMPY:
            logger.warning("missing numpy module for ID limit")
            return -1
        id_limit_dict = self._id_limit_sigv if sigmav else self._id_limit_flux
        try:
            if (mdm < np.min(self._id_limit_mdm[channel]) or mdm > np.max(self._id_limit_mdm[channel])):
                logger.warning('Dark matter mass value %.2e for channel %s is outside the range of ID limit' % (mdm, channel))
                return -1
            else:
                return np.interp(mdm, self._id_limit_mdm[channel], id_limit_dict[channel])
        except KeyError:
            logger.debug("Channel '%s' not found." % channel)
            return -1

    def PBAR_max(self, mdm, channel, source_factor=1., *, rho):
        """BR=1 AMS-02 limit from ExpData, in the caller's source convention, at the local DM density rho."""
        if not hasattr(self, '_pbar_channel_tables'):
            self._pbar_channel_tables = pbar_interface.SingleChannelLimits(pjoin(MDMDIR, 'ExpData'))
        return self._pbar_channel_tables.upper_limit(mdm, channel, source_factor, rho=rho)

################################################################################
##    Spectra
################################################################################
class Spectra:
    """This class holds some functionalities to load spectra from the PPPC4DMID or COSMIXs
    files or the output from pythia8, interpolates the PPPC4DMID and COSMIXs spectra for 
    arbitrary values of DM etc.
    """
    
    PPPCdata = {}
    PPPC_type = None
    

    def __init__(self):
        
        #'He3x': 'antihelions3','He4x': 'antihelions4',
        self.spectra_id    = {'He3x':'antihelions3','He4x':'antihelions4','Dx':'antideuterons', 'DxS':'antideuterons_spherical', 'DxAWF':'antideuterons_AWF', 'Dxpcoals':'antideuterons_pcoalsigma', 'px':'antiprotons', 'pxP':'antiprotonsP', 'gx':'gammas', 'nuex':'neutrinos_e', 'numux':'neutrinos_mu', 'nutaux':'neutrinos_tau', 'ex':'positrons'}
        
        #'antihelions3_spherical':[],'antihelions4_spherical':[],
        # this contains the values in x and dndlogx as extracted from PPPC or generated by pythia8
        self.spectra       = {'log10x': [], 'x':[], 'antihelions3_spherical':[], 'antihelions4_spherical':[], 'antideuterons_spherical':[],'antideuterons_AWF':[], 'antideuterons_pcoalsigma':[], 'antideuterons':[], 'antiprotons':[], 'antiprotonsPrimordial':[], 'gammas':[], 'neutrinos_e':[], 'neutrinos_mu':[], 'neutrinos_tau':[], 'positrons':[] }
        self.errors       = { 'antideuterons_spherical':[],'antihelions3_spherical':[],'antihelions4_spherical':[],'antideuterons_AWF':[], 'antideuterons_pcoalsigma':[], 'antideuterons':[], 'antiprotons':[], 'antiprotonsPrimordial':[], 'gammas':[], 'neutrinos_e':[], 'neutrinos_mu':[], 'neutrinos_tau':[], 'positrons':[] }
        
        #'antihelions3_spherical':{'dNdE':[]},'antihelions4_spherical':{'dNdE':[]},
        # Spectra converted to energy and dN/dE
        self.flux_source   = {'e':[] , 'antihelions3_spherical':{'dNdE':[]}, 'antihelions4_spherical':{'dNdE':[]}, 'antideuterons_spherical':{'dNdE':[]},'antideuterons_AWF':{'dNdE':[]}, 'antideuterons_pcoalsigma':{'dNdE':[]}, 'antideuterons': {'dNdE':[]}, 'positrons': {'dNdE':[]}, 'antiprotons': {'dNdE':[] }, 'antiprotonsPrimordial': {'dNdE':[] } , 
                              'neutrinos_tau':{'dNdE':[]},'neutrinos_mu':{'dNdE':[] }, 
                              'neutrinos_e':{'dNdE':[]} , 'gammas':{'dNdE':[]} }

        # this contains the fluxes at earth, and the values of the dndlogx after oscillations for neutrinos
        self.flux_earth              = {'e':self.flux_source['e'] , 'neutrinos_tau': {'dPhidE':[],'dndlogx':[] }, 'neutrinos_mu': {'dPhidE':[],'dndlogx':[] },
                                                 'neutrinos_e'  : {'dPhidE':[],'dndlogx':[] }, 'gammas'      : {'dPhidE':[],'dndlogx':[] } }

        #self.channels      = ['ee', 'mumu', 'tautau', 'nuenue', 'numunumu', 'nutaunutau', 'uu', 'dd', 'ss', 'cc', 'bb', 'tt', 'ZZ', 'WW', 'hh', 'gammagamma', 'gg']
        self.channels      = ['ee', 'mumu', 'tautau', 'nuenue', 'numunumu', 'nutaunutau', 'qq', 'cc', 'bb', 'tt', 'ZZ', 'WW', 'hh', 'gammagamma', 'gg']

        # self.map_allowed_final_state_PPPC = {'qqx':'qq', 'ccx':'cc', 'gg':'gg', 'bbx':'bb', 'ttx':'tt',
                                             # 'emep':'ee', 'mummup':'mumu', 'tamtap':'tautau', 'wpwm':'WW', 'zz':'ZZ', 'hh':'hh' }
        self.map_allowed_final_state_PPPC = {'1.-1':'qq', '2.-2':'qq', '3.-3':'qq', '4.-4':'cc', '21.21':'gg', '5.-5':'bb', '6.-6':'tt',
                                             '11.-11':'ee', '13.-13':'mumu', '15.-15':'tautau', '12.-12':'nuenue', '14.-14':'numunumu', '16.-16':'nutaunutau',
                                             '24.-24':'WW', '23.23':'ZZ', '25.25':'hh' }

    def check_mass(self,mdm):
        if (mdm < 5.0 or mdm > 100000):
            logger.error('DM mass outside the range of available PPPC spectra. Please run spectra generation with pythia8') # Break and ask the user to download the Tables
            return 
        else: return True 

    def load_tabulated_sourcespectra(self, PPPCDIR, kind='', load=True):
        """Load the selected optional production table, independently of Earth fluxes."""
        if not load:
            return None
        filenames = {'ew': 'CosmiXs.npy', 'pppc_ew': 'PPPC_Tables_EW.npy',
                     'pppc': 'PPPC_Tables_noEW.npy'}
        source = pjoin(PPPCDIR, filenames.get(kind, filenames['pppc']))
        cache_key = ('source', os.path.realpath(source))
        if Spectra.PPPC_type == cache_key:
            return Spectra.PPPCdata
        if not os.path.isfile(source):
            installer = 'cosmixs' if kind == 'ew' else 'PPPC4DMID'
            logger.info('Optional source table %s is unavailable (install %s).',
                        os.path.basename(source), installer)
            return None
        data = np.load(source, allow_pickle=True, encoding='latin1').item()
        Spectra.PPPCdata = data
        Spectra.PPPC_type = cache_key
        return data

    # this function extracts the values of the spectra interpolated linearly between two values mdm_1 and mdm_2                                              
    # mdm is the DM candidate mass, spectrum is gammas, positron etc, channel is the SM annihilation e.g. bbar, hh etc.                        
    def interpolate_spectra(self, sp_dic, mdm = '', spectrum = '' , channel = ''):
        """Interpolate aligned source yields linearly between tabulated masses."""
        if not HAS_SCIPY:
            raise ModuleMissing('scipy module is required for this functionality.')

        raw_masses = sp_dic['Masses']
        masses = np.asarray(raw_masses, dtype=float)
        grid = np.asarray(sp_dic['x'], dtype=float)
        mass = float(mdm)
        if (masses.ndim != 1 or masses.size == 0 or
                np.any(~np.isfinite(masses)) or np.any(masses <= 0) or
                np.any(np.diff(masses) <= 0)):
            raise ValueError('Source table must have an ordered positive mass grid')
        if (grid.ndim != 1 or grid.size < 2 or np.any(~np.isfinite(grid)) or
                np.any(grid <= 0) or np.any(np.diff(grid) <= 0)):
            raise ValueError('Source table must have an ordered positive x grid')
        if not np.isfinite(mass) or not masses[0] <= mass <= masses[-1]:
            raise ValueError('DM mass %s is outside the source table range [%g, %g] GeV' %
                             (mdm, masses[0], masses[-1]))

        def aligned_row(index):
            key = str(raw_masses[index])
            values = np.asarray(sp_dic[spectrum][key][channel], dtype=float)
            # The distributed CosmiXs table lacks the first (lowest-x) entry
            # at 5 GeV: 179 yields for 180 grid points. Restore that zero bin
            # BEFORE interpolation, including exact-node requests. Using the
            # grid size also covers the analogous legacy 99/100 layout.
            if values.ndim == 1 and index == 0 and values.size == grid.size - 1:
                values = np.concatenate(([0.], values))
            if values.shape != grid.shape:
                raise ValueError('Source spectrum %s/%s at %s GeV has shape %s; expected %s' %
                                 (spectrum, channel, key, values.shape, grid.shape))
            if np.any(~np.isfinite(values)) or np.any(values < 0):
                raise ValueError('Source spectrum %s/%s at %s GeV has invalid yields' %
                                 (spectrum, channel, key))
            return values.copy()

        upper = int(np.searchsorted(masses, mass))
        if masses[upper] == mass:
            return aligned_row(upper)
        lower = upper - 1
        weight = (mass - masses[lower]) / (masses[upper] - masses[lower])
        return (1. - weight)*aligned_row(lower) + weight*aligned_row(upper)

    def initialize_spectra(self):
        for k in self.spectra.keys():
            self.spectra[k] = []
      
################################################################################                                                                                            
##    Fermi                                                                                                                                                               
################################################################################ 
class Fermi_bounds:
    """This class holds all the functionalities needed to evaluate the Fermi LAT ul on the annihilation cross section,
    as well as the likelihood and pvalue of the model tested.
    """
    
    def __init__(self):

        self.nBin = 26 #This represents the energy bins #old 24 #new 26
        self.j0 = 3.086e21 # convention spectra    
        self.dSph_jfac_file     =  pjoin(MDMDIR, 'Fermi_Data', 'Jfactors.dat')
        self.dSph_ll_files_path =  pjoin(MDMDIR, 'Fermi_Data', 'likelihoods')
        
        #OLD LIST OF DWARF
        #self.dwarves_list = ['coma_berenices', 'draco', 'segue_1', 'ursa_major_II', 'ursa_minor', 'reticulum_II' ] # dSphs with the 6 highest Jfactors --OLD LIST--
        
        #NEW LIST OF DWARF
        self.dwarves_list = ['Bootes_2', 'Carina_3', 'Willman_1', 'Ursa_Major_2',
       'Triangulum_2', 'Tucana_3', 'Segue_1', 'Cetus_2', 'Segue_2',
       'Berenices', 'Horologium_1', 'Tucana_2', 'Draco_2', 'Reticulum_2',
       'Tucana_5', 'Draco', 'Pictor_2', 'Sagittarius_2', 'Ursa_Minor',
       'Sagittarius', 'Tucana_4', 'Bootes_3', 'Sculptor', 'Horologium_2',
       'Grus_2', 'Phoenix_2', 'Pegasus_3', 'Aquarius_2', 'Ursa_Major_1',
       'Carina_2', 'Reticulum_3', 'Hydrus_1', 'Bootes_1', 'Centaurus_1',
       'Virgo_1', 'Fornax', 'Pictor_1', 'Hydra_2', 'Carina', 'Canes_V2',
       'Leo_2', 'Sextans', 'Leo_5', 'Leo_1', 'Columba_1', 'Canes_V1',
       'Hercules', 'Pisces_2', 'Cetus_3', 'Eridanus_2', 'Bootes_4',
       'Grus_1', 'Antlia_2', 'Leo_4', 'Crater_2'] #NEW LIST
        
        self.dwarveslist_all = self.extract_dwarveslist()
        if HAS_NUMPY and HAS_SCIPY:
            self.dw_in = self.dw_dic()
        self.ll_tot = ''

    # This function reads the list of dwarves from the Jfactor.dat file
    def extract_dwarveslist(self):
        dwarveslist_all = []
        op = open(self.dSph_jfac_file,'r')
        for line in [ line for line in op.readlines() if 'Row' in line]:
            dwarveslist_all.append (line.split(' ')[3].replace('\n',''))
        return dwarveslist_all

    def dw_dic(self):
        
        dwarves = self.dwarves_list
        dwarves_all = self.dwarveslist_all  

        dSph_ll_files = [ 'like_' + dwarf + '.txt' for dwarf in dwarves_all ]
        
        #print(dSph_ll_files)
        jbar_dSph       = np.loadtxt(self.dSph_jfac_file, unpack=True)[3]
        jbar_dSph_error = np.loadtxt(self.dSph_jfac_file, unpack=True)[4]

        dw_dic_coll = {}

        for dwarf in dwarves_all:
            for D in dwarves:
               if D == dwarf:
                  elem = 'like_'+str(dwarf)+'.txt'
                  
                  if elem in dSph_ll_files:
                     dwindex = dSph_ll_files.index(elem)
                     likefile = dSph_ll_files[dwindex]
                     data = np.loadtxt(self.dSph_ll_files_path+'/' + likefile, unpack=True)
                     #print(data,np.shape(data))
                     #print(data[2],np.shape(data[2]))
                     efluxes = (1e-3*data[2]).reshape(self.nBin,-1) # convert flux list to 2D list of fluxes for all ebins, convert to GeV                    
                     logLikes = data[3].reshape(self.nBin,-1)

                     likes = [ interp1d(f,l,bounds_error=False, fill_value=-1e5) for f,l in zip(efluxes,logLikes) ]

                     ll_null = 0.0
                     for like in likes:
                         ll_null+=like(0)

                     jfact = jbar_dSph[dwindex]
                     jfacterr = jbar_dSph_error[dwindex]
                     #print('Dwarf',dwarf,jfact)

                     dict = { 'Jfac': jfact,
                              'Jfac_err': jfacterr,
                              'll_null': ll_null,
                              'likelihood': likes,
                              'eflux_grid': efluxes, 'loglike_grid': logLikes }

                     dw_dic_coll[dwarf] = dict
                    
        return dw_dic_coll

    
    def eflux(self,spectrum, emin=1e2, emax=1e5, quiet=False):
        """ Integrate a generic spectrum, multiplied by E, to get the energy flux.                                                                                             
        """
        
        if not HAS_SCIPY:
            raise ModuleMissing('scipy module is required for this functionality.')
        
        espectrum = lambda e: spectrum(e)*e
        tol = min(espectrum(emin),espectrum(emax))*1e-10
        try:
            return quad(espectrum,emin,emax,epsabs=tol,full_output=True)[0]
        except Exception as msg:
            logger.info('Numerical error "%s" when calculating integral flux.' % msg)
        return np.nan

    def marg_like_dw(self,dw_in_i,pred,marginalize):
      
        if not HAS_SCIPY:
            raise ModuleMissing('scipy module is required for this functionality.')
        
        j0, nBin = self.j0 , self.nBin

        j,jerr,like_inter = dw_in_i['Jfac'], dw_in_i['Jfac_err'], dw_in_i['likelihood']
       
        def chi2min(x):

            if 'eflux_grid' in dw_in_i:
                fluxes = pred*10**(j+x*jerr)/j0
                flux_like = fermi_profile.sum_bin_loglikes(dw_in_i['eflux_grid'],
                                                         dw_in_i['loglike_grid'], fluxes)
                return -2.*(flux_like-0.5*x*x)

            flux_like = 0.0

            for i in range(nBin):

                like_i = like_inter[i]
                pred_i = pred[i]
                flux = pred_i*10**(j+x*jerr)/j0
                flux_like += like_i(flux)
            jfac_like = - 0.5*x**2
            return -2.0*(flux_like+jfac_like)

        if marginalize:
           res = minimize_scalar(chi2min,method='bounded',bounds=(-5.0,5.0))

           jsigma = res.x
           ll_max = -0.5*res.fun
        else:
           ll_max = -0.5*chi2min(0.0)
           jsigma = 0.0

        return ll_max, jsigma

    def dwarf_sample(self, selection):
        """Rank by nominal log10(J), before profiling the J uncertainties."""
        if selection == 'all':
            return self.dw_in
        if selection == 'top10':
            ranked = sorted(self.dw_in.items(), key=lambda pair: (-pair[1]['Jfac'], pair[0]))
            return dict(ranked[:10])
        raise ValueError('Invalid dwarf selection: %s' % selection)

    def res_tot_dw(self,pred,marginalize,ll_start=None,*,dw_in=None):

        if not HAS_SCIPY:
            raise ModuleMissing('scipy module is required for this functionality.')

        dw_in = self.dw_in if dw_in is None else dw_in
        ll_tot = 0.0
        ll_null = 0.0
        j_factors = {}
        for k,v in (dw_in).items():
            marg_like = self.marg_like_dw(v,pred,marginalize)
            ll_tot += marg_like[0]
            ll_null += v['ll_null']
            j_factors[k] = marg_like[1]
        
        if ll_start is not None:
            ll_ref = ll_start
        else:
            ll_ref = ll_null
        
        pval = self.compute_pvalue(ll_tot,ll_ref) #New version
        return ll_tot, ll_ref, pval, j_factors, ll_tot-ll_ref
       
    def compute_pvalue(self, ll_tot, ll_ref):
        """One-sided exclusion confidence, stored under the legacy pvalue key."""
        return profile_stats.STANDARD_NORMAL.cdf(math.sqrt(max(0., 2.*(ll_ref-ll_tot))))

    def compute_sign(self,ll_tot,ll_null):
    
        pvalue1 = lambda x: 1-gammainc(1/2.0,x/2.0)
        ts = -2.*(ll_null-ll_tot)
        #ts = -(2*ll_null-2*ll_tot)
        oneortwosidedfactor = 2
    
        if ts>=0.0:
            pval = pvalue1(ts)/oneortwosidedfactor
        else:
            pval=0.5
        return pval,stats.norm.isf(pval)

    # this function return the Fermi experimental UL on sigmav if the argument sigmav_th= False;
    # otherwise it calculates the likelihood and p-value for the given point 
    def Fermi_sigmav_lim(self, mDM, x = '' , dndlogx = '' , marginalize = True, sigmav_th = False , maj_dirac='', \
                               sigmavmin=1e-35, sigmavmax=1e-15, step_size_scaling=1.0, cl_val = 0.95,
                               *, dwarf_selection='all'):
        stop = False
        if not HAS_NUMPY:
            logger.warning("Fermi limit ignored due to missing numpy module")
            stop = True
        if not HAS_SCIPY:
            logger.warning("Fermi limit ignored due to missing scipy module")
            stop = True
            
        if stop:
            if sigmav_th:
                return -1, -1
            else:
                return -1      
        
        np.seterr(divide='ignore', invalid='ignore')   # Keep numpy from complaining about dN/dE = 0...                                                                
        j0 , nBin = self.j0 , self.nBin
        
        dw_in = self.dwarf_sample(dwarf_selection)
        sigmav0 = 1e-26
        
        '''
        #OLD BINNING IN ENERGY
        emins = [0.5, 0.666760716, 0.8891397050000001, 1.1856868500000002, 1.5811388300000002, 2.10848252, 2.81170663, 3.7494710500000004, 5.0, 6.667607159999999, 
                 8.89139705 , 11.856868500000001, 15.8113883, 21.0848252, 28.117066299999998, 37.494710500000004, 50.0, 66.6760716, 88.91397049999999, 
                 118.568685, 158.11388300000002, 210.848252, 281.170663, 374.94710499999997]
        emaxs = [0.666760716, 0.8891397050000001, 1.1856868500000002, 1.5811388300000002, 2.10848252, 2.81170663, 3.7494710500000004, 5.0, 6.667607159999999, 
                 8.89139705, 11.856868500000001, 15.8113883, 21.0848252, 28.117066299999998, 37.494710500000004, 50.0, 66.6760716, 88.91397049999999, 
                 118.568685, 158.11388300000002, 210.848252, 281.170663, 374.94710499999997, 500.0]
        '''
        
        #NEW BINNING IN ENERGY
        emins = [4.99999995e-01, 6.69776645e-01, 8.97222178e-01, 1.20187693e+00,
                 1.60997822e+00, 2.15665164e+00, 2.88901635e+00, 3.86999140e+00,
                 5.18405977e+00, 6.94432439e+00, 9.30250688e+00, 1.24612038e+01,
                 1.66924468e+01, 2.23609371e+01, 2.99536672e+01, 4.01245339e+01,
                 5.37489519e+01, 7.20012440e+01, 9.64495043e+01, 1.29199252e+02,
                 1.73069285e+02, 2.31840871e+02, 3.10563205e+02, 4.16015967e+02,
                 5.57275564e+02, 7.46517512e+02]
        emaxs = [6.69776645e-01, 8.97222178e-01, 1.20187693e+00, 1.60997822e+00,
                 2.15665164e+00, 2.88901635e+00, 3.86999140e+00, 5.18405977e+00,
                 6.94432439e+00, 9.30250688e+00, 1.24612038e+01, 1.66924468e+01,
                 2.23609371e+01, 2.99536672e+01, 4.01245339e+01, 5.37489519e+01,
                 7.20012440e+01, 9.64495043e+01, 1.29199252e+02, 1.73069285e+02,
                 2.31840871e+02, 3.10563205e+02, 4.16015967e+02, 5.57275564e+02,
                 7.46517512e+02, 1.00000000e+03]
        
        spectrum = indirect_compat.photon_spectrum(mDM, x, dndlogx)
        pred = np.array([self.eflux(spectrum,e1,e2)/mDM**2*sigmav0*j0/(2.*maj_dirac*math.pi)
                         for e1,e2 in zip(emins,emaxs)])
        if np.any(~np.isfinite(pred)) or np.any(pred < 0):
            raise ValueError('Invalid predicted gamma-ray energy flux')
        if not np.any(pred > 0):
            self.last_limit = dict(status='no_gamma_signal', reason='No photons in the dwarf energy range')
            self._last_limit_key = None
            return (-1., -1.) if sigmav_th is not False else -1.
        key = (float(mDM), bool(marginalize), float(maj_dirac), tuple(pred), tuple(dw_in))
        if sigmav_th is not False:
            rate = float(sigmav_th)
            if not np.isfinite(rate) or rate < 0:
                raise ValueError('Invalid theoretical annihilation rate')
            ll = float(self.res_tot_dw(pred*rate/sigmav0, marginalize, dw_in=dw_in)[0])
            same_profile = getattr(self, '_last_limit_key', None) == key
            reference = (self.last_limit['loglike_best'] if same_profile
                         else sum(float(v['ll_null']) for v in dw_in.values()))
            best_rate = self.last_limit['sigmav_best_cm3s'] if same_profile else 0.
            return self.compute_pvalue(ll if rate >= best_rate else reference, reference), ll

        ll_null = sum(float(v['ll_null']) for v in dw_in.values())
        result = fermi_profile.upper_limit(
            lambda rate: self.res_tot_dw(pred*rate/sigmav0, marginalize, dw_in=dw_in)[0],
            ll_null, sigmavmin, sigmavmax, profile_stats.upper_limit_threshold(cl_val), step_size_scaling)
        result.update(mass_GeV=float(mDM), confidence=float(cl_val),
                      profiled_J=bool(marginalize), n_dwarfs=len(dw_in),
                      dwarf_selection=dwarf_selection, dwarf_names=list(dw_in))
        self.last_limit, self._last_limit_key = result, key
        return result['sigmav95_cm3s']


class RegionOfInterest(object):
    r''' Definition of a region of interest (ROI) with default profile, masks and
        instructions on J-factor computation.

        Parameters
        ----------
        amplitude : float
            The angle of the ROI amplitude in deg, named :math:`\alpha_1`.
        default_profile : jfactor_gc.DensityProfile subclass
            The default density profile of the ROI, the one it is optimized to.
        upper_limit_label : str
            The label associated to the upper limit file to be used for this ROI.
        jfactor_strategy : str, default="normal"
            The strategy computation for the J-factor, choose between
            `"normal"` or `"inverted"`.
        mask_latitude : float, default=0.
            The angle related to the mask over the latitude in deg, named
            :math:`\lambda`.
        mask_longitude : float, default=180.
            The angle related to the mask over the longitude in deg, named
            :math:`\beta`.
        mask_inner_amplitude : float, default=0.
            The angle related to the circle-shaped mask over the galactic center,
            named :math:`\alpha_1`.
        cached_jfactors : dict[jfactor_gc.DensityProfile subclass, float], optional
            The J-factor already knows for certain profiles related to this ROI.
        r_max : float, optional
            The maximum line of sight value to integrate over.
        likelihood : np.ndarray
            The likelihood data: a multidimensional array containing the following
            values: "Energy(GeV), UL_flux(cm^{-2} s^{-1}), x0 || A, sigma || 0" as
            columns.
    '''
    def __init__(self, amplitude, default_profile, upper_limit_label, jfactor_strategy="normal", mask_latitude=0., mask_longitude=180., mask_inner_amplitude=0., cached_jfactors={}, r_max=math.inf, likelihood=None):
        self._amplitude = amplitude
        self._mask_latitude = mask_latitude
        self._mask_longitude = mask_longitude
        self._mask_inner_amplitude = mask_inner_amplitude
        self.default_profile = default_profile
        self.cached_jfactors = cached_jfactors
        self.jfactor_strategy = jfactor_strategy
        self._r_max = r_max
        self.upper_limit_label = upper_limit_label
        self.likelihood = likelihood

    def to_rad(self, ang):
        return ang * np.pi/180.

    def jfactor(self, profile):
        ''' Get the J-factor for the roi specified.
            First, it checks whether the profile has already a J-factor computed, in case, it directly returns that one.
            Second, it checks if the new profile and the default profile are equal excepts for the normalization (it also keep into account r_sun).
            in case it is True and the default J-factor is cached, it rescales the latter according to the new normalization,
            in case it is False, it computes the new J-factor and caches it for the profile specified.
            In case the new profile is equal but normalisation to the default profile, but the default J-factor is not cached, it first
            computes and cache the default J-factor.
        '''
        if profile in self.cached_jfactors: # search in the cached_j dict
            return self.cached_jfactors[profile]
        if profile.eq_but_norm(self.default_profile):
            if self.default_profile not in self.cached_jfactors:
                # compute the default J-factor
                self.cached_jfactors[self.default_profile] = jfactor_gc(
                                        ang_2    = self.to_rad(self._amplitude),
                                        ang_lat  = self.to_rad(self._mask_latitude),
                                        ang_long = self.to_rad(self._mask_longitude),
                                        ang_1    = self.to_rad(self._mask_inner_amplitude),
                                        profile  = self.default_profile,
                                        strategy = self.jfactor_strategy,
                                        r_max    = self._r_max,
                                        mask     = True
                                    )
            return np.power(profile.rho_s/self.default_profile.rho_s, 2) * self.cached_jfactors[self.default_profile]
        # otherwise compute and add to cache
        self.cached_jfactors[profile] = jfactor_gc(
                                ang_2    = self.to_rad(self._amplitude),
                                ang_lat  = self.to_rad(self._mask_latitude),
                                ang_long = self.to_rad(self._mask_longitude),
                                ang_1    = self.to_rad(self._mask_inner_amplitude),
                                profile  = self.default_profile,
                                strategy = self.jfactor_strategy,
                                r_max    = self._r_max,
                                mask     = True
                            )
        return self.cached_jfactors[profile]

class RegionOfInterestList(object):
    ''' Handle the RegionOfInterest lists
    '''
    def __init__(self, start_list):
        self._rois = []
        self._rois_amplitudes = {}
        for element in start_list:
            self.append(element)

    def append(self, roi):
        if not isinstance(roi, RegionOfInterest):
            raise ValueError("Only objects of type RegionOfInterest can be appended to RegionOfInterestList.")
        self._rois.append(roi)
        self._rois_amplitudes[roi._amplitude] = len(self._rois) - 1

    def __iter__(self):
        return iter(self._rois)

    def __getitem__(self, index):
        if isinstance(index, (float, int)):
            return self._rois[self._rois_amplitudes[index]]
        raise NotImplementedError("Can not accept index of " + str(type(index)).replace("<","").replace(">",""))

    def __len__(self):
        return len(self._rois)

    def __copy__(self):
        cls_ = self.__class__
        newobj = cls_.__new__(cls_)
        newobj.__dict__.update(self.__dict__)
        return newobj

    def __deepcopy__(self, memo):
        cls_ = self.__class__
        newobj = cls_.__new__(cls_)
        memo[id(self)] = newobj
        for k, v in self.__dict__.items():
            setattr(newobj, k, deepcopy(v, memo))
        return newobj

def _line_regions():
    """Build numerical line-search tables at calculation time."""
    return {
        "Fermi-LAT_2015": RegionOfInterestList([
            RegionOfInterest(
                amplitude=3.,
                default_profile=PROFILES.NFW(r_s = 20.0, gamma = 1.3, rho_sun = 0.4, r_sun = 8.5),
                upper_limit_label="22.22_fermi2015R3",
                jfactor_strategy="normal",
                mask_latitude=5.,
                mask_longitude=6.,
                mask_inner_amplitude=0.,
                cached_jfactors={PROFILES.NFW(r_s = 20.0, gamma = 1.3, rho_sun = 0.4, r_sun = 8.5) : 1.497e+23},
                likelihood=np.loadtxt(pjoin(MDMDIR, 'Fermi_line_likelihoods', 'R3_gamma_lines_ULflux_like.dat'), unpack = True),
                r_max=np.inf
            ),
            RegionOfInterest(
                amplitude=16.,
                default_profile=PROFILES.Einasto(r_s = 20.0, alpha = 0.17, rho_sun = 0.4, r_sun = 8.5),
                upper_limit_label="22.22_fermi2015R16",
                jfactor_strategy="normal",
                mask_latitude=5.,
                mask_longitude=6.,
                mask_inner_amplitude=0.,
                cached_jfactors={PROFILES.Einasto(r_s = 20.0, alpha = 0.17, rho_sun = 0.4, r_sun = 8.5) : 9.39e+22},
                likelihood=np.loadtxt(pjoin(MDMDIR, 'Fermi_line_likelihoods', 'R16_gamma_lines_ULflux_like.dat'), unpack = True),
                r_max=np.inf
            ),
            RegionOfInterest(
                amplitude=41.,
                default_profile=PROFILES.NFW(r_s = 20.0, gamma = 1.0, rho_sun = 0.4, r_sun = 8.5),
                upper_limit_label="22.22_fermi2015R41",
                jfactor_strategy="normal",
                mask_latitude=5.,
                mask_longitude=6.,
                mask_inner_amplitude=0.,
                cached_jfactors={PROFILES.NFW(r_s = 20.0, gamma = 1.0, rho_sun = 0.4, r_sun = 8.5) : 9.16e+22},
                r_max=np.inf
            ),
            RegionOfInterest(
                amplitude=90.,
                default_profile=PROFILES.Isothermal(r_s = 5.0, rho_sun = 0.4, r_sun = 8.5),
                upper_limit_label="22.22_fermi2015R90",
                jfactor_strategy="normal",
                mask_latitude=5.,
                mask_longitude=6.,
                mask_inner_amplitude=0.,
                cached_jfactors={PROFILES.Isothermal(r_s = 5.0, rho_sun = 0.4, r_sun = 8.5) : 6.94e+22},
                r_max=np.inf
            )
        ]),
        "HESS_2018": RegionOfInterestList([
            RegionOfInterest(
                amplitude=1.,
                default_profile=PROFILES.Einasto(r_s = 20.0, alpha = 0.17, rho_sun = 0.39, r_sun = 8.5),
                upper_limit_label="22.22_hess2018R1",
                jfactor_strategy="normal",
                mask_latitude=0.3,
                mask_longitude=0.,
                mask_inner_amplitude=0.,
                cached_jfactors={PROFILES.Einasto(r_s = 20.0, alpha = 0.17, rho_sun = 0.39, r_sun = 8.5) : 4.66e21},
                r_max=np.inf
            ),
        ]),
    }


class GammaLineExperiment(object):
    """Single-line flux constraints and the reference halo for one experiment."""

    peak_quantity = "flux"
    peak_units = "cm^-2 s^-1"
    merge_separation = 1.
    roi_description = None

    def __init__(self, name, energy_resolution, detection_range, roi_list, majorana_dirac_factor, check_profile_message = lambda is_optimized, roi: {True: "", False: ""}.get(is_optimized), arxiv_number = None, hidden = False):
        # experiment name
        self.name = name
        # energy resolution function
        self.energy_resolution = energy_resolution
        # detection range
        self.detection_range = detection_range
        # roi_list: a list of RegionOfInterest objects
        self.roi_list = roi_list
        # Majorana-Dirac factor: if the particle is auto-conjugate then this factor -> 1 (Majorana or neutral scalar), else -> 2 (Dirac or charged scalar)
        self.majorana_dirac_factor = majorana_dirac_factor
        # check profile output: function which gives the message to display when the profile not optimized for the ROI
        self.check_profile_message = check_profile_message
        # ArXiv number
        self.arxiv_number = arxiv_number
        # hidden?
        self.hidden = hidden

    def __str__(self):
        return self.name + " [arXiv:%s]" % self.arxiv_number

    def check_profile(self, roi, profile):
        ''' Check the profile with the default one for the ROI, returning True or False, which is then passed to the function check_profile_message. The result of is_optimized is returned as well. '''
        is_optimized = profile.is_optimized(self.roi_list[roi].default_profile)
        return is_optimized, self.check_profile_message(is_optimized, roi)

    def get_J(self, roi, profile):
        return self.roi_list[roi].jfactor(profile)

    def flux(self, mdm, sigmav, jfact, is_aa):
        ''' returns the integrated flux for the process dm dm > a X. If X != a, then takes half of the flux. '''
        coeff = 2. if is_aa else 1.
        return coeff * sigmav * jfact / (8 * np.pi * mdm * mdm * self.majorana_dirac_factor)

    def peak_strength(self, mdm, sigmav, jfact, is_aa):
        return self.flux(mdm, sigmav, jfact, is_aa)

    def get_roi(self):
        return self.roi_list._rois_amplitude.keys()

    def get_name(self):
        return self.name

    def get_flux_ul(self, e_peak, roi, id_constraints):
        ''' Returns the upper limit on flux for a given ROI (expressed in degrees).
            The limits are taken from the ExpConstraint class, the interpolation function is evaluated at the energy of the peak.
        '''
        ul_label = self.roi_list[roi].upper_limit_label
        flux_ul = id_constraints.ID_max(mdm = e_peak, channel = ul_label, sigmav = False)
        return flux_ul

    def get_peak_ul(self, peak, mdm, roi, id_constraints):
        return self.get_flux_ul(self.peak_limit_energy(peak, mdm), roi, id_constraints)

    def peak_limit_energy(self, peak, mdm):
        return peak.e_peak

    def get_sigmav_ul(self, e_peak, roi, profile, id_constraints, is_aa):
        ''' Returns the upper limit on flux for a given ROI (expressed in degrees).
            The limits are taken from the ExpConstraint class, the interpolation function is evaluated at the energy of the peak.
            It returns np.inf if the profile is not compatible with default one for the ROI and if there are problems in ID_max,
            because that would be used for comparison between the other experiments. Eventually it would become -1 if also other
            constraints are invalid.
        '''
        default_profile = self.roi_list[roi].default_profile
        ul_label = self.roi_list[roi].upper_limit_label
        if profile.eq_but_norm(default_profile):
            coeff = 1. if is_aa else 2.
            sigmav_ul = id_constraints.ID_max(mdm = e_peak, channel = ul_label, sigmav = True) * np.power(default_profile.rho_s / profile.rho_s, 2) * coeff
            return sigmav_ul if sigmav_ul > 0 else np.inf
        else:
            return np.inf

class PublishedGammaLineExperiment(GammaLineExperiment):
    """Limits on a two-photon template in the publication's own ROI and halo."""

    peak_quantity = "sigmav_equivalent"
    peak_units = "cm^3 s^-1"
    # Use a single-line recast only when the two response peaks are very close.
    merge_separation = 0.5
    warning_separation = 2.
    gauss_fwhm = 2. * math.sqrt(2. * math.log(2.))

    def __init__(self, dataset, majorana_dirac_factor, rho_sun, foster_profile):
        sources = {
            'foster': ('Foster_2023', '2212.07435', 'Fermi_Foster_lines_R30.dat'),
            'fermi15': ('Fermi-LAT_15yr', '2309.03281', 'Fermi_15yr_lines_R41_NFW.dat'),
            'hess2026': ('HESS_2026', '2608.07234', 'HESS_2026_lines_IGS_Einasto.dat'),
        }
        name, arxiv, filename = sources[dataset]
        table = np.loadtxt(pjoin(MDMDIR, 'ExpData', filename), ndmin=2)
        expected_columns = {'hess2026': 2, 'fermi15': 3, 'foster': 4}[dataset]
        if (table.shape[0] < 2 or table.shape[1] != expected_columns or
                not np.all(np.isfinite(table)) or np.any(table <= 0.) or
                np.any(np.diff(table[:, 0]) <= 0.)):
            raise ValueError('Invalid gamma-line table: %s' % filename)
        self.energies = table[:, 0]
        self.rho_sun = rho_sun
        self.dataset = dataset
        inner_radius = 0.

        if dataset == 'hess2026':
            self.rho_reference = 0.39
            profile = PROFILES.Einasto(r_s=20., alpha=0.17, rho_sun=self.rho_reference, r_sun=8.178)
            radius = 3.
            inner_radius = 0.5
            self.roi_description = ('IGS: 25 masked ON/OFF annuli from 0.5 to 3 deg in 0.1 deg steps. '
                                    'Einasto, alpha=0.17, r_s=20 kpc, r_sun=8.178 kpc.')
            # The supplement quotes sigma/E, whereas MadDM peaks use FWHM/E.
            self.fwhm_fraction = np.full_like(self.energies, 0.10 * self.gauss_fwhm)
            limit = table[:, 1]
        else:
            contracted = dataset == 'foster' and foster_profile == 'contracted_nfw'
            gamma = 1.25 if contracted else 1.
            self.rho_reference = 0.4
            profile = PROFILES.NFW(r_s=20., gamma=gamma, rho_sun=self.rho_reference, r_sun=8.5)
            if dataset == 'foster':
                radius = 30.
                self.roi_description = ('R30: 30 one-degree annuli with the published profile-dependent '
                                        'Galactic-plane mask. NFW, gamma=%.2f, r_s=20 kpc, r_sun=8.5 kpc.' % gamma)
                self.fwhm_fraction = table[:, 3]
            else:
                radius = 41.
                self.roi_description = ('ROI41: inner 41 deg, excluding |b| < 5 deg at |l| > 6 deg '
                                        'and using 4FGL-DR2 source masks. NFW, r_s=20 kpc, r_sun=8.5 kpc.')
                self.fwhm_fraction = table[:, 2]
            limit = table[:, 2 if contracted else 1]

        self.log_energies = np.log(self.energies)
        self.log_limits = np.log(limit)
        self.roi = radius
        roi_list = RegionOfInterestList([
            RegionOfInterest(radius, profile, name, mask_inner_amplitude=inner_radius),
        ])
        super(PublishedGammaLineExperiment, self).__init__(
            name, self.fractional_resolution, (self.energies[0], self.energies[-1]),
            roi_list, majorana_dirac_factor, arxiv_number=arxiv)

    def fractional_resolution(self, energy):
        return np.interp(np.log(energy), self.log_energies, self.fwhm_fraction)

    def get_J(self, roi, profile):
        # The published cross section already accounts for the masked spatial fit.
        return None

    def check_profile(self, roi, profile):
        return True, ""

    def peak_strength(self, mdm, sigmav, jfact, is_aa):
        # Peak.flux is the integrated peak weight. Here it is the cross section
        # of a two-photon line at mdm with the same photon yield.
        return (1. if is_aa else 0.5) * sigmav / self.majorana_dirac_factor

    def reference_limit(self, energy):
        if not self.energies[0] <= energy <= self.energies[-1]:
            return -1.
        limit = np.exp(np.interp(np.log(energy), self.log_energies, self.log_limits))
        return limit * (self.rho_reference / self.rho_sun)**2

    def peak_limit_energy(self, peak, mdm):
        # H.E.S.S. IGS publishes the unresolved gamma-gamma + gamma-Z
        # convention at m_chi. A pure gamma-Z line still uses its true energy.
        if self.dataset == 'hess2026':
            channels = {frozenset(channel.split('.')) for channel in peak.label.split('+')}
            if channels == {frozenset(('22',)), frozenset(('22', '23'))}:
                return mdm
        return peak.e_peak

    def get_peak_ul(self, peak, mdm, roi, id_constraints):
        energy = self.peak_limit_energy(peak, mdm)
        limit = self.reference_limit(energy)
        return limit * (mdm / energy)**2 if limit > 0. else -1.

    def get_sigmav_ul(self, e_peak, roi, profile, id_constraints, is_aa):
        limit = self.reference_limit(e_peak)
        if limit <= 0.:
            return np.inf
        return limit * (1. if is_aa else 2.) * self.majorana_dirac_factor


class GammaLineExperimentsList(object):
    ''' Handle the GammaLineExperiments lists: automatically excludes the hidden experiments when iterating.
        Contains also a list with the ROI to analyse during this run.
    '''
    def __init__(self):
        self._experiments = []
        self._rois_to_analyse = []

    def append(self, experiment, roi_to_analyse):
        if not isinstance(experiment, GammaLineExperiment):
            raise ValueError("Only objects of type GammaLineExperiment can be appended to GammaLineExperimentsList.")
        self._experiments.append(experiment)
        self._rois_to_analyse.append(roi_to_analyse)

    def discard_hidden(self):
        return [exp for exp in self._experiments if not exp.hidden]

    def __iter__(self):
        return iter(self.discard_hidden())

    def iternames(self):
        return iter([exp.get_name() for exp in self])

    def iterrois(self):
        return iter([roi for roi, exp in zip(self._rois_to_analyse, self._experiments) if not exp.hidden])

    def __str__(self):
        return '[' + ', '.join([str(exp) for exp in self]) + ']'

    def __getitem__(self, index):
        return self.discard_hidden()[index]

    def __len__(self):
        return len(self.discard_hidden())

    def __copy__(self):
        cls_ = self.__class__
        newobj = cls_.__new__(cls_)
        newobj.__dict__.update(self.__dict__)
        return newobj

    def __deepcopy__(self, memo):
        cls_ = self.__class__
        newobj = cls_.__new__(cls_)
        memo[id(self)] = newobj
        for k, v in self.__dict__.items():
            setattr(newobj, k, deepcopy(v, memo))
        return newobj

class Fermi2015GammaLineLikelihood(object):
    ''' this class holds the functionality to compute the likelihood and the p-value for some ROI of the Fermi-LAT gamma-line 2015 analysis (arXiv: 1506.00013) 
        likelihoods were kindly provided by Alessandro Cuoco, who obtain them for R3 and R16 in an approximate way (see 1603.08228 for reference)
    '''
    def __init__(self, experiment):
        self.experiment = experiment

    def get_energy_bin(self, mdm, energy_means):
        ''' find the energy bin, by minimising abs(E_i - m) and returns the index '''
        if mdm < energy_means[0] or mdm > energy_means[-1]:
            logger.warning("Dark matter mass is out of the range allowed")
            return None # something
        this_bin = -1
        delta = -1
        for i_bin, e in enumerate(energy_means):
            if np.abs(e - mdm) < delta or this_bin == -1:
                delta = np.abs(e - mdm)
                this_bin = i_bin
        return this_bin

    def loglike_linear(self, flux, A):
        return A * flux

    def loglike_parabolic(self, flux, x_zero, sigma):
        ''' set loglike = 0 for flux < x_zero in order to avoid non-zero loglike for flux = 0 (and likelihood depending on mass in that case) '''
        return np.power(flux - x_zero, 2) / np.power(sigma, 2) if flux >= x_zero else 0.

    def loglike(self, peak, roi, profile):
        ''' returns the -2*log(like) evaluated at the flux, for a certain ROI (in degrees) '''
        try:
            like_file = self.experiment.roi_list[roi].likelihood
        except KeyError:
            raise ValueError("ROI of amplitude %f is not allowed, ignore likelihood computation" % roi)
        if like_file is None:
            raise IOError("No likelihood file available for ROI of amplitude %f." % roi)
        energy, _, x_zero, sigma = like_file[:4]
        this_bin = self.get_energy_bin(mdm = peak.e_peak, energy_means = energy)
        if not this_bin:
            # out of mass range
            return -1.
        if sigma[this_bin] == 0.:
            logger.debug("loglike ROI %d: Linear: m = %.3e, x_zero = %.3e, flux = %.3e" % (roi, peak.e_peak, x_zero[this_bin], peak.flux))
            return self.loglike_linear(flux = peak.flux, A = x_zero[this_bin])
        else:
            logger.debug("loglike ROI %d: Parabolic: m = %.3e, x_zero = %.3e, sigma = %.3e, flux = %.3e" % (roi, peak.e_peak, x_zero[this_bin], sigma[this_bin], peak.flux))
            return self.loglike_parabolic(flux = peak.flux, x_zero = x_zero[this_bin], sigma = sigma[this_bin])

    def compute_pvalue(self, peak, roi, profile):
        ''' compute the p-value assuming as null hypothesis the absence of signal (flux = 0), it assumes the chi-square distribution with one degree of freedom '''
        try:
            loglike_h1 = self.loglike(peak, roi, profile)
            loglike_h0 = self.loglike(GammaLineSpectrum.Peak(label = peak.label + '_H0', e_peak = peak.e_peak, full_width_half_max = peak.fwhm, shape = lambda e: 0., flux = 0.), roi, profile)
        except (ValueError, IOError):
            logger.warning("Error during likelihood computation, will not compute p-value.")
            return -1
        return 1 - gammainc(0.5, (loglike_h1 - loglike_h0)/2.) # loglike already have -2 factor


class GammaLineSpectrum(object):
    ''' class to handle gamma line spectra, peaks, peaks merging, fluxes 
        the spectrum is the flux spectrum, not gamma only, because experiments measure fluxes
        so we need to multiply the energy peak (approximately gaussian) for <sigma v>
    '''
    FWHM_MERGED_FRAC = 1.5 # coefficient to multiply to the FWHM after having done all the possible merging: it expresses the maximum fraction of FWHM (with respect to the experiment's one) allowed for the merged line to be considered a line
    ERROR_TEST = collections.OrderedDict([ # order the error function in the order of testing, errors are concatenated as strings
        ('1', 'not_a_line'),
        ('2', 'not_enough_separated')
    ])

    class Peak(object):
        ''' class to handle gamma peaks in the spectrum '''
        def __init__(self, label, e_peak, full_width_half_max, shape, flux):
            self.label   = label # the label associated to the peak i.e. the final state particles in pdg
            self.e_peak  = e_peak
            self.fwhm    = full_width_half_max
            self.flux    = flux
            self.flux_UL = __infty__
            self._shape  = shape
            self.error   = []

        def set_error(self, code_error):
            self.error.append(code_error)
        
        def get_error_num(self):
            return int("".join(self.error)) if len(self.error) != 0 else 0

        def __call__(self, energy):
            return self._shape(energy)

        def __eq__(self, other):
            ''' equality is guaranteed if the final state (aka the label) is the same '''
            assert isinstance(other, GammaLineSpectrum.Peak)
            return self.label == other.label

        def __ne__(self, other):
            return not self.__eq__(other)

        def __add__(self, other):
            assert isinstance(other, GammaLineSpectrum.Peak)
            label      = "%s+%s" % (self.label, other.label) # new label made of the sum of the various final states that have been merged.
            shape      = lambda e: self(e) + other(e)
            min_result = minimize_scalar(lambda e: - shape(e), method = 'bounded', bounds = tuple(sorted([self.e_peak, other.e_peak])))
            e_peak     = min_result.x
            max_value  = - min_result.fun
            max_fwhm   = self.fwhm + other.fwhm # in order to be sure that f(a) and f(b) have different sign, use the sum of the fwhms to find b from a
            fwhm       = np.abs(bisect(lambda e: shape(e) - max_value/2., a = min_result.x, b = min_result.x - max_fwhm) - bisect(lambda e: shape(e) - max_value/2., a = min_result.x, b = min_result.x + max_fwhm))
            return GammaLineSpectrum.Peak(
                label               = label, 
                e_peak              = e_peak, 
                full_width_half_max = fwhm, 
                shape               = shape,
                flux                = self.flux + other.flux
            )

        def __sub__(self, other):
            assert isinstance(other, GammaLineSpectrum.Peak)
            return self.e_peak - other.e_peak

        def __lt__(self, other):
            assert isinstance(other, GammaLineSpectrum.Peak) or isinstance(other, float) or isinstance(other, int)
            if isinstance(other, GammaLineSpectrum.Peak):
                return self.e_peak < other.e_peak
            if isinstance(other, float) or isinstance(other, int):
                return self.e_peak < other

        def __gt__(self, other):
            assert isinstance(other, GammaLineSpectrum.Peak) or isinstance(other, float) or isinstance(other, int)
            if isinstance(other, GammaLineSpectrum.Peak):
                return self.e_peak > other.e_peak
            elif isinstance(other, float) or isinstance(other, int):
                return self.e_peak > other

        def __le__(self, other):
            return self.__gt__(other)

        def __ge__(self, other):
            return self.__lt__(other)

        def __str__(self):
            return "Peak %(label)s (e_peak = %(e_peak).3e GeV, fwhm = %(fwhm).3e GeV" % vars(self) + ", flux = %.3e cm^-2 s^-1)" % self.flux

        def __copy__(self):
            cls_ = self.__class__
            newobj = cls_.__new__(cls_)
            newobj.__dict__.update(self.__dict__)
            return newobj

        def __deepcopy__(self, memo):
            cls_ = self.__class__
            newobj = cls_.__new__(cls_)
            memo[id(self)] = newobj
            for k, v in self.__dict__.items():
                setattr(newobj, k, deepcopy(v, memo))
            return newobj
    #######################################################

    def __init__(self, line_exp, pdg_particle_map, param_card, n_fwhm_separation, peak_height_factor):
        self.pdg_particle_map = pdg_particle_map
        self.param_card       = param_card
        self.mass_dict        = {}
        for p in pdg_particle_map.keys():
            try:
                self.mass_dict["%s" % p] = param_card.get_value("mass", abs(int(p)))
            except KeyError:
                continue
        self.line_exp           = line_exp
        self.spectrum           = []
        self.n_fwhm_separation  = n_fwhm_separation
        self.peak_height_factor = peak_height_factor

    def __iter__(self):
        return iter(self.spectrum)

    def __str__(self):
        return '[' + ', '.join([str(peak) for peak in self.spectrum]) + ']'

    def __getitem__(self, index):
        return self.spectrum[index]

    def __len__(self):
        return len(self.spectrum)

    def __copy__(self):
        cls_ = self.__class__
        newobj = cls_.__new__(cls_)
        newobj.__dict__.update(self.__dict__)
        return newobj

    def __deepcopy__(self, memo):
        cls_ = self.__class__
        newobj = cls_.__new__(cls_)
        memo[id(self)] = newobj
        for k, v in self.__dict__.items():
            setattr(newobj, k, deepcopy(v, memo))
        return newobj

    def append(self, element):
        assert isinstance(element, GammaLineSpectrum.Peak)
        return self.spectrum.append(element)

    def index(self, element):
        assert isinstance(element, GammaLineSpectrum.Peak)
        return self.spectrum.index(element)

    def sort(self, reverse = False, key = lambda item: item.e_peak):
        self.spectrum.sort(reverse = reverse, key = key)

    def e_peak_two_body(self, mdm, mx):
        ''' find energy of the peak for final state ax, with x = a, z, h '''
        return mdm * (1. - np.power(mx/2./mdm, 2))

    def e_peak_three_body(self, mdm, mx):
        pass # for future implementations

    def sigma(self, full_width_half_max):
        ''' standard deviation of a gaussian from a full width at half maximum '''
        return full_width_half_max/2/np.sqrt(2*np.log(2))

    def gaussian_spectra(self, e_peak, full_width_half_max, flux):
        ''' line spectrum with energy resolution (gaussian shape), the coeff depends on the final state (2 for aa, 1 for others).
            the normalization factor of the gaussian = 1, so that the shape computed at the e_peak is the flux.
        '''
        return lambda energy: flux * np.exp(-0.5 * np.power((energy-e_peak)/self.sigma(full_width_half_max), 2)) / (np.sqrt(2 * np.pi) * self.sigma(full_width_half_max))

    def find_lines(self, mdm, computed_sigmav, jfact):
        ''' find lines peaks, FWHM and shape of the spectrum. Append Peak objects with key final_state and _peak, _FWHM, _shape '''
        for fs, sigmav in computed_sigmav.items():
            particles = self.pdg_particle_map.find_particles(fs)
            # it's a gamma spectrum, so remove one 22 and get the other particles
            particles.remove('22')
            particles = list(set(particles))
            if len(particles) == 1:
                mx        = self.mass_dict[particles[0]]
                e_peak_fs = self.e_peak_two_body(mdm, mx)
            elif len(particles) == 2:
                # for future implementations
                raise Exception("Only 2-body final states at the moment, sorry, not '%s'" % self.pdg_particle_map.format_particles(fs))
            else:
                raise Exception("Can analyze only 2-body and 3-body final states, not '%s'" % self.pdg_particle_map.format_particles(fs))
            if e_peak_fs <= 0.:
                continue # exclude negative energy peaks, meaning of a forbidden process
            fwhm_fs  = self.line_exp.energy_resolution(e_peak_fs) * e_peak_fs
            flux     = self.line_exp.peak_strength(mdm, sigmav, jfact, is_aa = fs == '22.22')
            shape_fs = self.gaussian_spectra(e_peak = e_peak_fs, full_width_half_max = fwhm_fs, flux = flux)
            self.append(GammaLineSpectrum.Peak(
                label               = fs,
                e_peak              = e_peak_fs,
                full_width_half_max = fwhm_fs,
                shape               = shape_fs,
                flux                = flux
            ))
        logger.debug(self)
        return self

    def merge_lines(self):
        ''' returns the final spectrum, made of merged lines '''
        comparisons = {}
        for peak_1 in self:
            for peak_2 in self[self.index(peak_1)+1:]:
                diff_energies = np.abs(peak_1 - peak_2)
                # this is a tuple: for each couple the first term is a tuple containing the peaks to sum, the second is a boolean to indicate if they can be merged and the third is a quantity to be used to decide among more couples which one should be merged first.
                # comparisons["%s--%s" % (peak_1.label, peak_2.label)] = ((peak_1, peak_2), diff_energies < peak_1.fwhm and diff_energies < peak_2.fwhm, np.amin([diff_energies - peak_1.fwhm, diff_energies - peak_2.fwhm]))# check with difference, but probably it's better to have the ratio
                discriminant = diff_energies / np.amin([peak_1.fwhm, peak_2.fwhm])
                comparisons["%s--%s" % (peak_1.label, peak_2.label)] = (
                    (peak_1, peak_2), discriminant < self.line_exp.merge_separation, discriminant)
        # check if the couples which can be merged haven't got any common final state: in case, take the case for which the third term of the tuple is minimum.
        lines_to_merge = {} # dict containing a label of the peaks to be merged 'label_1--label_2' a tuple with the actual peaks
        # order the dictionary according to the differences between the signals peaks and each FWHM:
        # in this way we start our analysis from the very minimum and we can drop the other final states which may be merged because this value is certainly higher.
        comparisons = collections.OrderedDict(sorted(list(comparisons.items()), key = lambda item: item[1][2]))
        for comp_lines, (peaks_to_sum, merging_condition, discriminant) in comparisons.items():
            if not merging_condition or any(l in lm for l in comp_lines.split('--') for lm in lines_to_merge.keys()):
                continue
            lines_to_merge[comp_lines] = peaks_to_sum
        # the lines_to_merge list contains the labels of the lines to be merged.
        new_spectrum = [peaks_to_sum[0] + peaks_to_sum[1] for peaks_to_sum in lines_to_merge.values()]
        for peak in self.spectrum:
            # update the final spectrum with the missing lines which have not been merged
            if any(peak.label in lm for lm in lines_to_merge.keys()):
                continue
            new_spectrum.append(peak)
        if len(lines_to_merge) == 0:
            # nothing has been merged, so check if the peaks are inside one FWHM from the detection range, otherwise drop them.
            self.spectrum = [peak for peak in new_spectrum if peak > self.line_exp.detection_range[0] - peak.fwhm/2. and peak < self.line_exp.detection_range[1] + peak.fwhm/2.]
            logger.debug(self)
            return self
        else:
            # something has been merged, so check if we can merge something more in the new spectrum.
            self.spectrum[:] = new_spectrum
            return self.merge_lines()

    def test_for_errors(self):
        ''' check if there are errors related to the peaks '''
        for code, error_name in self.ERROR_TEST.items():
            for peak in self.spectrum:
                if getattr(self, "error__" + error_name).__call__(peak):
                    peak.set_error(code)

    def error__not_a_line(self, peak):
        ''' check if the FWHM of each peak is compatible with the experimental one at that energy peak '''
        return peak.fwhm > self.line_exp.energy_resolution(peak.e_peak) * peak.e_peak * self.FWHM_MERGED_FRAC

    def error__not_enough_separated(self, peak):
        # check for incompatible errors (peaks with those errors should not be tested)
        if any(code in peak.error for code in ['1']):
            return False
        min_separation = self.n_fwhm_separation * peak.fwhm
        test_spectrum  = np.array([p for p in self if p != peak])
        # find neighbourhood of the peak
        get_e_peak     = lambda a_peak: a_peak.e_peak
        energy_peaks   = np.array(list(map(get_e_peak, test_spectrum)))
        condition      = np.logical_and(energy_peaks < peak.e_peak + min_separation, energy_peaks > peak.e_peak - min_separation)
        neighbourhood  = test_spectrum[condition]
        # check: if it is alone, then return False
        if len(neighbourhood) == 0:
            return False # no peaks too close
        # check the ratio flux/flux_UL of the peak with respect each other peak in the neighbourhood
        get_height = lambda a_peak: a_peak.flux/a_peak.flux_UL
        height_peaks = np.array(list(map(get_height, neighbourhood)))
        # height_peaks elements are of the order of 1e-10 -- 1e-30, so they can be considered zero if less than 1e-200 let's say
        if any(height_peaks < 1e-200): # An unavailable limit precludes a comparison of the normalized peaks.
            logger.warning("A neighboring line has no usable limit or negligible normalized strength. Treating the peaks as overlapping.")
            return True # because that means peaks are too close to each other, but none of them is clearly higher
        this_peak_height = peak.flux/peak.flux_UL
        # what we do is to compare the ratios between the flux and the upper limit on the flux
        if all(height_peaks < this_peak_height/self.peak_height_factor):
            return False # in case the peak is clearly higher than the others, then no error because it can be considered separated!
        return True


# PDG-particle map
class PDGParticleMap(dict):
    ''' builds a map {pdg : particle label} and allows lookup of pdg/particle '''
    def __init__(self, *args, **kwargs):
        super(PDGParticleMap, self).__init__(*args)
        model = kwargs.get('model', None)
        if model:
            self.set_model_map(model)

    def set_model_map(self, model):
        for pdg_code, particle in (model.get('particle_dict')).items():
            self[str(pdg_code)] = particle.get_name() 

    def get_pdg(self, particle):
        ''' if 'particle' is a pdg_code itself inside the self dictionary, then return it,
            otherwise obtain the pdg_code from the particle label.
        '''
        if particle in list(self.keys()):
            return int(particle)
        this_pdg = [pdg for pdg, name in (self).items() if name == particle]
        if len(this_pdg) == 0:
            # check if it is a multiparticle
            raise ValueError("No particle '%s' in the model." % particle)
        elif len(this_pdg) > 1:
            logger.warning("Particle '%s' has multiple pdg codes in this model, please check the model." % particle)
        return int(this_pdg[0])

    def __getitem__(self, pdg):
        try:
            return super(PDGParticleMap, self).__getitem__(str(pdg))
        except KeyError:
            logger.error("No PDG code '%d' in the model, please check the model." % pdg)
            return '?'

    def find_particles(self, string):
        ''' find all particles pdg of the form (pdg) in a string and return a list of them '''
        matches = re.findall(r"-?\d+", string)
        return matches

    def format_particles(self, string):
        ''' given a string with pdg codes, substitutes them with the particle labels
            finds pdg codes with a regex expression, builds a set of unique codes, substitutes
        '''
        pdg_list = set(self.find_particles(string))
        for pdg in pdg_list:
            string = string.replace(str(pdg), self[pdg])
        return string

    def format_process(self, string):
        ''' From the string written with pdgs and symbols to a nice string with particles:
            52.52>6.-6,(-6>-24.-5,(-24>11.-12)),(6>2.-1.5)
            becomes: n1 n1 > t t~, (t~ > w- b~, (w- > e- ve~)), (t > u d~ b)
        '''
        return re.sub(r"-?\d+", lambda s: self[s.group(0)], string).replace(">", " > ").replace(".", " ").replace(",", ", ")

    def format_process_readable(self, string):
        ''' From the string written with pdgs and symbols to a raw readable string:
            52.52>6.-6,(-6>-24.-5,(-24>11.-12)),(6>2.-1.5)
            becomes: n1n1_ttx_tx_wm_bx_w_em_vex_t_udxb
        '''
        return re.sub(r"-?\d+", lambda s: self[s.group(0)], string)\
            .replace(">", "_")\
            .replace(",", "_")\
            .replace(".", "")\
            .replace("(", "")\
            .replace(")", "")\
            .replace("+", "p")\
            .replace("-", "m")\
            .replace("~", "x")

class StrProcess(object):
    ''' Class to handle processes names
        In principle it could be used as key is a dictionary, becuase it has
        both the __hash__ and __eq__ methods implemented.
    '''
    def __init__(self, string_human_friendly, processes_names_map):
        self.processes_names_map = processes_names_map
        self.human_friendly = string_human_friendly
        self._particles_pdg, self.initial_states, self.final_states = self._process()

    def __hash__(self):
        return self.human_friendly

    def __str__(self):
        return str(self._particles_pdg)

    def __eq__(self, other):
        if not isinstance(other, StrProcess):
            raise NotImplementedError
        return self.human_friendly == other.human_friendly

    def _process(self):
        particles_pdg = {}
        initial_states = []
        final_states = []
        try:
            parsing_friendly = self.processes_names_map[self.human_friendly]
        except KeyError:
            logger.warning("The process %s does not have a descrition with pdg final states" % self.human_friendly)
            return particles_pdg, initial_states, final_states
        particles_pdg.update(self._extract_particles(parsing_friendly))
        initial_states.extend(particles_pdg["initial_states"])
        final_states.extend(self._extract_final_states(particles_pdg))
        return particles_pdg, initial_states, final_states

    def _match_nested_parentheses(self, text):
        ''' To be substituted with a recursive regex from Python 3 on '''
        stack = []
        matches = []
        for i, char in enumerate(text):
            if char == '(':
                stack.append(i)
            elif char == ')':
                if stack:
                    start = stack.pop()
                    matches.append(text[start:i+1])
        return matches

    def _extract_particles(self, parsing_friendly_string):
        process_pdg = {}
        hard_process = parsing_friendly_string.split(",", 1)[0]
        # decay_chains = re.findall(r"\((?:[^()]|(?R))+\)", hard_process)
        decay_chains = self._match_nested_parentheses(hard_process)
        ini_s, fin_s = map(lambda part_s: re.findall(r"-?\d+", part_s), hard_process.split(">"))
        process_pdg["initial_states"] = ini_s
        process_pdg["final_states"] = fin_s
        process_pdg["decay_chains"] = list(map(
            lambda item: self._extract_particles(item[1:-1]),
            decay_chains
        ))
        return process_pdg

    def in_initial_states(self, pdg):
        return str(pdg) in self.initial_states

    def in_final_states(self, pdg):
        return str(pdg) in self.final_states

    def _extract_final_states(self, processes_list):
        final_states = processes_list["final_states"]
        if processes_list["decay_chains"]:
            to_substitute = []
            for decay_chain in processes_list["decay_chains"]:
                ini_s = decay_chain["initial_states"][0]
                to_substitute.append(final_states.count(ini_s))
                final_states = list(filter(lambda item: item != ini_s, final_states))
            # Do 2 different loop because in one we simply collect the number of occurrences
            # of a certain particle, removing it from the final state, while in the other
            # we add the new final states
            # If we would do only one loop, then it could happen that in the first loop we
            # add new final states that could by coincidence be particles to substitute in the
            # next decay chains, which is not what we want to obtain.
            for n_to_sub, decay_chain in zip(to_substitute, processes_list["decay_chains"]):
                new_final_states = self._extract_final_states(processes_list["decay_chains"])
                final_states.extend(n_to_sub * new_final_states)
        return final_states

    #


class bcolors:
    HEADER = '\033[95m'
    OKBLUE = '\033[94m'
    GRAY = '\033[90m'
    OKGREEN = '\033[92m'
    WARNING = '\033[93m'
    FAIL = '\033[91m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'
    UNDERLINE = '\033[4m'

#Conversion from GeV^-2 to pb etc.
GeV2pb = 3.894E8
pb2cm2  = 1.00E-36
cm22pb  = 1.00E36
pb2cm3 = 2.99E-26

def secure_float_f77(d):
    try:
        return float(d)
    except ValueError:
        m=re.search(r'''([+-]?[\d.]*)([+-]\d*)''', d)
        if m:
            return float(m.group(1))*10**(float(m.group(2)))
        raise


#===============================================================================
# CommonRunCmd
#===============================================================================
class MADDMRunCmd(cmd.CmdShell):
    
    intro_banner=\
  "            ====================================================\n"+\
  "            |                  "+bcolors.OKBLUE+"  MadDM v3.3                     "+bcolors.ENDC+"|\n"\
  "            ====================================================\n"+\
  "                                                                               \n"+\
  "                #########                                                        \n"+\
  "             ###\\\\####//#####              Launchpad:  launchpad.net/maddm      \n"+\
  "           ######\\\\##//########                                              \n"+\
  "          ########\\\\//###########                     "+bcolors.FAIL+"arXiv:1308.4955        \n"+bcolors.ENDC+\
  "         #########//\\\\############                    "+bcolors.FAIL+"arXiv:1505.04190       \n"+bcolors.ENDC+\
  "        #########//##\\\\############                   "+bcolors.FAIL+"arXiv:1804.00044        \n"+bcolors.ENDC+\
  "       ########//#####\\\\###########                   "+bcolors.FAIL+"arXiv:2107.04598        \n"+bcolors.ENDC+\
  "       ######################### ## ___________________________________________\n"+\
  "       ####################### 0  # "+bcolors.OKGREEN+" _     _               _  _____   _     _  \n"+bcolors.ENDC+\
  "       #############   0  ###    ## "+bcolors.OKGREEN+"| \\   / |   ___    ___|| | ___ \\ | \\   / | \n"+bcolors.ENDC+\
  "       ##############    #########  "+bcolors.OKGREEN+"||\\\\ //|| / __ |  / __ | ||   || ||\\\\ //|| \n"+bcolors.ENDC+\
  "        ##########################  "+bcolors.OKGREEN+"||  \\V  || ||__||  ||__|| ||___|| ||  \\V  || \n"+bcolors.ENDC+\
  "         ###################   ##   "+bcolors.OKGREEN+"||     || \\_____\\ \\____| |_____/ ||     || \n"+bcolors.ENDC+\
  "          ############       ###    ___________________________________________\n"+\
  "           ##########    ######                                                 \n"+\
  "             ################                                                   \n"+\
  "                 ########                                                       \n"+\
  "                                                                                    \n"+\
  "            Need to learn? -> type tutorial                               \n"+\
  "                                                                                    \n"+\
  "            ====================================================\n"+\
  "            |           "+bcolors.OKBLUE+" A MadGraph5_aMC@NLO plugin.            "+bcolors.ENDC+"|\n"\
  "            ====================================================\n"+\
  ""  
    
    
    def __init__(self, dir_path, options, *args, **opts):
        """common"""
  
        self.in_scan_mode = False # please modify this value only with "with" statement
        cmd.Cmd.__init__(self, *args, **opts)
        self.options = options
        # Interactive setup belongs to the main interface, before Pythia8 or
        # child construction. Direct API callers receive an actionable error.
        data_install.ensure_python_requirements(ask=None)
        load_numerical_dependencies()
        # Define current MadEvent directory
        if dir_path is None and not MG5MODE:
            dir_path = root_path

        self.dir_path = dir_path
        self.indirect_directories = dict(list(zip(['Indirect_tree_cont', 'Indirect_tree_line', 'Indirect_LI_cont', 'Indirect_LI_line'], list(map(os.path.isdir, [pjoin(dir_path, 'Indirect_tree_cont'), pjoin(dir_path, 'Indirect_tree_line'), pjoin(dir_path, 'Indirect_LI_cont'), pjoin(dir_path, 'Indirect_LI_line')])))))
        self.indirect_directories_cross_section_contribution = dict(list(zip(['Indirect_tree_cont', 'Indirect_tree_line', 'Indirect_LI_cont', 'Indirect_LI_line'], [0., 0., 0., 0.])))
        self.param_card_iterator = [] #a placeholder containing a generator of paramcard for scanning
        
        # Define self.proc_characteristics (set of information related to the
        # directory status
        self.get_characteristics()

        self._two2twoLO = False # is set in ask_run_configuration
        self._dNdE_setup = False #If true, this flag allows the code to skip loading and caldulating dNdE
        #self._fit_parameters= []

        self._run_couplings = False

        #A shared param card object to the interface.
        #All parts of the code should read this card.
        #Set at the beginning of launch()
        self.param_card = None

        self.multinest_running = False
        self.auto_width = set() # keep track of width set on Auto

        self.pdg_particle_map = PDGParticleMap(self.proc_characteristics['pdg_particle_map'].items())
        self.str_processes = {}

        self.limits = ExpConstraints()
        self._dme_skipped_reported = set()  # (target, reason) of the DM-electron targets skipped, reported once
        self._dd_mediator_warned = set()  # warnings issued once per session (check_dd_mediators, SHM_wLMC in MW annihilation)
        self.vave_indirect_cont_range = (3e-6, 1.4e-4)
        self.vave_indirect_line_range = (5e-4, 1e-3) # about 180--300 km/s
        self.options = options
        self.line_experiments = GammaLineExperimentsList()

        self.Spectra = Spectra()
        self.Fermi = None  # Load dwarf likelihoods only if their analysis is enabled.
        self.MadDM_version = '3.3'

        self.processes_names_map = self.proc_characteristics['processes_names_map']

    def preloop(self,*args,**opts):
        super(Indirect_Cmd,self).preloop(*args,**opts)
        self.prompt = 'Maddm:%s' % self.prompt 
    
    def get_characteristics(self, path=None):
        """reads the proc_characteristics file and initialises the correspondant
        dictionary"""
        
        if not path:
            path = os.path.join(self.dir_path, 'matrix_elements', 'proc_characteristics')
        
        self.proc_characteristics = MGoutput.MADDMProcCharacteristic(path)
        return self.proc_characteristics

    def check_param_card(self, path, run=True):
        """
        1) Check that no scan parameters are present
        2) Check that all the width are defined in the param_card.
        - If a scan parameter is defined. create the iterator and recall this function 
          on the first element.
        - If some widths are set on 'Auto', call the computation tools.
        - keep track of the width of auto if some present"""
        
        pattern_scan = re.compile(r'''^(decay)?[\s\d]*scan''', re.I+re.M)  
        pattern_width = re.compile(r'''decay\s+(\+?\-?\d+)\s+auto(@NLO|)''',re.I)
        text = open(path).read()
               
        if pattern_scan.search(text):
            if not isinstance(self, cmd.CmdShell):
                # we are in web mode => forbid scan due to security risk
                raise Exception("Scans are not allowed in web mode")
            # at least one scan parameter found. create an iterator to go trough the cards
            main_card = scan_parameters.make_scan_iterator(
                param_card_mod, text, pjoin(self.dir_path, 'Cards', 'ident_card.dat'))
            self.param_card_iterator = main_card
            first_card = main_card.next(autostart=True)
            first_card.write(path)
            return self.check_param_card(path, run)
        
        # Relations belong to the scan iterator, including a one-point scan.
        remaining_links = scan_parameters.ParameterLinks(param_card_mod.ParamCard(text),
            pjoin(self.dir_path, 'Cards', 'ident_card.dat'))
        if remaining_links.rules:
            raise scan_parameters.ParameterExpressionError(
                'Linked inputs require a scan entry. Use scan1:[value] for a single benchmark.')
        pdg_info = pattern_width.findall(text)
        if pdg_info:
            pdg = [pdg for pdg,nlo in pdg_info]
            self.auto_width = set(pdg)
            if run:
                if not self.in_scan_mode:
                    logger.info('Computing the width set on auto in the param_card.dat')
                has_nlo = any(nlo.lower()=="@nlo" for _,nlo in pdg_info)
                if not has_nlo:
                    self.do_compute_widths('%s --path=%s' % (' '.join(pdg), path))
                    #self.run_mg5(['compute_widths %s --path=%s' % (' '.join(pdg), path)])
                else:
                    self.run_mg5(['compute_widths %s --path=%s --nlo' % (' '.join(pdg), path)])
            else:
                logger.info('''Some widths are on Auto in the card.
    Those will be computed as soon as you have finish editing the cards.
    If you want to force the computation right now and re-edit
    the cards afterwards, you can type \"compute_widths\".''')

    def do_compute_widths(self, line):
                
        if self.maddm_card['only_two_body_decays']:
            line = ' --body_decay=2 ' + line
        #return self.run_mg5(['compute_widths --body_decay=2 ' + line])
        if not hasattr(self, 'mg5'):
            return self.run_mg5(['compute_widths ' + line])
        elif not hasattr(self.mg5, '_curr_model'):
            return self.run_mg5(['compute_widths ' + line])
        else:
            self.mg5.do_compute_widths(line, model=self.mg5._curr_model)#, decaymodel=self.mg5._curr_decaymodel)
    
    def help_compute_widths(self, line):
        
        return self.run_mg5([' help compute_widths ' + line])    


    ############################################################################
    def run_mg5(self, commands, model=None):
        """ """
        
        if not hasattr(self, 'mg5'):
            if self.mother:
                self.mg5 = self.mother
            else:
                import madgraph.interface.master_interface as master_interface
                self.mg5  = master_interface.MasterCmd()

        if not commands:
            return

        if not model:
            model = self.proc_characteristics['model']
        if  not self.mg5._curr_model or\
                     self.mg5._curr_model.get('modelpath+restriction') != model:
            self.mg5.do_import('model %s ' % model)

        
        for line in commands:
            self.mg5.exec_cmd(line, errorhandling=False, printcmd=False, 
                              precmd=False, postcmd=False, child=False)
            
    ############################################################################
    def rapidd_modulation_kwargs(self):
        """Annual-modulation arguments of the RAPIDD DDrate_save / DDrate_electron_save from the
        maddm_card (direct_modulation, day_bins; vEarth_mod is read from the card by RAPIDD).
        The spectra of the single time bins are not saved and the halo loop is silent."""
        return dict(modulation=bool(self.maddm_card['direct_modulation']), day_bins=int(self.maddm_card['day_bins']),
                    save_rates_per_bin=False, verbose=False)

    def dme_counts(self, mdm):
        """{E: counts} of the DM-electron references (DME_EXPERIMENTS: 'XENONnT_2026', 'DAMICM', 'DS50'; the fogs
        'fog_Xe', 'fog_Si', 'fog_Ar'): 'model' = N_model, the rate of the model of the target (self._dme_model_rates,
        computed with the rhoDM and the halo of the card) in the window of the reference at rho = 0.3 GeV/cm^3,
        'ref_per_sigma' = {'e': N_ref/sigma of the RAPIDD table at mdm}, 'limits' = ('e',); None without the rate of
        the target (no DM-electron process, or silicon with couplings that need W_2 ... W_5)"""
        from rapidd.references import reference_table, window_counts
        rates = getattr(self, '_dme_model_rates', None) or {}
        factor = 0.3 / self.maddm_card['rhoDM']
        refs = [(exp, ref, target) for exp, (_, ref, target) in DME_EXPERIMENTS.items()] + \
               [('fog_' + target, ref, target) for target, ref in DME_FOG_REFERENCES.items()]
        out = collections.OrderedDict()
        for key, ref, target in refs:
            rate = rates.get(target)
            out[key] = None if rate is None else {
                'model': factor * window_counts(ref, rate), 'ref_per_sigma': {'e': reference_table(ref, 'e', mdm)},
                'limits': ('e',)}
        return out

    def dme_scan_keys(self):
        """DM-electron columns of the scan output and of the MultiNest default observables: for each experiment the
        published limit, the limit rescaled to the model and R_DD_e; XENON10 / XENON1T limit, p-value and R_DD_e;
        the fogs and their ratios"""
        keys = []
        for exp in DME_EXPERIMENTS:
            keys += ['lim_sigma_e_' + exp, 'lim_sigma_e_%s_rescaled' % exp, 'R_DD_e_' + exp]
        if __dme_use_xenon10_pvalue__:
            keys += ['lim_sigma_e_XENON10', 'pvalue_Xenon10', 'R_DD_e_XENON10']
        if __dme_use_xenon1t_pvalue__:
            keys += ['lim_sigma_e_XENON1T', 'pvalue_Xenon1T', 'R_DD_e_XENON1T']
        return keys + list(direct_references.E_FOG_KEYS + direct_references.E_FOG_RATIO_KEYS)

    # flag of the light-mediator check of each DD kind in the results (DDMediatorCheck bit mask)
    DD_MEDIATOR_FLAG = {'nucleon': 'dd_light_mediator_warning', 'electron': 'dd_e_light_mediator_warning'}

    def _warn_dd_once(self, key, message):
        """logger.warning once per session for key (the scan output keeps the per-point flags)"""
        if key not in self._dd_mediator_warned:
            self._dd_mediator_warned.add(key)
            logger.warning(message)

    def _dd_mediator_mass(self, pdg):
        """mass [GeV] of the particle pdg at the current point (param_card; 0 for the massless gauge bosons)"""
        if abs(pdg) in DDMediatorCheck.MASSLESS:
            return 0.
        try:
            return abs(float(self.param_card.get_value('mass', abs(pdg))))
        except Exception:
            return 0.

    def _dd_mediator_name(self, pdg):
        name = dict.get(self.pdg_particle_map, str(abs(pdg)), None)
        return '%s (%d)' % (name, abs(pdg)) if name else 'PDG %d' % abs(pdg)

    def check_dd_mediators(self, mdm, kinds):
        """Heavy-mediator validity check (DDMediatorCheck) of the DD kinds ('nucleon', 'electron') at the current
        param_card point. Warnings are issued once per session and condition; returns [(kind, flag, invalid)]."""
        out = []
        v_max = DDMediatorCheck.v_max(self.maddm_card)
        for kind in kinds:
            pairs = {}
            for channel in ('t', 'su'):
                try:
                    meds = self.proc_characteristics['dd_%s_%s_mediators' % (channel, kind)]
                    ferms = self.proc_characteristics['dd_%s_%s_fermions' % (channel, kind)]
                except KeyError:  # process generated before the mediators were recorded
                    meds, ferms = [], []
                pairs[channel] = sorted(set((abs(int(m)), abs(int(f))) for m, f in zip(meds, ferms) if int(m) != 0))
            t_meds = sorted(set(m for m, _ in pairs['t']))
            t_channel = [(self._dd_mediator_name(m), self._dd_mediator_mass(m)) for m in t_meds]
            su_channel = [(self._dd_mediator_name(m), self._dd_mediator_mass(m),
                           DDMediatorCheck.FERMION_MASS_GEV.get(f, 0.)) for m, f in pairs['su']]
            q_ref = (DDMediatorCheck.q_ref_nucleus(mdm, v_max, self.maddm_card['direct_nucleon_targets'])
                     if kind == 'nucleon' else DDMediatorCheck.q_ref_electron(mdm, v_max))
            flag, invalid, messages = DDMediatorCheck.check(kind, mdm, q_ref, t_channel, su_channel)
            for message in messages:
                # once per condition: the masses (and q_ref) change along a scan, the flag keeps the point
                self._warn_dd_once((kind, flag, message.split(':')[0], tuple(t_meds),
                                    tuple(m for m, _ in pairs['su'])), message)
            out.append((kind, flag, invalid))
        return out

    def dd_fog_screen(self, kind, columns, factors, width):
        """neutrino fog of the current point on screen (kind: nucleon or electron): Sigma_fog and the ratios of each
        model column (factors: xsi for Model (Thermal), 1 for Model (All DM)), each with its flag: WITHIN REACH
        (yellow, R > 1), BELOW THE FOG (green, R <= 1), UNAVAILABLE (gray, R = -1); the warnings of the tables last,
        after a blank line"""
        spec, values = direct_references.FOG_REPORTS[kind], self.last_results
        if not any(k in values for k in spec['keys']):
            return
        logger.info('')
        logger.info('%s: reference boundary, NOT an exclusion limit.' % spec['title'])
        logger.info('  Sigma_fog [cm^2] taken from %s' % spec['url'])
        kw = max(len(k) for k in spec['keys'])
        for key in spec['keys']:
            logger.info('    %-*s = %.2e' % (kw, key, values.get(key, -1.)))
        logger.info('')
        # columns of 27 characters: value (8), 2 spaces, flag (13), 4 spaces
        width = max(width, 42)
        logger.info(('%-*s' % (width, '  Exp. signal / signal at Sigma_fog') +
                     ''.join('%-27s' % c for c in columns)).rstrip())
        for key in spec['ratios']:
            cells = []
            for i, f in enumerate(factors):
                R = dd_scaled(values.get(key, -1.), f)
                if R < 0:
                    flag, color = 'UNAVAILABLE', bcolors.GRAY
                elif R > 1:
                    flag, color = 'WITHIN REACH', bcolors.WARNING
                else:
                    flag, color = 'BELOW THE FOG', bcolors.OKGREEN
                flag = flag if i == len(factors) - 1 else '%-13s' % flag  # no trailing spaces
                cells.append('%8s  %s%s%s' % ('%.2e' % R, color, flag, bcolors.ENDC))
            logger.info('  %-*s' % (width - 2, key) + '    '.join(cells))
        warnings = values.get(spec['warnings'], [])
        if warnings:
            logger.info('')
        for warning in warnings:
            logger.warning(warning)

    def dd_fog_file(self, kind, out, form_s, form_n, columns, dd_values):
        """neutrino fog of the current point in MadDM_results.txt (kind: nucleon or electron); columns: the model
        columns of the ratios when they are arrays ([Model (Thermal), Model (All DM)]), else empty"""
        spec, values = direct_references.FOG_REPORTS[kind], self.last_results
        if not any(k in values for k in spec['keys']):
            return
        out.write('\n# %s: reference boundary, NOT an exclusion limit.\n' % spec['title'])
        out.write('# Sigma_fog [cm^2] from %s\n' % spec['url'])
        for key in spec['keys']:
            out.write(form_s(key) + '= ' + form_n(values.get(key, -1.)) + '\n')
        out.write('# %s = %s%s: below the fog if < 1; -1 means unavailable.\n'
                  % (spec['ratio_name'], spec['ratio'], ' [%s]' % columns if columns else ''))
        for key in spec['ratios']:
            out.write(form_s(key) + '= ' + dd_values(values.get(key, -1.)) + '\n')
        for warning in values.get(spec['warnings'], []):
            out.write('# WARNING: ' + warning + '\n')

    def _log_recoil_files(self, names):
        """Tell where the recoil spectra of the current run are (with direct_modulation also the dRdt_* and
        dRdE_modul_avg_* files)."""
        run_dir = pjoin(self.dir_path, 'output', str(self.last_results.get('run', '')))
        if getattr(self, '_output_level', 'all') == 'off':
            return
        found = [name for name in names if os.path.isfile(pjoin(run_dir, name))]
        if found:
            logger.info('')
            logger.info('Recoil spectra: %s in %s' % (', '.join(found), run_dir))

    def do_launch(self, line):
        """run the code"""

        args = line.split()
        if '-f' in args or '--force' in args:
            force = True
        else:
            force = False
        

        # determine run_name for name in the output directory:
        if '-n' in args:
            self.run_name = args[args.index('-n')+1]
            if os.path.exists(pjoin(self.dir_path, 'output', self.run_name)):
                shutil.rmtree(pjoin(self.dir_path, 'output', self.run_name))
                for indirect_directory in self.indirect_directories.keys():
                    try:
                        shutil.rmtree(pjoin(self.dir_path, indirect_directory, 'Events', self.run_name))
                    except Exception:
                        pass
        else:
            i = 1
            while os.path.exists(pjoin(self.dir_path, 'output', 'run_%02d' %i)) or\
                  os.path.exists(pjoin(self.dir_path, 'output', 'run_%02d_01' %i)) or\
                  os.path.exists(pjoin(self.dir_path, 'output', 'scan_run_%02d.txt' %i)):
                i += 1
            self.run_name = 'run_%02d' % i

        self.ask_run_configuration(mode=[], force=force)
        flux_mode = self.mode['indirect'] in ('flux_source', 'flux_earth')
        if self.mode['indirect'] == 'flux_source' and self.maddm_card['cr_propagation_scheme'] == 'USER':
            raise MadGraph5Error('USER propagation requires indirect=flux_earth. Select QUAINT, BIG or SLIM for flux_source.')
        if self.mode['indirect'] == 'flux_earth':
            try:
                self._propagation_card = source_transport.ensure_card(pjoin(self.dir_path, 'Cards'))
                source_transport.load_parameters(self._propagation_card,
                                                 pbar_interface.cr_config.selection(self.maddm_card))
            except (OSError, ValueError) as error:
                raise MadGraph5Error(str(error)) from error
        bound_switches = ('dwarf_limits', 'pbar_limits', 'gce_fit') if flux_mode else ('dwarf_limits', 'pbar_limits')
        all_indirect_bounds_off = bool(self.mode['indirect']) and not any(
            pbar_interface.card_value(self.maddm_card, key, True) for key in bound_switches)
        self._dbar_result, self._gce_result = {}, {}
        self._shower_transport = {}
        if all_indirect_bounds_off and not self.in_scan_mode and not self.multinest_running:
            logger.warning(INDIRECT_BOUNDS_OFF_WARNING)
        self._output_level = self.maddm_card['save_output']
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])
        electron_mass_max = self.maddm_card['direct_electron_dm_mass_max']
        electron_recoil = self.mode['direct_electron'] and (
            mdm <= electron_mass_max or self.maddm_card['direct_electron_mode'] == 'always')
        if self.mode['direct_electron'] and not electron_recoil:
            logger.warning('Dark matter mass value %s GeV exceeds the electron-recoil calculation '
                           'maximum of %s GeV in auto mode (above it nuclear-recoil experiments are more '
                           'sensitive). Set direct_electron_mode = always to evaluate the recoil spectrum.',
                           mdm, electron_mass_max)
        self._mw_shm_rule = None
        try:
            velocity_profile = halo_model.velocity_profile(self.maddm_card)
            if self.maddm_card['mw_velocity_model'] == 'halo' and (self.mode['indirect'] or self.mode['spectral']):
                self._mw_shm_rule = halo_model.galactic_rule(velocity_profile, self.maddm_card['mw_shm_npts'])
                lmc_warning = halo_model.lmc_annihilation_warning(velocity_profile)
                if lmc_warning:
                    self._warn_dd_once('mw_lmc_annihilation', lmc_warning)
        except ValueError as error:
            raise InvalidMaddmCard(str(error)) from error
        if self.maddm_card['sigmav_method'] == 'inclusive' and (self.mode['indirect'] or self.mode['spectral']):
            halo_model.write_rule(self.dir_path, self._mw_shm_rule)
        else:
            halo_model.write_rule(self.dir_path, None)

        if not self.multinest_running:
            self.compile()

        if self.param_card_iterator:
            self.run_name += '_01'

        if self.in_scan_mode or self.param_card_iterator:
            logger.info("Running %s ..." % self.run_name, "$MG:BOLD")

        # create output directory.
        os.mkdir(pjoin(self.dir_path, 'output', self.run_name))
        

        output = pjoin(self.dir_path, 'output', self.run_name, 'maddm.out')
        # Existing Fortran executables read the output argument into a 32-character buffer.
        # Use a short relative path independently of the run name, then publish the file.
        with tempfile.TemporaryDirectory(prefix='maddm-', dir=self.dir_path) as work_dir:
            raw_output = pjoin(work_dir, 'maddm.out')
            exit_code = misc.call(['./maddm.x', os.path.relpath(raw_output, self.dir_path)],
                                  cwd=self.dir_path)
            if os.path.isfile(raw_output):
                os.replace(raw_output, output)
            if exit_code:
                raise RuntimeError('maddm.x failed with exit code %s; inspect %s' % (exit_code, output))
            if not os.path.isfile(output):
                raise RuntimeError('maddm.x did not write %s' % output)
        #Here we read out the results which the FORTRAN module dumped into a file
        #called 'maddm.out'. The format is such that the first line is always relic density
        # , second line is the nucleon scattering cross section (SI) for proton, third is SI
        # nucleon cross section for the neutron etc. If a quantity was not calculated, we output -1

        # it computes also the percentages for each annihilation channel for relic density
        # %_<process>

        # Define a dictionary holding the results
        result = {}
        result['ID_all_bounds_disabled'] = float(all_indirect_bounds_off)
        self._pbar_fortran_rates = {}
        self._mw_shm_fortran_rates = {}
        self._milky_way_rates = None
        self._milky_way_rate_error = None
        self._cr_earth_summary = None
        self._prompt_event_error = None
        self._indirect_no_phase_space = set()
        # result['GeV2pb*pb2cm2']   = GeV2pb*pb2cm2 # conversion factor                                                                                                           

        result['tot_SM_xsec'] = -1
        alphaq_values = {"alpha_d": [], "alpha_u": [], "alpha_s": [], "alpha_c": [], "alpha_b": [], "alpha_t": [], "alpha_e": [] }
        electron_info = {}

        with open(output) as records:
            for line in records:
                # sigma*v, pbar_sv and mw_shm_sv records (indirect detection)
                if self._read_fortran_indirect_record(line, mdm, result):
                    continue
                fields = line.split()
                if len(fields) < 2:
                    continue
                parts = line.split(':')
                key = parts[0].strip()
                # DM-quark / DM-electron alphas for RAPIDD
                if key in alphaq_values:
                    alphaq_values[key] = np.array([secure_float_f77(value) for value in parts[1:5]])
                elif key in ('dm_spin', 'M_e'):
                    electron_info[key] = float(parts[1])
                elif '%' in fields[0]:
                    oname = '_'.join(fields[0].split(':', 1)[1].split('_')[:2])
                    self.str_processes[oname] = StrProcess(oname, self.processes_names_map)
                    result['%%_relic_%s' % oname] = secure_float_f77(fields[1])
                else:
                    result[fields[0].split(':')[0]] = secure_float_f77(fields[1])

        # validity of the heavy-mediator approximation of the DD results: warnings, flags dd_light_mediator_warning
        # (DM-nucleon) and dd_e_light_mediator_warning (DM-electron); a massless t-channel mediator or non-finite
        # alphas (the q = 0 projection diverges) make the DD results of that kind invalid (-1)
        dd_kinds = (['nucleon'] if self.mode['direct_nucleon'] else []) + (['electron'] if electron_recoil else [])
        for kind, flag, invalid in self.check_dd_mediators(mdm, dd_kinds):
            result[self.DD_MEDIATOR_FLAG[kind]] = flag
            for key in [k for k in alphaq_values if (k == 'alpha_e') == (kind == 'electron')]:
                values = np.asarray(alphaq_values[key], dtype=float)
                if values.size and (invalid or not np.all(np.isfinite(values))):
                    if not invalid:
                        self._warn_dd_once(('nonfinite', key), 'Non-finite %s from the q = 0 projection of the '
                                           'DM-%s amplitude (massless mediator?): the %s results are set to -1.'
                                           % (key, kind, 'DM-' + kind))
                    alphaq_values[key] = np.full(4, -1.)

        np_names = ['g','nue','numu','nutau']
        
        if result['sigmav(xf)']!=-1:
            result['sigmav(xf)'] *= GeV2pb*pb2cm3

        if str(self.mode['indirect']).startswith('flux'):
            for chan in np_names + ['gammas','neutrinos_e', 'neutrinos_mu' , 'neutrinos_tau']: # set -1 to the possible cases
                result['flux_%s' % chan] = -1.0

        # Calculating the xsi factor. Set == 1 if relic is not evaluated
        if self.mode['relic']:
           if result['Omegah^2'] < 0:
               result['xsi'] = 1.0   
           elif result['Omegah^2'] < self.limits._oh2_planck and result['Omegah^2'] > 0:
               result['xsi'] = result['Omegah^2'] / self.limits._oh2_planck
           else: result['xsi'] = 1.0

        else: result['xsi'] = 1.0

        if self.mode['direct_nucleon']:
            # xenon neutrino fog at the DM mass, rescaled to rhoDM (tables downloaded by generate, not by launch)
            result.update(direct_references.evaluate(mdm, rhoDM=self.maddm_card['rhoDM']))
            RP_parent = os.path.abspath(pjoin(MDMDIR, 'vendor', 'RAPIDD_for_DM'))
            if RP_parent not in sys.path:
                sys.path.insert(0, RP_parent)
            from rapidd.alpha_map import sigmaSI_nucleon_mdm, sigmaSD_nucleon_mdm, nucleon_alphas_valid
            # no DM-quark process (all the quark alphas are -1): skip the nucleon computation
            self._dd_rescaling_context = None
            inputs = None
            if not nucleon_alphas_valid(alphaq_values):
                for key in ['sigmaN_SI_p', 'sigmaN_SI_n', 'sigmaN_SD_p', 'sigmaN_SD_n']:
                    result[key] = -1
            else:
                from rapidd.core import halo_path_from_card
                rapidd_out_path = pjoin(self.dir_path,'output', self.run_name)
                # halo table of halo_velocity_profile and its parameters (the default table for the default SHM)
                halo_path = halo_path_from_card(self.maddm_card, rapidd_out_path)
                # cross sections in cm^2
                result['sigmaN_SI_p'], result['sigmaN_SI_n'] = sigmaSI_nucleon_mdm(self.maddm_card, alphaq_values, mdm)
                result['sigmaN_SD_p'], result['sigmaN_SD_n'] = sigmaSD_nucleon_mdm(self.maddm_card, alphaq_values, mdm)
                # expected signals of the model in LZ 2024, PICO-60, XENONnT (2025), XENONnT (2026) and the xenon fog
                # (chiral EFT, halo of the card)
                # and N_ref/sigma of the reference tables: the inputs of R_E and R_fog_Xe
                self._dd_rescaling_context = (dict((k, list(v)) for k, v in alphaq_values.items()), halo_path)
                inputs = self.dd_counts(mdm)
            # one ratio R_E per experiment and the limits rescaled to the four cross sections of the model
            result.update(dd_rescaled_results(inputs, self.dd_published_limits(mdm),
                                              dict((X, result['sigmaN_' + X]) for X in DD_MODEL_KEYS)))
            # fraction of the LZ signal from the SI couplings, and the neutrino fog of the reference model of R_LZ
            si_fraction = inputs['LZ'].get('si_fraction', float('nan')) if inputs else float('nan')
            result['DD_LZ_SI_fraction'] = si_fraction if np.isfinite(si_fraction) else -1.
            # R_DD_meas of the gaussian MultiNest likelihood (measured cross sections of set dd_si_limits / dd_sd_limits)
            result.update(dd_measurement_ratios(inputs, {'SI': self.limits._sigma_SI, 'SD_p': self.limits._sigma_SDp,
                                                         'SD_n': self.limits._sigma_SDn}))
            limit = result.get('DD_LZ_limit', '')
            result['R_fog_Xe'] = dd_fog_ratio((inputs or {}).get('fog'), limit,
                                              result.get('SigmaN_fog_' + limit, -1.) if limit else -1.)
            if inputs is not None and self._output_level != 'off':
                # Recoil spectra are a detailed output. The limits above use event counts.
                from rapidd.calc_dRdE import DDrate_save
                DDrate_save(self.maddm_card, alphaq_values, mdm, rapidd_out_path,
                            targets=self.maddm_card['direct_nucleon_targets'], halo_path=halo_path,
                            nuclear_model=self.maddm_card['dd_nuclear_responses'],
                            **self.rapidd_modulation_kwargs())

        # DM-electron scattering: alphas from the Fortran, rates and signals from RAPIDD
        if electron_recoil:
            RP_parent = os.path.abspath(pjoin(MDMDIR, 'vendor', 'RAPIDD_for_DM'))
            if RP_parent not in sys.path:
                sys.path.insert(0, RP_parent)
            from rapidd.alpha_map import electron_alphas_valid
            self._dme_model_rates = {}
            if electron_alphas_valid(alphaq_values):
                # rates of the selected targets (dRdE_electron.dat) and, with Xenon, the rate versus the number
                # of electrons of XENON10 (dRdne_electron_XENON10.dat) and the XENON10 / XENON1T S2 signals
                # (dRdS2_electron_XENON10.dat, dRdS2_electron_XENON1T.dat). The targets of the references
                # (Xe, Si, Ar) are always computed, but written only if selected
                from rapidd.calc_dRdE import DDrate_electron_save
                from rapidd.core import halo_path_from_card
                rapidd_output = (nullcontext(pjoin(self.dir_path, 'output', self.run_name))
                                 if self._output_level != 'off' else tempfile.TemporaryDirectory())
                with rapidd_output as rapidd_out_path, warnings.catch_warnings():
                    halo_path = halo_path_from_card(self.maddm_card, rapidd_out_path)
                    warnings.filterwarnings('ignore', message='.* skipped: ')
                    result.update(DDrate_electron_save(self.maddm_card, alphaq_values, electron_info['dm_spin'],
                                                       electron_info['M_e'], mdm, rapidd_out_path,
                                                       targets=self.maddm_card['direct_electron_targets'],
                                                       rate_targets=DD_ELECTRON_REFERENCE_TARGETS,
                                                       halo_path=halo_path, **self.rapidd_modulation_kwargs()))
                # model rates of the targets of the DM-electron references (N_model; not in the results)
                self._dme_model_rates = result.pop('rates', {})
                for target, reason in result.pop('skipped_targets', {}).items():
                    if (target, reason) not in self._dme_skipped_reported:
                        self._dme_skipped_reported.add((target, reason))
                        logger.warning('DM-electron rates: %s skipped (%s)' % (target, reason))
            else:
                result['DM_response'] = -1
            # sigma_e is needed by the summary
            result.setdefault('sigma_e', -1)

        # the modulation halo tables (shared by the DM-nucleus and DM-electron rates) are not kept
        if self.maddm_card['direct_modulation']:
            shutil.rmtree(pjoin(self.dir_path, 'output', self.run_name, 'halo_table_modulation'), ignore_errors=True)

        # Galactic velocity distribution of the annihilation rates (Halo_velocity.json, MW_relative_speed.dat)
        halo_model.write_velocity_diagnostics(pjoin(self.dir_path, 'output', self.run_name),
                                              self.maddm_card, velocity_profile, self._mw_shm_rule)

        self.last_results = result
        self.last_results['run'] = self.run_name
        if self._two2twoLO and self.mode['indirect']:
            self._check_inclusive_rates()

        # if self.mode['direct_nucleon'] == 'p-value':
            
        if electron_recoil:
            self.limits.set_rhoDM(self.maddm_card['rhoDM'])  # limit at the local DM density of the card
            # published limits, the ratios R_DD_e = N_model/N_ref(sigma_lim) and the limits rescaled to the model
            published = collections.OrderedDict((exp, self.limits.DMe_max(mdm, experiment=name))
                                                for exp, (name, _, _) in DME_EXPERIMENTS.items())
            for exp, value in published.items():
                self.last_results['lim_sigma_e_' + exp] = value
            counts = self.dme_counts(mdm)
            self.last_results.update(dme_rescaled_results(counts, published, self.last_results.get('sigma_e', -1)))
            # DM-electron neutrino fog (heavy mediator) at the DM mass, rescaled to rhoDM (tables downloaded by
            # generate, not by launch), and R_fog_e = N_model / N_ref(sigma_fog) of each target
            self.last_results.update(direct_references.evaluate_electron(mdm, rhoDM=self.maddm_card['rhoDM']))
            for target, key, ratio in zip(direct_references.E_FOG_TARGETS, direct_references.E_FOG_KEYS,
                                          direct_references.E_FOG_RATIO_KEYS):
                self.last_results[ratio] = dd_fog_ratio(counts.get('fog_' + target), 'e', self.last_results[key])
            self.launch_direct_electron()
            self.last_results.update(dd_s2_ratios(self.last_results))
        elif self.mode['direct_electron']:
            # electron recoil skipped at this mass (auto mode): -1 placeholders keep the
            # scan summary columns aligned when a mass scan crosses direct_electron_dm_mass_max
            for key in ['sigma_e', 'pvalue_Xenon10_thermal', 'pvalue_Xenon1T_thermal',
                        self.DD_MEDIATOR_FLAG['electron']] + self.dme_scan_keys():
                self.last_results[key] = -1
#        if self.mode['indirect'] and not self._two2twoLO:
#            with misc.MuteLogger(names=['madevent','madgraph'],levels=[50,50]):
#                self.launch_indirect(force)

        # initialize important variables at zero
        ## cross section contributions from different directories
        self.indirect_directories_cross_section_contribution = dict(zip(['Indirect_tree_cont', 'Indirect_tree_line', 'Indirect_LI_cont', 'Indirect_LI_line'], [0., 0., 0., 0.]))
        # Set up a fresh spectrum set at each point, including mode-10 variants.
        self.Spectra = Spectra()
        self._dbar_comparison = False
        if flux_mode and self._showered_source():
            py8card = Indirect_PY8Card(pjoin(self.dir_path, 'Cards', 'pythia8_card.dat'))
            self._dbar_comparison = py8card['Main:methodDbar'] == 10
        if self._dbar_comparison:
            for species in ('antideuterons_pcoal', 'antideuterons_GWF'):
                self.Spectra.spectra[species] = []
                self.Spectra.errors[species] = []
        else:
            for key in ('He3x', 'He4x', 'DxS', 'DxAWF', 'Dxpcoals', 'pxP'):
                species = self.Spectra.spectra_id.pop(key)
                self.Spectra.spectra.pop(species, None)
                self.Spectra.errors.pop(species, None)
                self.Spectra.flux_source.pop(species, None)
            for collection in (self.Spectra.spectra, self.Spectra.errors, self.Spectra.flux_source):
                collection.pop('antiprotonsPrimordial', None)

        if self.mode['indirect']:
            earth_mode = self.mode['indirect'] == 'flux_earth'
            source_shower = self.maddm_card['indirect_flux_source_method'] in ('pythia8', 'vincia')
            if earth_mode and source_shower and not os.path.isdir(self.options.get('pythia8_path') or ''):
                self._prompt_event_error = 'optional Pythia source shower is unavailable'
            for directory in [d for d, v in self.indirect_directories.items() if 'cont' in d and v]:
                halo_vel = self.maddm_card['vave_indirect_cont']
                if (self.mode['indirect'] == 'sigmav' and self.maddm_card['sigmav_method'] == 'madevent'
                        and not (self._two2twoLO and 'tree' in directory)):
                    self._survey_dwarf_rates(force, directory, halo_vel, mdm)
                elif earth_mode and not (self._two2twoLO and 'tree' in directory):
                    if source_shower and not self._prompt_event_error:
                        try:
                            self.launch_indirect(force, directory, halo_vel)
                            continue
                        except (MadGraph5Error, OSError, RuntimeError) as error:
                            self._prompt_event_error = str(error)
                    self._survey_dwarf_rates(force, directory, halo_vel, mdm)
                else:
                    self.launch_indirect(force, directory, halo_vel)
            # compute total cross section only for continuum final states
            self._update_indirect_totals()
            self.launch_indirect_computations(mdm)

        if self.mode['spectral']:
            if self._mw_shm_rule is None:
                for directory in [d for d, v in self.indirect_directories.items() if 'line' in d and v]:
                    self.launch_indirect(force, directory, self.maddm_card['vave_indirect_line'])
            else:
                for row in self._get_milky_way_rates(force):
                    name = row['process']
                    process = StrProcess(name, self.processes_names_map)
                    if self.is_spectral_finalstate(process):
                        self.str_processes[name] = process
                        self.last_results['taacsID#'+name] = row['sigmav_cm3s']
                        self.last_results['err_taacsID#'+name] = row['integration_error_cm3s']
                        self.last_results['lim_taacsID#'+name] = -1.
            self.launch_spectral_computations(mdm)

        if self.mode['indirect']:
            self.calculate_pbar_limits(mdm, force=force)
        if flux_mode:
            self.calculate_dbar_events(mdm, force=force)
            self.calculate_gce_fit(mdm, force=force)
            if self.mode['indirect'] == 'flux_earth':
                self.calculate_cr_earth(mdm, force=force, species_list=cr_earth.ACTIVE)
                if self._output_level != 'off':
                    shutil.copyfile(self._propagation_card, pjoin(self.dir_path, 'output', self.run_name,
                                                                  source_transport.CARD_NAME))

        if not self.in_scan_mode and not self.multinest_running:
            self.print_results()

        # Saving the output for single point or scan
        self.save_remove_output(scan = self.in_scan_mode or self.param_card_iterator)
        if not (self.in_scan_mode or self.param_card_iterator or self.multinest_running):
            logger.info('Results written in: %s', pjoin(self.dir_path, 'output', self.run_name, 'MadDM_results.txt'))

        # --------------------------------------------------------------------#
        #   THIS PART IS FOR MULTINEST SCANS
        # --------------------------------------------------------------------#

        #multinest can be launched only after one launch has been executed
        if self.mode['nestscan'] and not self.multinest_running:
            self.multinest_running = True
            self.launch_multinest()
            self.multinest_running = False


        # --------------------------------------------------------------------#
        #   THIS PART IS FOR SEQUENTIAL SCANS
        # --------------------------------------------------------------------#
        if self.param_card_iterator:
            
            param_card_iterator = self.param_card_iterator

            parameters, values =  param_card_iterator.param_order , param_card_iterator.itertag
            self.param_card_iterator = []

            ## this is to remove or save spectra, not the scan summary file!
            #self.save_remove_output(scan = True)

            # *** Initialize a list containing the desired variables in the summary output of the scan
            order = ['run']

            # *** saving the name of the iterated parameters, and the values in the results dictionary
            for par,val in zip(parameters, values):
                order.append(par)
                self.last_results[par] = val

            # *** Relic density
            if self.mode['relic']:
                order += ['Omegah^2','x_f', 'sigmav(xf)']
                for percent in [k for k in self.last_results if k.startswith('%_relic')]:
                    order += [percent]
            order.append('xsi')

            # *** Direct Detection
            if self.mode['direct_nucleon'] :
                # cross sections of the model, one ratio R per experiment (excluded if > 1) with the limit of R (the
                # rescaled limits are sigma_X / R_E), the SI fraction of the LZ signal and the neutrino-fog ratio
                order += ['sigmaN_' + X for X in DD_MODEL_KEYS]
                order += self.dd_scan_keys()
                order.append(self.DD_MEDIATOR_FLAG['nucleon'])


            if self.mode['direct_electron']:
                # published limits, limits rescaled to the model and R_DD_e; XENON10 / XENON1T; the fogs
                order += ['sigma_e'] + self.dme_scan_keys()
                order.append(self.DD_MEDIATOR_FLAG['electron'])


            order += [k for k in self.last_results if k.endswith(('_omitted_sigmav', '_omitted_fraction'))]

            # *** Indirect detection
            if self.mode['indirect'] or self.mode['spectral']:
                halo_vel_cont = self.maddm_card['vave_indirect_cont']
                halo_vel_line = self.maddm_card['vave_indirect_line']
             
                #if not self._two2twoLO:
                detailled_keys = [k for k in self.last_results if k.startswith('taacsID#') ]
                # halo velocity condition
                fermi_dsph_vel = halo_vel_cont > self.vave_indirect_cont_range[0] and halo_vel_cont < self.vave_indirect_cont_range[1] # range of validity of Fermi limits
                line_gc_vel = halo_vel_line > self.vave_indirect_line_range[0] and halo_vel_line < self.vave_indirect_line_range[1] # range of validity of line limits
                for key in detailled_keys:
                    order +=[key]

                    # add the lim key only if it has been computed
                    # if fermi_dsph_vel and line_gc_vel:
                    #     order +=['lim_'+key]
                    # elif fermi_dsph_vel and not line_gc_vel:
                    #     if self.is_spectral_finalstate(key):
                    #         continue
                    #     order +=['lim_'+key]
                    # elif not fermi_dsph_vel and line_gc_vel:
                    #     if not self.is_spectral_finalstate(key):
                    #         continue
                    #     order +=['lim_'+key]

                    # or give line limits anyway
                    if fermi_dsph_vel or self.is_spectral_finalstate(self.str_processes[key.replace("taacsID#", "")]):
                        order +=['lim_'+key]

                if self.mode['indirect']:
                    order.append('taacsID')
                    order.append('tot_SM_xsec')
                    order.append('ID_all_bounds_disabled')
                    if flux_mode:
                        order.extend(['Fermi_sigmav', 'Fermi_n_dwarfs', 'Fermi_model_sigmav'])
                        order.extend(pbar_interface.NUMERIC_KEYS)
                        order.extend(dbar_interface.NUMERIC_KEYS)
                        order.extend(gce_interface.NUMERIC_KEYS)
                    else:
                        order.append('AMS02_pbar_velocity')
                    order.extend(sorted(k for k in self.last_results if k.startswith('AMS02_pbar_') and '#' in k))

                if flux_mode:
                    order.extend(['pvalue_nonth', 'like_nonth'])
                    if 0 < self.last_results['xsi'] < 1:
                        order.extend(['pvalue_th', 'like_th'])

                if str(self.mode['indirect']).startswith('flux'):
                   #for channel in self.Spectra.spectra.keys(): #['neutrinos_e', 'neutrinos_mu' , 'neutrinos_tau']
                   for channel in ['gammas','neutrinos_e', 'neutrinos_mu' , 'neutrinos_tau']:
                       if 'antip' in channel or 'pos' in channel: continue
                       order.append('flux_%s' % channel)

                # add keys related to lines
                # density profile (no 'profile_name' because it is a string)
                # order += ['profile_r_s', 'profile_rho_s', 'profile_gamma', 'profile_alpha']
                # observables for each experiment
                for line_exp in self.line_experiments:
                    str_part = "line_%s_" % line_exp.get_name()
                    quantity = line_exp.peak_quantity
                    order.append(str_part + "Jfactor")
                    order.append(str_part + "roi")
                    count = sum(self.is_spectral_finalstate(self.str_processes[key.replace("taacsID#", "")])
                                for key in detailled_keys)
                    for i in range(count):
                        order.append(str_part + "peak_%d"        % (i+1))
                        order.append(str_part + quantity + "_%d"    % (i+1))
                        order.append(str_part + quantity + "_UL_%d" % (i+1))
                        order.append(str_part + "limit_energy_%d" % (i+1))
                        if str_part + "like_%d" % (i+1) in list(self.last_results.keys()):
                            order.append(str_part + "like_%d"        % (i+1))
                            order.append(str_part + "pvalue_%d"      % (i+1))
                        order.append(str_part + "peak_%d_error"  % (i+1))

            # remove elements which have not been computed
            order[:] = list(dict.fromkeys(elem for elem in order if elem in self.last_results))

            run_name = str(self.run_name).rsplit('_',1)[0]
            summary_file = pjoin(self.dir_path, 'output','scan_%s.txt' % run_name)

            # Restore the scan definition so an interrupted scan can be rerun.
            try:
                self.write_scan_output(out_path=summary_file, keys=order, header=True)
                self.write_scan_output(out_path=summary_file, keys=order)
                with misc.TMP_variable(self, 'in_scan_mode', True):
                    with misc.MuteLogger(names=['cmdprint','madevent','madgraph','madgraph.plugin'],
                                         levels=[50,50,50,20]):
                        for i, card in enumerate(param_card_iterator, start=2):
                            card.write(pjoin(self.dir_path, 'Cards', 'param_card.dat'))
                            self.exec_cmd("launch -f -n %s_%02d" % (run_name, i),
                                          precmd=True, postcmd=True, errorhandling=False)
                            self.last_results.update(zip(param_card_iterator.param_order, param_card_iterator.itertag))
                            self.write_scan_output(out_path=summary_file, keys=order)
            finally:
                param_card_iterator.write(pjoin(self.dir_path, 'Cards', 'param_card.dat'))

    def launch_direct_electron(self):

        self.last_results['pvalue_Xenon10'] = -1
        self.last_results['lim_sigma_e_XENON10'] = -1
        self.last_results['pvalue_Xenon1T'] = -1
        self.last_results['lim_sigma_e_XENON1T'] = -1
        self.last_results['pvalue_Xenon10_thermal'] = -1
        self.last_results['pvalue_Xenon1T_thermal'] = -1
        # thermal p-values: the S2 signal scales as xsi (xsi = 1, the All DM p-value, unless 0 < xsi < 1)
        xsi = self.last_results.get('xsi', 1.)
        xsi = xsi if 0 < xsi < 1 else 1.

        if not (__dme_use_xenon10_pvalue__ or __dme_use_xenon1t_pvalue__):
            return
        if ("Xenon10_signal" not in self.last_results) and ("Xenon1T_signal" not in self.last_results):
            logger.warning("XENON10 or XENON1T signal not found, exclusion limits computation for electronic recoil is disabled.")
            return
        if HAS_NUMPY is False:
            logger.warning("numpy module not available, exclusion limits computation is disabled.")
            return
        if HAS_SCIPY is False:
            logger.warning("scipy module not available, exclusion limits computation is disabled.")
            return
        if self.last_results['DM_response'] == -1:
            return

        from rapidd.stats import (poisson_pvalue, binned_poisson_pvalue_min, poisson_upper_limit,
                                  poisson_upper_limit_signal)

        if __dme_use_xenon10_pvalue__ and 'Xenon10_signal' in self.last_results:
            # XENON10 S2-only (arXiv:1703.00910), no background subtraction: p-value P(n <= n_obs | s)
            # of the most constraining of the 7 S2 bins, at the local DM density of the card
            Xenon10_sig = np.asarray(self.last_results['Xenon10_signal'], dtype=float)
            Xenon10_obs = np.asarray(self.last_results['Xenon10_obs'])
            self.last_results['pvalue_Xenon10'] = float(binned_poisson_pvalue_min(Xenon10_obs, Xenon10_sig))
            self.last_results['pvalue_Xenon10_thermal'] = float(binned_poisson_pvalue_min(Xenon10_obs, xsi * Xenon10_sig))
            # equivalent upper limit on sigma_e: the signal scales as sigma_e at fixed couplings ratios, and
            # sigma_e > lim  <=>  pvalue_Xenon10 < 1 - CL
            sigma_e = self.last_results.get('sigma_e', -1)
            has_sig = Xenon10_sig > 0
            if sigma_e > 0 and has_sig.any():
                mu_up = poisson_upper_limit(Xenon10_obs, __dme_xenon10_cl__)
                self.last_results['lim_sigma_e_XENON10'] = float(sigma_e * np.min(mu_up[has_sig] / Xenon10_sig[has_sig]))

        if __dme_use_xenon1t_pvalue__ and 'Xenon1T_signal' in self.last_results:
            Xenon1T_sig = self.last_results['Xenon1T_signal']
            Xenon1T_bkg = self.last_results['Xenon1T_bkg']
            Xenon1T_obs = self.last_results['Xenon1T_obs']
            # XENON1T results are -1 when the DM mass is outside the XENON1T table
            if Xenon1T_obs != -1:
                # S2-only (arXiv:1907.11485): p-value P(n <= n_obs | s + b) in the region of interest of the DM mass
                self.last_results['pvalue_Xenon1T'] = float(poisson_pvalue(Xenon1T_obs, Xenon1T_sig + Xenon1T_bkg))
                self.last_results['pvalue_Xenon1T_thermal'] = float(poisson_pvalue(Xenon1T_obs,
                                                                                 xsi * Xenon1T_sig + Xenon1T_bkg))
                # equivalent upper limit on sigma_e (signal proportional to sigma_e, known background):
                # sigma_e > lim  <=>  pvalue_Xenon1T < 1 - CL
                sigma_e = self.last_results.get('sigma_e', -1)
                if sigma_e > 0 and Xenon1T_sig > 0:
                    s_up = poisson_upper_limit_signal(Xenon1T_obs, Xenon1T_bkg, __dme_xenon1t_cl__)
                    self.last_results['lim_sigma_e_XENON1T'] = float(sigma_e * s_up / Xenon1T_sig)


    def launch_multinest(self):

        if self.in_scan_mode:
            logger.error('You can not use scan syntax in the param_card.dat and run multinest!')
            return

        if not os.path.exists(pjoin(self.dir_path, 'multinest_chains')):
            os.mkdir(pjoin(self.dir_path, 'multinest_chains'))

        if self.mode['spectral'] and not any(
                experiment.get_name() == 'Fermi-LAT_2015' and roi in (3., 16.)
                for experiment, roi in zip(self.line_experiments, self.line_experiments.iterrois())):
            logger.warning('No spectral likelihood for this line dataset/ROI. '
                           'For the legacy MultiNest likelihood select fermi_line_dataset fermi2015 '
                           'with ROI R3 or R16. The published upper limits are still reported.')
        mnest = Multinest(self)
        mnest.load_parameters(pjoin(self.dir_path, 'Cards', 'multinest_card.dat'))

        #the following two must be set for the code to work
        resume_chain = False
        prefix_found = False
        filelist = os.listdir(pjoin(self.dir_path,'multinest_chains'))
        for f in filelist:
            if f.startswith(mnest.options['prefix']):
                prefix_found = True

        if prefix_found:
            if self.ask('A multinest chain with prefix %s already exists. Overwrite [y] or resume [n]? [n]'\
                                % mnest.options['prefix'], 'n', ['y','n'],timeout=60):
                for file in filelist:
                    if file.startswith(mnest.options['prefix']):
                        os.remove(pjoin(self.dir_path,'multinest_chains',file))
            else:
                resume_chain = True

        mnest.launch(resume = resume_chain)
        mnest.write_log()

    def is_spectral_finalstate(self, str_proc):
        return str_proc.in_final_states("22")

    def _read_fortran_indirect_record(self, line, mdm, result):
        """Separate inclusive dwarf/line and Milky Way rates before generic parsing."""
        kind = line.lstrip().split(':', 1)[0]
        if kind not in ('pbar_sv', 'mw_shm_sv', 'sigma*v'):
            return False
        name, value = pbar_interface.parse_fortran_record(line, self.processes_names_map)
        if name not in self.proc_characteristics['indirect_detection_asked_processes']:
            return True
        if kind == 'mw_shm_sv':
            self._mw_shm_fortran_rates[name] = self._mw_shm_fortran_rates.get(name, 0.) + value
        elif kind == 'pbar_sv':
            self._pbar_fortran_rates[name] = self._pbar_fortran_rates.get(name, 0.) + value
        elif self._two2twoLO:
            process = StrProcess(name, self.processes_names_map)
            self.str_processes[name] = process
            result['taacsID#'+name] = result.get('taacsID#'+name, 0.) + value
            result['err_taacsID#'+name] = 0.
            result['lim_taacsID#'+name] = (self.limits.ID_max(mdm, '.'.join(process.final_states))
                if self.is_spectral_finalstate(process) or
                pbar_interface.card_value(self.maddm_card, 'dwarf_limits', True) else -1.)
        return True

    def _check_inclusive_rates(self):
        """Missing records indicate an execution/build problem, never zero rates."""
        expected = [name for name in self.proc_characteristics['indirect_detection_asked_processes']
                    if not self.is_spectral_finalstate(StrProcess(name, self.processes_names_map))]
        missing = [name for name in expected if 'taacsID#'+name not in self.last_results]
        if missing:
            raise RuntimeError('Missing inclusive annihilation rates for %s. The updated driver must be '
                               'compiled with DO_INDIRECT_DETECTION=.TRUE. and ONLY2TO2LO=.TRUE.; '
                               'inspect output/%s/maddm.out and the compilation log.' %
                               (', '.join(missing), self.run_name))

    def _update_indirect_totals(self):
        """Rate totals must also exist when no source spectrum is requested."""
        continuum, standard = 0., 0.
        sm = set(range(1, 7)) | set(range(11, 17)) | {21, 22, 23, 24, 25}
        for key, rate in self.last_results.items():
            if not key.startswith('taacsID#'):
                continue
            process = self.str_processes[key.split('#', 1)[1]]
            if self.is_spectral_finalstate(process):
                continue
            continuum += rate
            if len(process.final_states) == 2 and all(abs(int(p)) in sm for p in process.final_states):
                standard += rate
        self.last_results['taacsID'] = continuum
        self.last_results['tot_SM_xsec'] = standard

    def launch_indirect(self, force, indirect_directory, halo_vel, *, shm_speed=None):
        """running the indirect detection"""

        # if not os.path.exists(pjoin(self.dir_path, 'Indirect')):
        #     self._two2twoLO = True
            #return
        # if self.maddm_card['sigmav_method'] == 'inclusive':
        #     self._two2twoLO = True
            #return 
        
        if shm_speed is None:
            getattr(self, '_indirect_no_phase_space', set()).discard(indirect_directory)
        if not self.in_scan_mode and shm_speed is None:
            logger.info('Running indirect detection \'%s\'' % indirect_directory)
        
        fast_mode = self._two2twoLO and 'tree' in indirect_directory

        if not fast_mode:   
            if not hasattr(self, 'me_cmd'):
                self.me_cmd = Indirect_Cmd(pjoin(self.dir_path, indirect_directory), force_run=True)
                #force_run = True means no crash associated with RunWeb -> we check this later
            elif self.me_cmd.me_dir != pjoin(self.dir_path, indirect_directory):
                self.me_cmd.do_quit('') # put an argument otherwise it crashes
                self.me_cmd = Indirect_Cmd(pjoin(self.dir_path, indirect_directory), force_run=True)
                #force_run = True means no crash associated with RunWeb -> we check this later
                
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])

        if not fast_mode: #self.maddm_card['sigmav_method'] != 'inclusive':
            runcardpath = pjoin(self.dir_path, indirect_directory, 'Cards', 'run_card.dat')
            run_card = banner_mod.RunCard(runcardpath)

            if shm_speed is None:
                vave_temp = math.sqrt(3)/2.0 * halo_vel
                beam_energy = mdm / math.sqrt(1-vave_temp**2)
            else:
                beam_energy = mdm / math.sqrt(1-(shm_speed/2)**2)
            run_card['ebeam1'] = run_card['ebeam2'] = beam_energy
            run_card['use_syst'] = False
            run_card.remove_all_cut()
        

            if shm_speed is None and os.path.exists(pjoin(self.dir_path, 'Cards', 'pythia8_card.dat')):
                py8card = Indirect_PY8Card(pjoin(self.dir_path, 'Cards', 'pythia8_card.dat'))
                if py8card['Main:NumberOfEvents'] != -1:
                    run_card['nevents'] = py8card['Main:NumberOfEvents']
                    run_card['iseed'] = int(np.random.uniform(0, 10000))
            run_card.write(runcardpath)

            if shm_speed is not None:
                return self._survey_shm_rate(indirect_directory, shm_speed)
        
            if __debug__:
                set_level = 10
            else:
                set_level = 50
            logger.info("Computing sigmav with method: %s" % self.maddm_card['sigmav_method'])
            try:
                with self.me_cmd.RunWebHandling(pjoin(self.dir_path, indirect_directory)):
                    with misc.TMP_variable(banner_mod.RunCard, 'get_idbmup', lambda *args, **opts: 52):
                        #this with statement ensure that only one process is running within
                        #that directory.
                        with misc.MuteLogger(['madgraph','madevent','cmdprint'], [set_level]*3):
                            #mute logger          
                            if self.maddm_card['sigmav_method'] == 'madevent':
                                if os.path.exists(pjoin(self.dir_path,indirect_directory,'Cards','reweight_card.dat')):
                                    os.remove(pjoin(self.dir_path,indirect_directory,'Cards','reweight_card.dat'))
                                self.me_cmd.do_launch('%s -f' % self.run_name)
                            elif self.maddm_card['sigmav_method'] == 'reshuffling':
                                cmd = ['launch %s' % self.run_name,
                                   'reweight=indirect',
                                   'edit reweight --replace_line="change velocity" --before_line="launch" change velocity %s' % vave_temp]
                                heptools = data_install.heptools_dir(
                                    madgraph.MG5DIR, self.options.get('heptools_install_dir'))
                                with indirect_compat.reweight_build_environment(
                                        tools_bin=data_install.reweight_tools_bin(heptools)):
                                    # MG's command-file reader does not restore these on
                                    # an exception. Keep the next scan point independent.
                                    fields = ['inputfile', 'use_rawinput', 'stored_line']
                                    previous = [getattr(self.me_cmd, field, None) for field in fields]
                                    with misc.TMP_variable(self.me_cmd, fields, previous):
                                        self.me_cmd.import_command_file(cmd)
            except me5_interface.ZeroResult:
                # MadEvent raises ZeroResult when no subprocess of the directory has
                # phase space (all final states heavier than 2 E_beam). Give zero
                # cross sections instead of stopping relic, direct and the rest of the run.
                paths = indirect_compat.closed_subprocesses(pjoin(self.dir_path, indirect_directory))
                if not paths:
                    raise
                logger.warning("No annihilation channel in '%s' is open at mDM = %s GeV: "
                               "<sigma v> = 0 for %s.", indirect_directory, mdm, ', '.join(paths))
                self.me_cmd.Presults = {}
                for p in paths:
                    self.me_cmd.Presults['xsec_'+p] = self.me_cmd.Presults['xerr_'+p] = 0.
                self._indirect_no_phase_space.add(indirect_directory)
            
            fermi_dsph_vel = self.maddm_card['vave_indirect_cont'] > self.vave_indirect_cont_range[0] and self.maddm_card['vave_indirect_cont'] < self.vave_indirect_cont_range[1] # range of validity of Fermi limits
            line_gc_vel = self.maddm_card['vave_indirect_line'] > self.vave_indirect_line_range[0] and self.maddm_card['vave_indirect_line'] < self.vave_indirect_line_range[1] # range of validity of line limits
            velocity_in_range = {'cont': fermi_dsph_vel, 'line': line_gc_vel}.get(indirect_directory.split('_')[-1], True)
            
            for key, value in (self.me_cmd.Presults).items():
                clean_key_list = key.split("/")
                # clean_key = clean_key_list[-1].split('_')[1] +'_'+  clean_key_list[-1].split('_')[2]
                clean_key = pbar_interface.resolve_process_name(clean_key_list[-1].split("_", 1)[-1],
                                                               self.processes_names_map)
                if key.startswith('xsec'):
                    value = halo_vel * math.sqrt(3)/2 * 2 * value
                    self.last_results['taacsID#%s' %(clean_key)] = value* pb2cm3
                    self.indirect_directories_cross_section_contribution[indirect_directory] += self.last_results['taacsID#%s' %(clean_key)]
                    str_proc = StrProcess(clean_key, self.processes_names_map)
                    self.str_processes[clean_key] = str_proc
                    self.last_results['lim_taacsID#'+clean_key] = self.limits.ID_max(mdm, ".".join(str_proc.final_states)) if (velocity_in_range and
                        (self.is_spectral_finalstate(str_proc) or
                         pbar_interface.card_value(self.maddm_card, 'dwarf_limits', True))) else -1
                    
                elif key.startswith('xerr'):
                    self.last_results['err_taacsID#%s' %(clean_key)] = value * halo_vel * math.sqrt(3.) * pb2cm3

        # the following is done above
        # *** Multiply all the calculated indirect cross section by sqrt(3)/2 * 2 *(vave_indirect) value (since is relative velocity)
        # for key,value in (self.last_results).iteritems():
        #     if 'taacs' in key and 'lim' not in key and 'err' not in key or 'xsec' in key:
        #         new_value = halo_vel * math.sqrt(3)/2 * 2 * value
        #         self.last_results[key] = new_value

    def launch_indirect_computations(self, mdm):
        ''' do indirect detection calculations for continuum spectra '''
        if self.mode['indirect'] == 'sigmav':
            if pbar_interface.card_value(self.maddm_card, 'dwarf_limits', True):
                logger.info('Using channel-by-channel Fermi dSph tables in sigmav mode')
            else:
                logger.info('Dwarf analysis disabled; retaining annihilation rates.')
            self.calculate_fermi_limits(mdm)
            return
        closed = getattr(self, '_indirect_no_phase_space', ())
        directories = [d for d, exists in self.indirect_directories.items()
                       if 'cont' in d and exists and d not in closed]
        method = self.maddm_card['indirect_flux_source_method']
        try:
            if method.lower().startswith(('pppc', 'cosmixs')):
                if self.read_tabulatedspectra():
                    logger.info('Prepared %s source spectra', method)
            elif not directories:
                logger.info('No open annihilation channel: no source spectrum to shower.')
            elif not getattr(self, '_prompt_event_error', None):
                for directory in directories:
                    self.run_pythia8_for_flux(directory)
                self.read_py8spectra(directories)
                logger.info('Prepared %s source spectra', method)
            else:
                logger.info('Prompt source spectra unavailable: %s.',
                            self._prompt_event_error)
        except (ModuleMissing, ValueError, RuntimeError, OSError, MadGraph5Error) as error:
            if self.mode['indirect'] != 'flux_earth':
                raise
            logger.warning('Prompt source spectra unavailable: %s.', error)
            self.Spectra.initialize_spectra()

        self.calculate_fermi_limits(mdm)
        # Keep prompt photon and neutrino fluxes available internally and as spectra.
        if len(self.Spectra.spectra['x']) > 1:
            self.neu_oscillations()
            self.calculate_fluxes()

    def calculate_fermi_limits(self, mdm):
        """setup the computation for the fermi dSph limits"""

        # check that the vave is in the range (1-50 km/s) = (3*10^-6 - 1.5*10^-4)/c                                                                                                 
        self.last_results['Fermi_sigmav'] = -1
        self.last_results['pvalue_th']    = -1
        self.last_results['like_th']      = -1
        self.last_results['pvalue_nonth'] = -1
        self.last_results['like_nonth']   = -1
        self.last_results['Fermi_status'] = 'not_evaluated'
        self.last_results['Fermi_n_dwarfs'] = -1
        if not pbar_interface.card_value(self.maddm_card, 'dwarf_limits', True):
            self.last_results['Fermi_status'] = 'disabled'
            self.last_results['Fermi_limit_mode'] = 'disabled'
            self.last_results['Fermi_model_sigmav'] = -1.
            for key in list(self.last_results):
                if key.startswith('taacsID#') and not self.is_spectral_finalstate(
                        self.str_processes[key.split('#', 1)[1]]):
                    self.last_results['lim_'+key] = -1.
            pbar_interface.record_omissions(self.last_results, 'Fermi', {})
            stale = pjoin(self.dir_path, 'output', self.run_name, 'Fermi_dSph_limits.json')
            if os.path.isfile(stale):
                os.remove(stale)
            return
        import json

        diagnostic_path = pjoin(self.dir_path, 'output', self.run_name, 'Fermi_dSph_limits.json')
        if self.mode['indirect'] == 'sigmav':

            self.last_results['Fermi_model_sigmav'] = -1.
            self.last_results['Fermi_limit_mode'] = 'tabulated_channels'
            self.last_results['Fermi_status'] = 'tabulated_channels'
            velocity = self.maddm_card['vave_indirect_cont']
            valid_velocity = self.vave_indirect_cont_range[0] <= velocity <= self.vave_indirect_cont_range[1]
            channels, omitted = [], []
            total = 0.
            for key, rate in list(self.last_results.items()):
                if not key.startswith('taacsID#'):
                    continue
                name = key.split('#', 1)[1]
                process = self.str_processes[name]
                if self.is_spectral_finalstate(process):
                    continue
                final = list(map(int, process.final_states))
                if len(final) == 2 and final[0] == -final[1]:
                    final = [abs(final[0]), -abs(final[0])]
                limit = self.limits.ID_max(mdm, '.'.join(map(str, final))) if valid_velocity else -1.
                upper = float(limit*self.norm_Majorana_Dirac()/4.) if np.isfinite(limit) and limit > 0 else None
                self.last_results['lim_'+key] = upper if upper is not None else -1.
                row = dict(process=name, final_states=final, sigmav_cm3s=float(rate), sigmav95_cm3s=upper)
                if upper is None:
                    row['reason'] = ('no_tabulated_limit' if valid_velocity else 'outside_dwarf_velocity_range')
                channels.append(row)
                if rate > 0:
                    total += rate
                    if tuple(sorted(final)) not in pbar_interface.PDG_CHANNELS:
                        omitted.append(dict(process=name, sigmav_cm3s=float(rate)))
            missing = sum(row['sigmav_cm3s'] for row in omitted)
            pbar_interface.record_omissions(self.last_results, 'Fermi', dict(unsupported=omitted,
                omitted_sigmav_cm3s=missing, omitted_fraction=missing/total if total else 0.))
            detail = dict(status='tabulated_channels', bound_source='Fermi-LAT dwarf channel tables',
                          mass_GeV=float(mdm), vave_indirect_cont=float(velocity),
                          combined_limit_evaluated=False, sigmav95_cm3s=None, channels=channels)
            with open(diagnostic_path, 'w') as out:
                json.dump(detail, out, indent=2, allow_nan=False)
                out.write('\n')
            return

        source_method = self.maddm_card['indirect_flux_source_method'].lower()
        self.last_results['Fermi_model_sigmav'] = (self.last_results['tot_SM_xsec']
            if source_method.startswith(('pppc', 'cosmixs')) else self.last_results['taacsID'])
        halo_vel = self.maddm_card['vave_indirect_cont']
        
        if halo_vel < self.vave_indirect_cont_range[0] or halo_vel > self.vave_indirect_cont_range[1]:
           logger.error('The DM velocity in the dwarfs halo is not in the [3*10^-6 - 1.5*10^-4]/c range - will not calculate Fermi limits!')        
           logger.error('Please rerun with the correct velocity to re-calculate the correct sigmav for Fermi limits.')
           self.last_results['Fermi_status'] = 'outside_dwarf_velocity_range'
           with open(diagnostic_path, 'w') as out:
               json.dump(dict(status=self.last_results['Fermi_status'], mass_GeV=float(mdm),
                              vave_indirect_cont=float(halo_vel)), out, indent=2)
               out.write('\n')
           return 0

        x, gammas = self.Spectra.spectra['x'] , self.Spectra.spectra['gammas']
        self.last_results['Fermi_limit_mode'] = 'combined_spectrum'
        if len(gammas) == 0:
            self.last_results['Fermi_status'] = 'missing_gamma_spectrum'
            with open(diagnostic_path, 'w') as stream:
                json.dump(dict(status='missing_gamma_spectrum', mass_GeV=float(mdm)), stream, indent=2)
                stream.write('\n')
            logger.info('Combined Fermi dSph limit unavailable: no prompt gamma spectrum')
            return
        indirect_compat.validate_spectrum(x, gammas, 'Combined gamma spectrum')

        if len(gammas):
            
            # The fast shortcut selects inclusive rates. Other methods keep the full sample.
            selection = (self.maddm_card['fermi_fast_dwarfs']
                         if self.maddm_card['sigmav_method'] == 'inclusive' else 'all')
            kwargs = dict(maj_dirac=self.norm_Majorana_Dirac(), dwarf_selection=selection)
            if getattr(self, 'Fermi', None) is None:
                self.Fermi = Fermi_bounds()
            sigmav = self.Fermi.Fermi_sigmav_lim(mdm, x, gammas, **kwargs)
            self.last_results['Fermi_sigmav'] = sigmav # returns Fermi exp UL
            self.last_results['Fermi_status'] = 'ok' if np.isfinite(sigmav) and sigmav > 0 else 'no_gamma_signal'
            if hasattr(self.Fermi, 'last_limit'):
                with open(diagnostic_path, 'w') as out:
                    detail = dict(self.Fermi.last_limit)
                    omitted = self.last_results.get('ID_omitted_channels', {}).get('Fermi', [])
                    detail.update(unsupported=omitted,
                        prediction_scope='supported_channels_only' if omitted else 'complete',
                        model_sigmav_cm3s=self.last_results['Fermi_model_sigmav'],
                        omitted_sigmav_cm3s=self.last_results.get('Fermi_omitted_sigmav', 0.),
                        warnings=pbar_interface.omission_warnings(omitted))
                    json.dump(detail, out, indent=2, allow_nan=False)
            if self.last_results['Fermi_status'] != 'ok':
                logger.warning('Combined Fermi limit unavailable: no gamma-ray signal in the likelihood energy range')
                return
            self.last_results['Fermi_n_dwarfs'] = self.Fermi.last_limit['n_dwarfs']
            self.last_results['Fermi_dwarf_selection'] = selection
                    
            sigmav_th = self.last_results['Fermi_model_sigmav']

            pvalue_nonth, like_nonth = self.Fermi.Fermi_sigmav_lim(mdm, x, gammas, sigmav_th=sigmav_th, **kwargs)
            self.last_results['pvalue_nonth'] = pvalue_nonth 
            self.last_results['like_nonth']   = like_nonth
            logger.debug('sigmav = %s , pvalue-nonth = %s , like-nonth = %s '  %(sigmav , pvalue_nonth , like_nonth ) )

            # Evaluates also the thermal scenarios likelihood and p-value when 0 < xsi < 1
            if self.last_results['xsi'] > 0 and self.last_results['xsi'] < 1:                                                                                  
               sigmav_th = sigmav_th * self.last_results['xsi']**2
               pvalue_th, like_th = self.Fermi.Fermi_sigmav_lim(mdm, x, gammas, sigmav_th=sigmav_th, **kwargs)
               self.last_results['pvalue_th'] = pvalue_th
               self.last_results['like_th']   = like_th
            
               logger.debug('sigmav = %s , p-th=%s , like-th=%s , p-nonth=%s , like-nonth=%s '  %(sigmav, pvalue_th , like_th , pvalue_nonth , like_nonth ) )


    def _pbar_process_record(self, name, rate, source):
        process = StrProcess(name, self.processes_names_map)
        return dict(process=name, sigmav_cm3s=float(rate), source=source, source_run=self.run_name,
                    initial_states=process.initial_states,
                    final_states=process._particles_pdg.get('final_states', process.final_states),
                    decay_chains=bool(process._particles_pdg.get('decay_chains'))
                                 or ',' in self.processes_names_map.get(name, ''))

    def _survey_shm_rate(self, directory, relative_speed):
        """Fixed-energy parton integration, without a separate event sample or shower."""
        me = self.me_cmd
        me.Presults = {}
        me.Gdirs = None
        with me.RunWebHandling(pjoin(self.dir_path, directory)):
            with misc.TMP_variable(banner_mod.RunCard, 'get_idbmup', lambda *args, **opts: 52):
                with misc.MuteLogger(['madgraph', 'madevent', 'cmdprint'], [40]*3):
                    try:
                        me.do_survey('%s --accuracy=0.005' % self.run_name)
                    except me5_interface.ZeroResult:
                        # MG5 survey raises this when every subprocess is outside phase space.
                        paths = indirect_compat.closed_subprocesses(me.me_dir)
                        if not paths:
                            raise
                        me.Presults = {'xsec_'+name: 0. for name in paths}
                    else:
                        if not me.Presults:
                            me.make_make_all_html_results()
        conversion = relative_speed*pb2cm3
        rows = {}
        for key, value in me.Presults.items():
            if not key.startswith('xsec_'):
                continue
            name = pbar_interface.resolve_process_name(key[5:], self.processes_names_map)
            rate = float(value)*conversion
            error = float(me.Presults.get('xerr_'+key[5:], 0.))*conversion
            if not math.isfinite(rate) or rate < 0 or not math.isfinite(error) or error < 0:
                raise RuntimeError('Invalid Galactic rate or integration error for '+name)
            rows[name] = (rate, error)
        return rows

    def _survey_dwarf_rates(self, force, directory, halo_vel, mass):
        """Retain the dwarf channel rates when no source event sample is needed."""
        rows = self.launch_indirect(force, directory, None, shm_speed=math.sqrt(3.)*halo_vel)
        if not rows:
            raise RuntimeError('No MadEvent channel rates from '+directory)
        valid_velocity = self.vave_indirect_cont_range[0] <= halo_vel <= self.vave_indirect_cont_range[1]
        for name, (rate, error) in rows.items():
            process = StrProcess(name, self.processes_names_map)
            self.str_processes[name] = process
            self.last_results['taacsID#'+name] = rate
            self.last_results['err_taacsID#'+name] = error
            self.last_results['lim_taacsID#'+name] = (self.limits.ID_max(mass, '.'.join(process.final_states))
                if valid_velocity and (self.is_spectral_finalstate(process) or
                    pbar_interface.card_value(self.maddm_card, 'dwarf_limits', True)) else -1.)
            self.indirect_directories_cross_section_contribution[directory] += rate

    def _collect_shm_rates(self, force):
        """One set of channel averages for the Galactic analyses of this run."""
        profile_name = halo_model.velocity_profile(self.maddm_card).name
        want_cont = bool(self.mode['indirect'])
        names = self.proc_characteristics['indirect_detection_asked_processes']
        expected = {n for n in names if want_cont or
                    self.is_spectral_finalstate(StrProcess(n, self.processes_names_map))}
        averaged = {n: (v, 0., 'inclusive_'+profile_name) for n, v in self._mw_shm_fortran_rates.items() if n in expected}
        directories = [d for d, exists in self.indirect_directories.items() if exists
                       and (want_cont or 'line' in d) and not (self._two2twoLO and 'tree' in d)]
        original_name = self.run_name
        for directory in directories:
            if not self.in_scan_mode and not self.multinest_running:
                logger.info('Averaging %s rates over the shared Galactic profile %s (%d speeds)',
                            directory, profile_name, len(self._mw_shm_rule))
            path = pjoin(self.dir_path, directory, 'Cards', 'run_card.dat')
            with open(path, 'rb') as stream:
                original_card = stream.read()
            sums = {}
            try:
                for i, (u, weight) in enumerate(self._mw_shm_rule, 1):
                    self.run_name = '%s_shm_%03d' % (original_name, i)
                    rows = self.launch_indirect(force, directory, None, shm_speed=u)
                    if not rows:
                        raise RuntimeError('No channel rates from %s at v_rel/c=%.8g' % (directory, u))
                    if i == 1:
                        sums = {n: (0., 0.) for n in rows}
                    elif rows.keys() != sums.keys():
                        raise RuntimeError('MadEvent channel list changed between halo integration speeds')
                    for name, (rate, error) in rows.items():
                        v, var = sums[name]
                        sums[name] = (v+weight*rate, var+(weight*error)**2)
            finally:
                self.run_name = original_name
                with open(path, 'wb') as stream:
                    stream.write(original_card)
            for name, (rate, variance) in sums.items():
                if name in expected:
                    previous = averaged.get(name)
                    source = directory+'_'+profile_name+'_survey'
                    if previous is not None:
                        rate += previous[0]
                        variance += previous[1]**2
                        source = previous[2]+'+'+source
                    averaged[name] = (rate, math.sqrt(variance), source)
        missing = expected-averaged.keys()
        if missing or not averaged:
            raise RuntimeError('Missing Galactic velocity-averaged rates for: '+(', '.join(sorted(missing)) or 'all channels'))
        return [dict(self._pbar_process_record(n, averaged[n][0], averaged[n][2]),
                     integration_error_cm3s=averaged[n][1]) for n in names if n in averaged]

    def _get_milky_way_rates(self, force):
        if getattr(self, '_milky_way_rate_error', None) is not None:
            raise RuntimeError(self._milky_way_rate_error)
        if getattr(self, '_milky_way_rates', None) is None:
            try:
                self._milky_way_rates = self._collect_pbar_rates(force)
            except (ValueError, KeyError, OSError, RuntimeError, MadGraph5Error) as error:
                self._milky_way_rate_error = str(error)
                raise RuntimeError(str(error)) from error
        return self._milky_way_rates

    def _mw_velocity_info(self):
        rule = getattr(self, '_mw_shm_rule', None)
        if rule is not None:
            profile = halo_model.velocity_profile(self.maddm_card)
            return dict(**profile.metadata(), velocity_model='halo', nodes=len(rule),
                        velocity=halo_model.rms_speed(rule), rate_velocity_convention='RMS relative speed / c')
        return dict(velocity_model='fixed',
                    velocity=pbar_interface.card_value(self.maddm_card, 'vave_indirect_pbar', .00075),
                    rate_velocity_convention='legacy MadDM vave / c')

    def _collect_pbar_rates(self, force=False):
        """Calculate independent MW rates, restoring dwarf/line state and cards."""
        if getattr(self, '_mw_shm_rule', None) is not None:
            return self._collect_shm_rates(force)
        # Exact reuse is valid only when the same velocity was requested for
        # every required process. Never infer velocity independence from BRs.
        if not self._two2twoLO:
            names = self.proc_characteristics['indirect_detection_asked_processes']
            target = self.maddm_card['vave_indirect_pbar']
            reusable = bool(names)
            for name in names:
                process = StrProcess(name, self.processes_names_map)
                source_velocity = self.maddm_card['vave_indirect_line' if self.is_spectral_finalstate(process)
                                                   else 'vave_indirect_cont']
                rate = self.last_results.get('taacsID#'+name)
                if source_velocity != target or rate is None or not math.isfinite(rate) or rate < 0:
                    reusable = False
                    break
            if reusable:
                logger.info('Reusing existing channel rates for pbar: requested velocities are identical')
                return [self._pbar_process_record(name, self.last_results['taacsID#'+name],
                                                  'same_velocity_reuse') for name in names]
        records = []
        if self._two2twoLO:
            rates = getattr(self, '_pbar_fortran_rates', {})
            if not rates:
                raise RuntimeError('No Milky Way inclusive rates found. Regenerate the model output with this plugin.')
            records.extend(self._pbar_process_record(name, rate, 'inclusive_Milky_Way')
                           for name, rate in rates.items())
        directories = [d for d, exists in self.indirect_directories.items()
                       if exists and not (self._two2twoLO and 'tree' in d)]
        original_results, original_processes = self.last_results, self.str_processes
        original_name = self.run_name
        original_contributions = self.indirect_directories_cross_section_contribution
        backup = {}
        try:
            self.run_name = original_name + '_pbar'
            suffix = 2
            while any(os.path.exists(pjoin(self.dir_path, d, 'Events', self.run_name)) for d in directories):
                self.run_name = original_name + '_pbar_%02d' % suffix
                suffix += 1
            self.str_processes = dict(original_processes)
            self.indirect_directories_cross_section_contribution = dict.fromkeys(self.indirect_directories, 0.)
            for directory in directories:
                for card_name in ('run_card.dat', 'reweight_card.dat'):
                    path = pjoin(self.dir_path, directory, 'Cards', card_name)
                    backup[path] = None
                    if os.path.isfile(path):
                        with open(path, 'rb') as stream:
                            backup[path] = stream.read()
                self.last_results = {}
                speed = self.maddm_card['vave_indirect_pbar']
                if pbar_interface.card_value(self.maddm_card, 'sigmav_method') == 'madevent':
                    rows = self.launch_indirect(force, directory, None, shm_speed=math.sqrt(3.)*speed)
                    records.extend(dict(self._pbar_process_record(name, rate, directory+'_survey'),
                                        integration_error_cm3s=error) for name, (rate, error) in rows.items())
                else:
                    self.launch_indirect(force, directory, speed)
                    records.extend(self._pbar_process_record(key[len('taacsID#'):], rate, directory)
                                   for key, rate in self.last_results.items() if key.startswith('taacsID#'))
        finally:
            self.last_results, self.str_processes = original_results, original_processes
            self.run_name = original_name
            self.indirect_directories_cross_section_contribution = original_contributions
            for path, content in backup.items():
                if content is not None:
                    with open(path, 'wb') as stream:
                        stream.write(content)
                elif os.path.isfile(path):
                    os.remove(path)
            # launch_indirect reloads run cards on its next call.
        if not records:
            raise RuntimeError('No generated annihilation rates available for antiprotons')
        missing = set(self.proc_characteristics['indirect_detection_asked_processes']) - set(r['process'] for r in records)
        if missing:
            raise RuntimeError('Missing Milky Way rates for generated processes: %s' % ', '.join(sorted(missing)))
        return records

    def _showered_source(self):
        return self.maddm_card['indirect_flux_source_method'].lower() in ('pythia8', 'vincia')

    def _showered_continuum_rates(self, records):
        return [row for row in records if
                self.last_results.get('taacsID#'+row['process'], 0.) > 0 and
                not self.is_spectral_finalstate(self.str_processes[row['process']])]

    def _transport_shower(self, species, mdm, records):
        """Build one transported injection per species and reuse it across analyses."""
        if species not in self._shower_transport:
            particle = {'pbar': 'antiprotons', 'dbar': 'antideuterons'}[species]
            method = self.maddm_card['indirect_flux_source_method'].lower()
            factor = self.norm_Majorana_Dirac()
            if self._showered_source():
                spectra = self.Spectra.spectra
                if species == 'dbar' and not len(spectra.get(particle, ())):
                    particle = 'antideuterons_AWF'  # Pythia comparison mode.
                logx, yields = spectra.get('log10x', []), spectra.get(particle, [])
                source_method = {'pythia8': 'Pythia8', 'vincia': 'Vincia'}[method]
                continuum = self._showered_continuum_rates(records)
                rate = sum(row['sigmav_cm3s'] for row in continuum)
                omitted = [dict(process=row['process'], sigmav_cm3s=row['sigmav_cm3s'],
                                reason='continuum process without a shower contribution')
                           for row in records if row not in continuum and row['sigmav_cm3s'] > 0.
                           and not self.is_spectral_finalstate(self.str_processes[row['process']])]
                missing_rate = sum(row['sigmav_cm3s'] for row in omitted)
                all_rate = rate + missing_rate
                mixture = dict(status='ok' if rate else 'zero_rate', total_sigmav_cm3s=rate,
                               all_channels_sigmav_cm3s=all_rate, branching={}, unsupported=omitted,
                               omitted_sigmav_cm3s=missing_rate,
                               omitted_fraction=missing_rate/all_rate if all_rate else 0., warnings=[
                                   'The shower spectral shape is generated at the continuum velocity. '
                                   'Its normalization uses the Milky Way rate of the showered processes.']
                               + pbar_interface.omission_warnings(omitted))
                if all_rate and not rate:
                    raise source_transport.TransportUnavailable('No Milky Way continuum channel has a matching shower')
            else:
                source_method = 'CosmiXs' if method == 'cosmixs' else 'PPPC4DMID'
                candidates = self.proc_characteristics['dm_candidate']
                mixture = pbar_interface.channel_mixture(records, candidates[0], factor)
                if mixture['status'] not in ('ok', 'zero_rate'):
                    raise source_transport.TransportUnavailable('No supported tabulated injection for ' + species)
                logx, yields = [], []
                if mixture['status'] == 'ok':
                    kind = {'cosmixs': 'ew', 'pppc4dmid_ew': 'pppc_ew'}.get(method, 'pppc')
                    directory = self.options.get('pppc4dmid_path')
                    tables = self.Spectra.load_tabulated_sourcespectra(directory, kind=kind) if directory else None
                    if tables is None or particle not in tables:
                        raise source_transport.TransportUnavailable('Missing ' + source_method + ' injection table for ' + species)
                    logx = np.log10(tables['x'])
                    columns = tables[particle][str(tables['Masses'][0])]
                    aliases = {'nu_e_nu_e': 'nu_e', 'nu_mu_nu_mu': 'nu_mu',
                               'nu_tau_nu_tau': 'nu_tau', 'AA': 'gammagamma', 'AZ': 'gammaZ'}
                    yields = np.zeros_like(logx)
                    missing = []
                    for channel, fraction in mixture['branching'].items():
                        name = aliases.get(channel, channel)
                        if channel in ('uu', 'dd', 'ss') and name not in columns:
                            name = 'qq'
                        if name not in columns:
                            missing.append(channel)
                            continue
                        yields += fraction * self.Spectra.interpolate_spectra(tables, mdm, particle, name)
                    if missing:
                        missing_fraction = sum(mixture['branching'][channel] for channel in missing)
                        covered_fraction = 1. - missing_fraction
                        if covered_fraction <= 0.:
                            raise source_transport.TransportUnavailable(
                                'No ' + source_method + ' injection for ' + species + ': ' + ', '.join(missing))
                        omitted = [dict(process=channel, sigmav_cm3s=mixture['partial_rates_cm3s'][channel],
                                        reason='no ' + source_method + ' injection for ' + species)
                                   for channel in missing]
                        mixture['unsupported'].extend(omitted)
                        mixture['warnings'].extend(pbar_interface.omission_warnings(omitted))
                        mixture['omitted_sigmav_cm3s'] += sum(row['sigmav_cm3s'] for row in omitted)
                        mixture['omitted_fraction'] = mixture['omitted_sigmav_cm3s']/mixture['all_channels_sigmav_cm3s']
                        mixture['total_sigmav_cm3s'] *= covered_fraction
                        mixture['branching'] = {channel: fraction/covered_fraction
                                                for channel, fraction in mixture['branching'].items()
                                                if channel not in missing}
                        yields /= covered_fraction
            if mixture['status'] == 'zero_rate':
                logx, yields = [-2., -1.], [0., 0.]
            mixture['prediction_scope'] = 'runtime_continuum_spectrum'
            path = getattr(self, '_propagation_card', source_transport.DEFAULT_CARD)
            template = source_transport.build_template(
                species, mdm, logx, yields, factor, self.maddm_card,
                propagation_card=path, source_method=source_method)
            template.metadata['spectrum_species'] = particle
            if self._showered_source():
                template.metadata['spectrum_vave_over_c'] = self.maddm_card['vave_indirect_cont']
            self._shower_transport[species] = (mixture, template)
        return self._shower_transport[species]

    def calculate_pbar_limits(self, mdm, force=False):
        """Combine two-body MW channels and profile the AMS-02 pbar likelihood."""
        halo = self._mw_velocity_info()
        velocity = halo['velocity']
        level = getattr(self, '_output_level', 'all')
        self.last_results.update(pbar_interface.empty_observables(velocity))
        if not pbar_interface.card_value(self.maddm_card, 'pbar_limits', True):
            self.last_results['AMS02_pbar_status'] = 'disabled'
            self._pbar_result = {'status': 'disabled'}
            pbar_interface.write_outputs(pjoin(self.dir_path, 'output', self.run_name),
                                         self._pbar_result, detailed=False)
            return
        result = dict(status='not_evaluated', velocity=float(velocity))
        try:
            if len(self.proc_characteristics['dm_candidate']) != 1:
                raise ValueError('Antiproton table matching requires one DM species')
            if halo['velocity_model'] == 'fixed' and not 0. < velocity < .01:
                raise ValueError('Require 0 < vave_indirect_pbar < 0.01')
            records = self._get_milky_way_rates(force)
            if getattr(self, 'mode', {}).get('indirect') == 'sigmav':
                result = pbar_interface.evaluate_channel_limits(mdm, records,
                    self.proc_characteristics['dm_candidate'][0], self.norm_Majorana_Dirac(),
                    self.last_results['xsi'], self.maddm_card, self.limits.PBAR_max)
                for warning in result.get('configuration_warnings', ()):
                    self._warn_dd_once('pbar_rate_table', warning)
            else:
                if not hasattr(self, '_pbar_engine'):
                    self._pbar_engine = pbar_interface.AntiprotonLimits()
                runtime = self._transport_shower('pbar', mdm, records) if self.mode['indirect'] == 'flux_earth' else None
                result = self._pbar_engine.evaluate(mdm, records,
                    self.proc_characteristics['dm_candidate'][0], self.norm_Majorana_Dirac(),
                    self.last_results['xsi'], self.maddm_card, runtime=runtime)
        except source_transport.TransportUnavailable as error:
            result = dict(status='transport_unavailable', reason=str(error), velocity=float(velocity))
            logger.warning('AMS-02 antiproton bound unavailable: %s', error)
        except (ImportError, ValueError, RuntimeError, KeyError, TypeError, OSError, OverflowError) as error:
            result = dict(status='calculation_error', reason=str(error), velocity=float(velocity))
            logger.warning('AMS-02 antiproton bound unavailable: %s', error)
        result.update(halo)
        self.last_results.update(pbar_interface.observables(result, velocity))
        self._pbar_result = result
        pbar_interface.record_omissions(self.last_results, 'AMS02_pbar', result)
        flux_mode = self.mode['indirect'] != 'sigmav'
        pbar_interface.write_outputs(pjoin(self.dir_path, 'output', self.run_name), result,
                                     getattr(self, '_pbar_engine', None), detailed=level != 'off')
        try:
            plot = pbar_interface.save_plot(pjoin(self.dir_path, 'output', self.run_name),
                    enabled=flux_mode and level == 'all' and pbar_interface.card_value(self.maddm_card, 'pbar_plot', True))
            if plot:
                logger.info('AMS-02 antiproton comparison saved in: %s', plot)
        except (ImportError, ValueError, OSError, RuntimeError) as error:
            logger.warning('Antiproton plot unavailable: %s', error)
        if result['status'] not in ('ok', 'tabulated_channels'):
            logger.warning('AMS-02 antiproton status: %s (see AMS02_pbar_limits.json)', result['status'])

    def calculate_dbar_events(self, mdm, force=False):
        """Use the same MW partial rates, independently of pbar likelihood availability."""
        self.last_results.update(dbar_interface.empty_observables())
        result = dict(status='disabled', **pbar_interface.cr_config.selection(self.maddm_card))
        if pbar_interface.card_value(self.maddm_card, 'dbar_events', True):
            try:
                if len(self.proc_characteristics['dm_candidate']) != 1:
                    raise ValueError('Dbar matching requires one DM species')
                records = self._get_milky_way_rates(force)
                if not hasattr(self, '_dbar_engine'):
                    self._dbar_engine = dbar_interface.AntideuteronEvents()
                runtime = self._transport_shower('dbar', mdm, records) if self.mode['indirect'] == 'flux_earth' else None
                result = self._dbar_engine.evaluate(mdm, records,
                    self.proc_characteristics['dm_candidate'][0], self.norm_Majorana_Dirac(),
                    self.last_results['xsi'], self.maddm_card, getattr(self, '_pbar_result', None),
                    runtime=runtime)
                result.update(self._mw_velocity_info())
            except source_transport.TransportUnavailable as error:
                result.update(status='transport_unavailable', reason=str(error))
                logger.warning('Dbar event forecast unavailable: %s', error)
            except (ImportError, ValueError, RuntimeError, KeyError, TypeError, OSError, OverflowError) as error:
                result = dict(status='calculation_error', reason=str(error))
                logger.warning('Dbar event forecast unavailable: %s', error)
        self._dbar_result = result
        pbar_interface.record_omissions(self.last_results, 'Dbar', result)
        self.last_results.update(dbar_interface.observables(result))
        level = getattr(self, '_output_level', 'all')
        dbar_interface.write_outputs(pjoin(self.dir_path, 'output', self.run_name), result,
                                     detailed=level != 'off')
        if level == 'all' and pbar_interface.card_value(self.maddm_card, 'dbar_plot', True):
            try:
                dbar_interface.save_plot(pjoin(self.dir_path,'output',self.run_name),result)
            except (ImportError,ValueError,RuntimeError,OSError) as error:
                logger.warning('Dbar plot unavailable: %s',error)

    def calculate_gce_fit(self, mdm, force=False):
        if self.mode['indirect'] == 'sigmav':
            return
        result = dict(status='disabled')
        if pbar_interface.card_value(self.maddm_card, 'gce_fit', True):
            try:
                method = self.maddm_card['indirect_flux_source_method'].lower()
                showered = self._showered_source()
                runtime, source = None, None
                if showered:
                    spectra = self.Spectra.spectra
                    x, photons = spectra.get('x', []), spectra.get('gammas', [])
                    if len(x) > 1 and len(photons) == len(x):
                        photon_spectrum = indirect_compat.photon_spectrum(mdm, x, photons)
                        runtime = lambda e: np.array([photon_spectrum(float(v)) for v in np.atleast_1d(e)])
                        source = 'MadDM %s prompt continuum photon spectrum' % method
                if showered and runtime is None:
                    result = dict(status='missing_shower_spectrum', reason=(
                        'GCE in flux mode requires the prompt photon spectrum from a completed Pythia8/Vincia shower.'))
                else:
                    records = self._get_milky_way_rates(force)
                    if not hasattr(self, '_gce_engine'):
                        self._gce_engine = gce_interface.GCEFit(load_cosmixs=runtime is None)
                    if runtime is not None:
                        # Only continuum processes with a nonzero contribution to the
                        # generated source spectrum are represented in this template.
                        records = self._showered_continuum_rates(records)
                    result = self._gce_engine.evaluate(
                        mdm, records, self.proc_characteristics['dm_candidate'][0],
                        self.norm_Majorana_Dirac(), self.maddm_card,
                        runtime_spectrum=runtime, runtime_source=source)
                    result.update(self._mw_velocity_info())
                    if runtime is not None and result['status'] == 'ok':
                        source_velocity = self.maddm_card['vave_indirect_cont']
                        result['spectrum_vave_over_c'] = source_velocity
                        if (result['velocity_model'] == 'halo' or
                                source_velocity != result['velocity']):
                            result['assumptions'].append(
                                'The Pythia/Vincia spectral shape was generated at the continuum velocity. '
                                'The model normalization uses the covered-channel Milky Way rate. '
                                'The same shape is assumed for both velocity prescriptions.')
            except (ValueError,RuntimeError,KeyError,TypeError,OSError,OverflowError) as error:
                result = dict(status='calculation_error', reason=str(error))
                logger.warning('GCE fit unavailable: %s', error)
        self._gce_result=result
        pbar_interface.record_omissions(self.last_results, 'GCE', result)
        self.last_results.update(gce_interface.observables(result))
        out=pjoin(self.dir_path,'output',self.run_name)
        level = getattr(self, '_output_level', 'all')
        gce_interface.write_outputs(out, result, plot=False,
                                    detailed=level != 'off' and result.get('status') != 'disabled')
        if level == 'all' and result.get('status') == 'ok' and pbar_interface.card_value(self.maddm_card, 'gce_plot', True):
            try:
                gce_interface.save_plot(out, result)
            except (ImportError,ValueError,RuntimeError,OSError) as error:
                logger.warning('GCE plot unavailable: %s',error)

    def calculate_cr_earth(self, mdm, force=False, *, species_list):
        """Save the Galactic charged fluxes and their top-of-atmosphere counterparts."""
        out = pjoin(self.dir_path, 'output', self.run_name)
        if not hasattr(self, '_cr_earth_engine'):
            self._cr_earth_engine = cr_earth.EarthFluxes()
        results = {}
        for species in species_list:
            try:
                candidates = self.proc_characteristics['dm_candidate']
                if len(candidates) != 1:
                    raise ValueError('Charged-flux calculations require one DM species')
                factor = self.norm_Majorana_Dirac()
                records = self._get_milky_way_rates(force)
                mixture, template = self._transport_shower(species, mdm, records)
                results[species] = self._cr_earth_engine.evaluate(
                    species, mdm, mixture, factor, self.last_results['xsi'], self.maddm_card,
                    getattr(self, '_pbar_result', None), template=template)
                pbar_interface.record_omissions(self.last_results, 'CR_Earth', mixture)
            except source_transport.TransportUnavailable as error:
                results[species] = dict(status='transport_unavailable', reason=str(error))
            except (ValueError, KeyError, OSError, TypeError, RuntimeError) as error:
                results[species] = dict(status='calculation_error', reason=str(error))
            results[species].update(self._mw_velocity_info())
        self._cr_earth_summary = cr_earth.write_outputs(out, results,
            detailed=getattr(self, '_output_level', 'all') != 'off')

    def print_pbar_results(self):
        """Print explicit exclusions; -1/unavailable never means allowed."""
        status = self.last_results.get('AMS02_pbar_status', 'not_evaluated')
        setup = pbar_interface.cr_config.selection(self.maddm_card)
        result = getattr(self, '_pbar_result', {})
        logger.info('====== AMS-02 antiprotons: %s / %s',
                    result.get('propagation', setup['propagation']), result.get('halo', setup['halo']))
        if status == 'tabulated_channels':
            logger.info('*** Print partial <sigma v> [cm^3 s^-1] with BR=1 AMS-02 pbar limits')
            for row in self._pbar_result['channels']:
                if row['sigmav_cm3s'] <= 1.e-100:
                    continue
                self.print_ind(row['process'], row['thermal_sigmav_cm3s'], row['sigmav_cm3s'],
                               row['sigmav95_cm3s'], exp='AMS-02 pbar', thermal=self.last_results['xsi'] < 1.)
            logger.info('Individual channel comparisons; no combined mixed-channel bound is evaluated in sigmav mode.')
            return
        if status != 'ok':
            logger.info('AMS-02 pbar: NOT EVALUATED (%s)', status)
            return
        logger.info('AMS-02 pbar model <sigma v> = %.6e cm^3/s (full local DM density)',
                    self.last_results['AMS02_pbar_model_sigmav'])
        logger.info('AMS-02 pbar 95%% <sigma v> upper limit = %.6e cm^3/s',
                    self.last_results['AMS02_pbar_sigmav'])
        for label, flag, key in [('All DM', 'AMS02_pbar_excluded', 'AMS02_pbar_q'),
                                 ('Thermal', 'AMS02_pbar_excluded_thermal', 'AMS02_pbar_q_thermal')]:
            if label == 'Thermal' and self.last_results['xsi'] >= 1.:
                continue
            logger.info('AMS-02 pbar %s: %s (q_upper = %.6g)', label,
                        'EXCLUDED' if self.last_results[flag] == 1. else 'ALLOWED',
                        self.last_results[key])
        if self.last_results['AMS02_pbar_norm_upper'] <= .80001:
            logger.info('Secondary normalization reaches its lower hard bound at the upper limit.')
        logger.info('Conditional limit: diagonal supplied errors, effective solar modulation; see diagnostic JSON for input assumptions.')

    def save_pbar_summary(self, out):
        if self.last_results.get('AMS02_pbar_status') == 'disabled':
            out.write('\n# AMS-02 antiproton analysis disabled; no bound evaluated\nAMS02_pbar_status = disabled\n')
            return
        setup = pbar_interface.cr_config.selection(self.maddm_card)
        result = getattr(self, '_pbar_result', {})
        out.write('\n# AMS-02 antiprotons: %s / %s, 95%% one-sided profile bound\n' %
                  (result.get('propagation', setup['propagation']), result.get('halo', setup['halo'])))
        out.write('AMS02_pbar_status = %s\n' % self.last_results.get('AMS02_pbar_status', 'not_evaluated'))
        if self.last_results.get('AMS02_pbar_status') == 'tabulated_channels':
            out.write('# Individual channel comparisons; no combined mixed-channel bound\n')
            out.write('AMS02_pbar_velocity = %.10e # %s\n' % (self.last_results['AMS02_pbar_velocity'],
                      self._mw_velocity_info()['rate_velocity_convention']))
            for row in self._pbar_result['channels']:
                verdict = 'NO LIMIT' if row['excluded'] is None else ('EXCLUDED' if row['excluded'] else 'ALLOWED')
                thermal = 'NO LIMIT' if row['excluded_thermal'] is None else ('EXCLUDED' if row['excluded_thermal'] else 'ALLOWED')
                out.write('%s [sigmav_MW, sigmav95] = [%.10e, %.10e]  AllDM=%s  Thermal=%s\n' %
                          (row['process'], row['sigmav_cm3s'], row['sigmav95_cm3s'], verdict, thermal))
            for warning in result.get('configuration_warnings', ()):
                out.write('# %s\n' % warning)
            out.write('# Channel diagnostics: AMS02_pbar_limits.json\n')
            return
        if result.get('reason'):
            out.write('# %s\n' % result['reason'])
        out.write('# Rates: UL95=upper limit; best_fit=data-fitted amplitude; model=coupling prediction.\n')
        out.write('# q_upper is a likelihood-ratio statistic, not a p-value; zero below the best fit.\n')
        out.write('# Thermal means multiplying the model rate by xsi^2; xsi=1 gives identical statistics.\n')
        for key in pbar_interface.NUMERIC_KEYS:
            if key in pbar_interface.LEGACY_KEYS:
                continue  # aliases remain available in scan observables for compatibility
            comment = pbar_interface.RESULT_COMMENTS.get(key, '')
            if key == 'AMS02_pbar_velocity':
                comment = self._mw_velocity_info()['rate_velocity_convention']
            out.write('%s = %.10e%s\n' % (key, self.last_results.get(key, -1.), ' # '+comment if comment else ''))
        for channel, fraction in sorted(getattr(self, '_pbar_result', {}).get('branching', {}).items()):
            out.write('AMS02_pbar_BR_%s = %.10e\n' % (channel, fraction))
        status = self.last_results.get('AMS02_pbar_status')
        for label, key in [('AllDM', 'AMS02_pbar_excluded'), ('Thermal', 'AMS02_pbar_excluded_thermal')]:
            flag = self.last_results.get(key, -1.)
            verdict = ('EXCLUDED' if flag == 1. else 'ALLOWED') if status == 'ok' else 'NOT EVALUATED'
            out.write('AMS02_pbar_%s = %s\n' % (label, verdict))
        out.write('# Fit diagnostics: AMS02_pbar_limits.json\n')
        if status == 'ok' and getattr(self, '_output_level', 'all') != 'off':
            out.write('# Flux components: AMS02_pbar_fluxes.dat\n')

    def launch_spectral_computations(self, mdm):
        """running the indirect detection for spectral features"""
        profiles = {
            'gnfw'      : PROFILES.NFW,
            'nfw'       : lambda **kwargs: (kwargs.pop('gamma', None), PROFILES.NFW(gamma = 1.0, **kwargs))[1], # to make canonical nfw keeping the freedom of kwargs, we need to pop "gamma" from kwargs and set it explicitly: make a lambda and built a tuple inside it: kwargs.pop modifies the dictionary and PROFILES.NFW(gamma=1.0, **kwargs) uses the modified kwargs because the tuple is instantiated and then processed, the [1] element is then returned from the lambda
            'einasto'   : PROFILES.Einasto,
            'isothermal': PROFILES.Isothermal,
            'burkert'   : PROFILES.Burkert
        }
        # set the default Fermi-LAT 2015 ROI for each profile (for HESS only one ROI)
        fermilat_2015_rois_default = {
            'gnfw'      : 3.,
            'nfw'       : 41.,
            'einasto'   : 16.,
            'isothermal': 90.,
            'burkert'   : 90. 
        }
        if self.maddm_card['roi_fermi_2015'] == 'default':
            roi_fermi_2015 = fermilat_2015_rois_default[self.maddm_card['profile']]
        else:
            roi_fermi_2015 = int(self.maddm_card['roi_fermi_2015'].strip('rR'))

        ### Fill list with GammaLineExperiment
        if not self.in_scan_mode:
            self.line_experiments = GammaLineExperimentsList()
            r_sun = self.maddm_card['r_sun']
            rho_sun = pbar_interface.cr_config.local_density(self.maddm_card)
            fermi_dataset = self.maddm_card['fermi_line_dataset']
            hess_dataset = self.maddm_card['hess_line_dataset']
            factor = self.norm_Majorana_Dirac() / 4.
            for dataset in (fermi_dataset, hess_dataset):
                if dataset in ('foster', 'fermi15', 'hess2026'):
                    experiment = PublishedGammaLineExperiment(
                        dataset, factor, rho_sun, self.maddm_card['foster_line_profile'])
                    self.line_experiments.append(experiment, experiment.roi)
            ### Fermi-LAT 2015
            log_masses = [-0.939, -0.818, -0.69, -0.562, -0.438, -0.313, -0.188, -0.0638, 0.0608, 0.188, 0.313, 0.438, 0.562, 0.687, 0.812, 0.936, 1.06, 1.19, 1.31, 1.44, 1.56, 1.69, 1.81, 1.94, 2.06, 2.19, 2.31, 2.44, 2.56, 2.69]
            e_resolution = [0.14, 0.122, 0.109, 0.0929, 0.0852, 0.0748, 0.0686, 0.0629, 0.059, 0.0581, 0.0543, 0.0505, 0.0457, 0.0424, 0.04, 0.0381, 0.0371, 0.0352, 0.0343, 0.0333, 0.0324, 0.0319, 0.0319, 0.0324, 0.0324, 0.0329, 0.0338, 0.0348, 0.0348, 0.0343]
            if HAS_SCIPY: # so that it does nothing in case scipy is missing: later the program would not use this function
                resolution_interp_func = interp1d(log_masses, e_resolution, kind = 'linear')
                def energy_resolution_fermi_line_2015(m):
                    if np.log10(m) <= -0.939:
                        return resolution_interp_func(-0.939)
                    elif np.log10(m) >= 2.69:
                        return resolution_interp_func(2.69)
                    else:
                        return resolution_interp_func(np.log10(m))
            else:
                def energy_resolution_fermi_line_2015(m):
                    return -1.

            self.line_experiments.append(
                experiment = GammaLineExperiment(
                    name                  = "Fermi-LAT_2015",
                    energy_resolution     = energy_resolution_fermi_line_2015,
                    detection_range       = [0.214, 462.],
                    roi_list              = line_experiments_regions_of_interest["Fermi-LAT_2015"],
                    majorana_dirac_factor = self.norm_Majorana_Dirac() / 4., # divide by 4, because that methods return 4 if Majorana, 8 if Dirac
                    check_profile_message = lambda is_optimized, roi: {True: "", False: "ROI %d is not optimized for this profile!" % roi}.get(is_optimized),
                    arxiv_number          = "1506.00013",
                    hidden                = (fermi_dataset != 'fermi2015' or
                                             self.maddm_card['toggle_fermi_2015'] == 'off')
                ),
                roi_to_analyse = roi_fermi_2015
            )
            ### HESS 2018
            self.line_experiments.append(
                experiment = GammaLineExperiment(
                    name                  = "HESS_2018",
                    energy_resolution     = lambda m: 0.1,
                    detection_range       = [306.9, 63850.],
                    roi_list              = line_experiments_regions_of_interest["HESS_2018"],
                    majorana_dirac_factor = self.norm_Majorana_Dirac() / 4., # divide by 4, because that methods return 4 if Majorana, 8 if Dirac
                    check_profile_message = lambda is_optimized, roi: {True: "", False: "The chosen profile is not the default for this ROI"}.get(is_optimized),
                    arxiv_number          = "1805.05741",
                    hidden                = (hess_dataset != 'hess2018' or
                                             self.maddm_card['toggle_hess_2018'] == 'off')
                ),
                roi_to_analyse = 1.
            )
            ### TEMPLATE EXPERIMENT
            template_roi = self.maddm_card["template_line_experiment_roi"]
            template_profile = profiles[self.maddm_card['template_line_experiment_profile']](
                r_s     = self.maddm_card['template_line_experiment_r_s'],
                gamma   = self.maddm_card['template_line_experiment_gamma'],
                alpha   = self.maddm_card['template_line_experiment_alpha'],
                rho_sun = rho_sun,
                r_sun   = r_sun
            )
            self.line_experiments.append(
                experiment = GammaLineExperiment(
                    name                  = self.maddm_card["template_line_experiment_name"],
                    energy_resolution     = lambda m: self.maddm_card["template_line_experiment_energy_resolution"],
                    detection_range       = [self.maddm_card["template_line_experiment_detection_range_min"], self.maddm_card["template_line_experiment_detection_range_max"]],
                    roi_list              = RegionOfInterestList([
                        RegionOfInterest(
                            amplitude=template_roi,
                            default_profile=template_profile,
                            upper_limit_label="22.22_template",
                            jfactor_strategy=self.maddm_card["template_line_experiment_jfactor_strategy"],
                            mask_latitude = self.maddm_card["template_line_experiment_mask_latitude"], # deg
                            mask_longitude = self.maddm_card["template_line_experiment_mask_longitude"], # deg
                            mask_inner_amplitude = self.maddm_card["template_line_experiment_mask_inner_angle"], # deg
                            cached_jfactors={},
                            r_max=np.inf if self.maddm_card['template_line_experiment_r_max'] == "inf" else self.maddm_card['template_line_experiment_r_max'],
                        ),
                    ]),
                    majorana_dirac_factor = self.norm_Majorana_Dirac() / 4., # divide by 4, because that methods return 4 if Majorana, 8 if Dirac
                    check_profile_message = lambda is_optimized, roi: {True: "", False: "The chosen profile is not the default for this ROI"}.get(is_optimized),
                    arxiv_number          = self.maddm_card["template_line_experiment_arxiv"],
                    hidden                = (self.maddm_card['toggle_template_line_experiment'] == 'off')
                ),
                roi_to_analyse = template_roi
            )
            if (self.maddm_card['template_line_experiment_constraints_file'] != 'None') and (self.maddm_card['toggle_template_line_experiment'] != 'off'):
                self.limits._id_limit_file['22.22_template'] = pjoin(MDMDIR, 'ExpData', self.maddm_card['template_line_experiment_constraints_file'])
                self.limits._id_limit_file_flux['22.22_template'] = pjoin(MDMDIR, 'ExpData', self.maddm_card['template_line_experiment_constraints_file'])
                self.limits._id_limit_vel['22.22_template'] = self.vave_indirect_line_range[-1]
                logger.info("Reload constraints to include new gamma ray line experiment...")
                self.limits.load_constraints()
              
        # find profile
        density_profile = profiles[self.maddm_card['profile']](
            r_s     = self.maddm_card['r_s'],
            gamma   = self.maddm_card['gamma'],
            alpha   = self.maddm_card['alpha'],
            rho_sun = pbar_interface.cr_config.local_density(self.maddm_card),
            r_sun   = self.maddm_card['r_sun']
        )
        # fill last_results with the profile parameters
        self.last_results["density_profile"] = density_profile
        # check scipy
        if HAS_SCIPY is False:
            logger.warning("scipy module not available, line limits computation is disabled.")
            return
        # check halo velocity
        halo_vel = self.maddm_card['vave_indirect_line']
        # if not (halo_vel > self.vave_indirect_line_range[0] and halo_vel < self.vave_indirect_line_range[1]):
        #     logger.warning('The DM velocity in the galactic center is not in the [%.3e - %.3e] c range - line limits application is this case is not guaranteed.' % (self.vave_indirect_line_range[0], self.vave_indirect_line_range[1]))        
        #     for line_exp in self.line_experiments:
        #         str_part = "line_%s_" % line_exp.get_name()    
        #         self.last_results[str_part + "Jfactor"] = -1
        #     return 0   
        logger.info("Calculating line limits from " + ', '.join([name.replace('_', ' ') for name in self.line_experiments.iternames()]))
        # <sigma v> of the various final states
        sigmavs = {".".join(self.str_processes[k.replace("taacsID#","")].final_states): v for k, v in (self.last_results).items() if k.startswith('taacsID#') and self.is_spectral_finalstate(self.str_processes[k.replace("taacsID#","")])}
        # dict for <sigma v> ul
        sigmav_ul = {k: collections.OrderedDict([(name, np.inf) for name in self.line_experiments.iternames()]) for k in self.last_results.keys() if "lim_taacsID#" in k and self.is_spectral_finalstate(self.str_processes[k.replace("lim_taacsID#","")])} # if there is at least one '22' then we treat it as a spectral final state
        # compute the main results
        for line_exp, line_exp_roi in zip(self.line_experiments, self.line_experiments.iterrois()):
            published = isinstance(line_exp, PublishedGammaLineExperiment)
            quantity = line_exp.peak_quantity
            gamma_line_spectrum = GammaLineSpectrum(
                line_exp = line_exp, 
                pdg_particle_map = self.pdg_particle_map, 
                param_card = self.param_card, 
                n_fwhm_separation = (line_exp.warning_separation if published
                                     else self.maddm_card['n_fwhm_separation']),
                peak_height_factor = self.maddm_card['peak_height_factor']
            )
            self.last_results["line_%s_roi" % line_exp.get_name()] = line_exp_roi
            str_part = "line_%s_" % line_exp.get_name()
            # likelihood object
            if line_exp.get_name() == "Fermi-LAT_2015":
                exp_likelihood = Fermi2015GammaLineLikelihood(line_exp)
            else:
                exp_likelihood = None
            # fill last_results with all the keys (with value -1, which means 'not computed') of line analysis
            for i in range(len(sigmavs)):
                self.last_results[str_part + "peak_%d"        % (i+1)] = -1
                self.last_results[str_part + "peak_%d_states" % (i+1)] = '/'
                self.last_results[str_part + "peak_%d_error"  % (i+1)] = -1 # -1 means not measured
                self.last_results[str_part + quantity + "_%d"    % (i+1)] = -1
                self.last_results[str_part + quantity + "_UL_%d" % (i+1)] = -1
                if published:
                    self.last_results[str_part + "limit_energy_%d" % (i+1)] = -1
                # consider likelihood only when it is present
                if exp_likelihood:
                    self.last_results[str_part + "like_%d"        % (i+1)] = -1
                    self.last_results[str_part + "pvalue_%d"      % (i+1)] = -1
            # fill last_results dict with the new values
            jfactor = line_exp.get_J(roi=line_exp_roi, profile=density_profile)
            if jfactor is not None:
                self.last_results[str_part + "Jfactor"] = jfactor
            self.last_results[str_part + "roi_warning"] = line_exp.check_profile(
                roi=line_exp_roi, profile=density_profile)[1]
            gamma_line_spectrum.find_lines(mdm, sigmavs, jfactor)
            original_gamma_spectrum = list(gamma_line_spectrum)
            if published:
                # A zero-rate channel still has a single-channel limit, but
                # does not affect the positions or widths of the model's peaks.
                gamma_line_spectrum.spectrum = [peak for peak in gamma_line_spectrum if peak.flux > 0.]
            gamma_line_spectrum.merge_lines()
            gamma_line_spectrum.sort()
            # the following dicts are for the testing errors
            for i, peak in enumerate(gamma_line_spectrum):
                self.last_results[str_part + "peak_%d"        % (i+1)] = peak.e_peak
                self.last_results[str_part + "peak_%d_states" % (i+1)] = self.pdg_particle_map.format_particles(peak.label).replace(".", "")
                peak.flux_UL = line_exp.get_peak_ul(peak, mdm, line_exp_roi, self.limits)
                self.last_results[str_part + quantity + "_%d"    % (i+1)] = peak.flux
                self.last_results[str_part + quantity + "_UL_%d" % (i+1)] = peak.flux_UL
                if published:
                    self.last_results[str_part + "limit_energy_%d" % (i+1)] = line_exp.peak_limit_energy(peak, mdm)
            # first: merging algorithm
            # second: check for errors after having computed the flux upper limits
            # third: if there are errors, then set flux and flux_UL to -1
            gamma_line_spectrum.test_for_errors()
            for i, peak in enumerate(gamma_line_spectrum):
                self.last_results[str_part + "peak_%d_error"  % (i+1)] = peak.get_error_num()
                if published and peak.error:
                    # Keep the peak and its diagnostic. A single-line bound is
                    # ambiguous for this shape or this pair of neighboring lines.
                    self.last_results[str_part + quantity + "_UL_%d" % (i+1)] = -1
                if exp_likelihood: # compute likelihoods only if there are no errors and if exists
                    try:
                        self.last_results[str_part + "like_%d"   % (i+1)] = exp_likelihood.loglike(peak, line_exp_roi, density_profile)
                        self.last_results[str_part + "pvalue_%d" % (i+1)] = exp_likelihood.compute_pvalue(peak, line_exp_roi, density_profile)
                    except IOError as err:
                        logger.warning(err.args[0])
                        continue
            # compute <sigma v> ul to display only if the profile chosen is equal to the default one for the ROIs
            # fill a list with the limits from each experiment and then take the minimum
            possible_final_states = { ".".join(self.str_processes[sv_k.replace("lim_taacsID#","")].final_states) : sv_k for sv_k in sigmav_ul.keys() }
            for original_peak in original_gamma_spectrum: # fill value only for peaks which have been detected (are in the detection range), otherwise keep -1
                # rescale it wirth respect to gamma gamma, according to (2)*(mdm^2/E_peak^2) : the 2 factor is comprised in the method get_sigmav_ul
                sigmav_ul[possible_final_states[original_peak.label]][line_exp.get_name()] = line_exp.get_sigmav_ul(e_peak = original_peak.e_peak, roi = line_exp_roi, profile = density_profile, id_constraints = self.limits, is_aa = original_peak.label == '22.22') * np.power(mdm/original_peak.e_peak, 2)
        # get the <sigma v> ul: drop the -1 and get the minimum, in case everything is -1 then the list is empty, so return -1
        logger.debug(sigmav_ul)
        for k, v in sigmav_ul.items():
            if not v:
                self.last_results[k] = -1
                self.last_results[k + '_experiment'] = ''
                continue
            limits = np.array(list(v.values()))
            index_of_min = np.argmin(limits)
            strongest_limit = limits[index_of_min]
            self.last_results[k] = strongest_limit if not np.isinf(strongest_limit) else -1
            self.last_results[k + '_experiment'] = list(v.keys())[index_of_min] if not np.isinf(strongest_limit) else ''
        # in case all of the line peaks are out of range of detection for a certain experiment:
        # gamma_line_spectrum would be an empty list
        # self.last_results["line_%s_peak_%d" % (exp_name, i+1)], self.last_results["line_%s_flux_%d" % (exp_name, i+1)], self.last_results["line_%s_flux_UL_%d" % (exp_name, i+1)] will be all -1

    def run_pythia8_for_flux(self, indirect_directory):
        """ compile and run pythia8 for the flux"""
        
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])

        if not hasattr(self, 'mg5'):
            self.run_mg5([])
        py8 = self.mg5.options['pythia8_path']
        if not py8:
            raise ModuleMissing('Set pythia8_path to the installed Pythia used to build main101')

        source, build_stamp, build_identity, needs_build = indirect_compat.shower_build_state(self.dir_path, py8)
        #compile the pythia8 script
        if needs_build:
            logger.info('Building Pythia spectrum executable')
            if os.path.exists(pjoin(self.dir_path, 'bin', 'internal', 'main101')):
                os.remove(pjoin(self.dir_path, 'bin', 'internal', 'main101'))
            files.cp(pjoin(py8, 'share','Pythia8','examples','Makefile'), 
               pjoin(self.dir_path,'bin','internal'))
            files.cp(pjoin(py8, 'share','Pythia8','examples','Makefile.inc'), 
               pjoin(self.dir_path,'bin','internal'))
            try:
                misc.compile(['main101'], cwd=pjoin(self.dir_path,'bin','internal'))
            except MadGraph5Error as e:
                raise RuntimeError('Cannot compile the Pythia spectrum executable: %s' % e) from e
            import json
            build_stamp.write_text(json.dumps(build_identity, indent=2)+'\n')

        
        # Now write the card.
        pythia_cmd_card = pjoin(self.dir_path, indirect_directory ,'Source', "spectrum.cmnd")
        # Start by reading, starting from the default one so that the 'user_set'
        # tag are correctly set.
        PY8_Card = Indirect_PY8Card(pjoin(self.dir_path, 'Cards', 'pythia8_card_default.dat'), mode_vincia=(self.maddm_card['indirect_flux_source_method'] == "vincia"))
        PY8_Card['Main:mDM'] = mdm
        PY8_Card.read(pjoin(self.dir_path, 'Cards', 'pythia8_card.dat'), setter='user')

        PY8_Card.write(pythia_cmd_card, 
                       pjoin(self.dir_path, 'Cards', 'pythia8_card_default.dat'),
                        direct_pythia_input=True)
            
        run_name = self.me_cmd.run_name
        event_directory = pjoin(self.dir_path, indirect_directory, 'Events', run_name)
        lhe = indirect_compat.event_file(event_directory, self.maddm_card['sigmav_method'] == 'reshuffling')
        shower_lhe = pjoin(event_directory, 'maddm_shower_events.lhe')
        input_record = indirect_compat.prepare_lhe(lhe, shower_lhe)
        import json
        with open(pjoin(event_directory, 'shower_input.json'), 'w') as out:
            json.dump(input_record, out, indent=2)
        logger.info('Shower input: %s events; removed %s blank numeric records',
                    input_record['events'], input_record['removed_numeric_blank_lines'])
        changes = indirect_compat.prepare_shower_card(pythia_cmd_card, shower_lhe, py8, os.environ.get('PYTHIA8DATA', ''))
        for change in changes:
            logger.info('Pythia compatibility: %s', change)
        # launch pythia8
        pythia_log = pjoin(self.dir_path, indirect_directory, 'Events', run_name, 'pythia8.log')
        # Do not let a failed relaunch reuse spectra from an older shower.
        import glob
        for previous_spectrum in glob.glob(pjoin(event_directory, '*_spectrum_pythia8.dat')):
            os.remove(previous_spectrum)

        # Write a bash wrapper to run the shower with custom environment variables
        wrapper_path = pjoin(self.dir_path,indirect_directory, 'Events',run_name,'run_shower.sh')
        wrapper = open(wrapper_path,'w')
        shell = 'bash' if misc.get_shell_type() in ['bash',None] else 'tcsh'
        shell_exe = None
        if os.path.exists('/usr/bin/env'):
            shell_exe = '/usr/bin/env %s'%shell
        else: 
            shell_exe = misc.which(shell)
        if not shell_exe:
            raise self.InvalidCmd('No shell could be found in your environment.\n'+
              "Make sure that either '%s' is in your path or that the"%shell+\
              " command '/usr/bin/env %s' exists and returns a valid path."%shell)
        
        pythia_main = pjoin(self.dir_path,'bin','internal','main101')
        exe_cmd = "#!%s\n%s" % (shell_exe, pythia_main)
        wrapper.write(exe_cmd)
        wrapper.close()

        # Set it as executable
        st = os.stat(wrapper_path)
        os.chmod(wrapper_path, st.st_mode | stat.S_IEXEC)
        # No need for parallelization ?
        logger.info('Follow Pythia8 shower by running the '+
                'following command (in a separate terminal):\n    tail -f %s' % pythia_log)
        
        options = self.me_cmd.options
        if options['run_mode']==1:
            cluster = self.me_cmd.cluster    
            ret_code = cluster.launch_and_wait(wrapper_path, 
                    argument= [], stdout= pythia_log, stderr=subprocess.STDOUT,
                                  cwd=pjoin(self.dir_path,indirect_directory,'Events',run_name))
        else:                
            ret_code = misc.call(wrapper_path, stdout=open(pythia_log,'w'), stderr=subprocess.STDOUT,
                                  cwd=pjoin(self.dir_path,indirect_directory,'Events',run_name))

        # MG5's batch-cluster launch_and_wait returns None on completion;
        # its local backend returns an integer. The spectrum reader also
        # validates the output, since a shower abort can still exit with 0.
        if ret_code not in (0, None):
            raise RuntimeError('Pythia8 shower failed with return code %s; inspect %s' % (ret_code, pythia_log))


    # reading the spectra from the pythia8 output
    def read_py8spectra(self, directories):
        run_name = self.me_cmd.run_name
        temp_spectra = {}
        temp_errors = {}
        for sp in self.Spectra.spectra.keys(): 
            if sp in ['x', 'log10x']: continue
            sp_name = sp + '_spectrum_pythia8.dat'
            out_dir = lambda indirect_directory: pjoin(self.dir_path, indirect_directory, 'Events', run_name, sp_name)
            # load x values: they are the same for each file
            if sp == 'gammas': # x values are the same for all the spectra
                self.Spectra.spectra['log10x'] = np.loadtxt( out_dir(directories[0]) , unpack = True )[0]
                self.Spectra.spectra['x'] = np.power(10,self.Spectra.spectra['log10x'])     # from log[10,x] to x
            temp_spectra[sp] = []
            temp_errors[sp] = []
            for id_dir in directories: # loop over the indirect directories which have run pythia
                if (sp.startswith(('antideuterons', 'antihelions')) and not os.path.isfile(out_dir(id_dir))):
                    if sp == 'antideuterons' and getattr(self, '_dbar_comparison', False):
                        continue
                    logger.warning('antideuterons spectrum not found: %s' % sp)
                    continue
                file_rows = np.loadtxt( out_dir(id_dir) , unpack = True )
                indirect_compat.validate_spectrum(np.power(10., file_rows[0]), file_rows[1],
                                                  sp+' in '+out_dir(id_dir))
                br_factor = self.indirect_directories_cross_section_contribution[id_dir]/self.last_results['taacsID']
                if len(file_rows) > 2: # errors are present
                    temp_errors[sp].append( np.power(file_rows[2] * br_factor, 2) )
                temp_spectra[sp].append( file_rows[1] * br_factor )
            if not temp_spectra[sp]:
                continue
            self.Spectra.spectra[sp] = np.sum(temp_spectra[sp], axis = 0).tolist() # conversion to list is needed, because in the program we use bool(a_list) to see if a_list is not empty (this doesn't work for numpy.array objects)
            self.Spectra.errors[sp] = np.sqrt(np.sum(temp_errors[sp], axis = 0)).tolist()

    def cont_spectra_available_channels(self):
        available_channels = {}
        for x in self.last_results.keys():
            if 'err' not in x and 'taacsID#' in x and 'lim_' not in x:
                available_channels[x] = self.str_processes[x.replace("taacsID#","")]
                if self.is_spectral_finalstate(available_channels[x]): # remove spectral finalstates
                    del available_channels[x]
        return available_channels

    # This function reads the spectra from the PPPC tables from each annihilation channel, and adds them up according to the BR 
    def read_tabulatedspectra(self):
        self.Spectra.initialize_spectra()
        self.last_results['tot_SM_xsec'] = 0.
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])
        method = self.maddm_card['indirect_flux_source_method'].lower()
        
        if not self.options.get('pppc4dmid_path'):
            installer = 'cosmixs' if method == 'cosmixs' else 'PPPC4DMID'
            logger.info('Optional source spectra are unavailable (install %s).', installer)
            return False

        if not HAS_SCIPY:
            logger.error('Tabulated source spectra require SciPy (install it with "pip install scipy").')
            return

        if not self.Spectra.check_mass(mdm):
            return False
        kind = {'cosmixs': 'ew', 'pppc4dmid_ew': 'pppc_ew'}.get(method, 'pppc')
        PPPC_source = self.Spectra.load_tabulated_sourcespectra(self.options['pppc4dmid_path'], kind=kind)
        if PPPC_source is None:
            return False

        # Combine the spectra: multiply each channel by the BR                                                                                                  
        # I create a temporary list that at each loop in the channel, retains the partial sum of each x value multiplied by the channel BR                                      
        # At the end of the loop over the channels, this is the combined spectrum (do it for all the spectra - gammas, nue, positron etc. )

        self.Spectra.spectra['x'] = PPPC_source['x']
        self.Spectra.spectra['log10x'] = np.log10(self.Spectra.spectra['x'])

        available_channels = self.cont_spectra_available_channels()
        omitted = [dict(process=k.replace('taacsID#', ''), sigmav_cm3s=float(self.last_results[k]))
                   for k, proc in available_channels.items() if self.last_results[k] > 0 and
                   '.'.join(proc.final_states) not in self.Spectra.map_allowed_final_state_PPPC]
        total = sum(max(0., float(self.last_results[k])) for k in available_channels)
        missing_rate = sum(rec['sigmav_cm3s'] for rec in omitted)
        pbar_interface.record_omissions(self.last_results, 'Fermi', dict(unsupported=omitted,
            omitted_sigmav_cm3s=missing_rate, omitted_fraction=missing_rate/total if total else 0.))
        available_final_states_strings = list(map(lambda item: ".".join(item.final_states), available_channels.values()))
        # {'taacsID#xxdxxdb_ccx': 'ccx', 'taacsID#xxdxxdb_y0y0': 'y0y0', 'taacsID#xxdxxdb_ttx': 'ttx', 'taacsID#xxdxxdb_ssx': 'ssx', 
        # 'taacsID#xxdxxdb_uux': 'uux', 'taacsID#xxdxxdb_ddx': 'ddx', 'taacsID#xxdxxdb_bbx': 'bbx'}

        # self.Spectra.spectra_id = {'px':'antiprotons', 'gx':'gammas', 'nuex':'neutrinos_e', 'numux':'neutrinos_mu', 'nutaux':'neutrinos_tau', 'ex':'positrons'}

        # Check that at lest one SM channel is available
        if not any(i in self.Spectra.map_allowed_final_state_PPPC.keys() for i in available_final_states_strings):
            logger.warning('No supported source-spectrum channel: prompt results unavailable; other calculations continue.')
            return
        
        for sp, sp_t in (self.Spectra.spectra_id).items():
            self.last_results['tot_SM_xsec'] = 0
            # self.Spectra.map_allowed_final_state_PPPC = {'qqx':'qq', 'ccx':'cc', 'gg':'gg', 'bbx':'bb', 'ttx':'tt',
            #                                             'e+e-':'ee', 'mu+mu-':'mumu', 'ta+ta-':'tautau', 'w+w-':'WW', 'zz':'ZZ', 'hh':'hh' }              
            temp_dic = {}

            for CH_k in available_channels.keys():
                CH = ".".join(available_channels[CH_k].final_states)
                if CH in self.Spectra.map_allowed_final_state_PPPC.keys():
                    ch = self.Spectra.map_allowed_final_state_PPPC[CH]  # ch is the name of the channels in the Tables
                    
                # Mapping liht quarks to qq in the Tables
                # elif CH == 'ssx' : ch = 'qq'
                # elif CH == 'uux' : ch = 'qq' 
                # elif CH == 'ddx' : ch = 'qq'
                else: continue
                ch_BR =  self.last_results[CH_k]                                                                                                           
                if ch_BR > 0:                                                                                                                                              
                    temp_dic[CH] = {}                                                                                                                                      
                    self.last_results['tot_SM_xsec'] +=  ch_BR                                                                                                          
                    interp_spec = self.Spectra.interpolate_spectra(PPPC_source , mdm = mdm, spectrum = sp_t , channel = ch)        
                    temp_dic[CH]['spec'] = interp_spec                                                                                                                
                    temp_dic[CH]['xsec'] = ch_BR
            sum_spec = []
            if not bool(temp_dic): 
                logger.warning('No positive supported source-spectrum rate; other calculations continue.')
                return 
            for num in range(0,len(temp_dic[list(temp_dic.keys())[0]]['spec']) ):
                val = 0
                for k in temp_dic.keys():
                    val = val + temp_dic[k]['spec'][num] * ( temp_dic[k]['xsec'] / self.last_results['tot_SM_xsec'] )
                sum_spec.append(val)

            self.Spectra.spectra[sp_t] = sum_spec
        return True

    
    def neu_oscillations(self):
        # This function calculates neutrino osccillations and gives the fluxes at earth
        nue   = self.Spectra.spectra['neutrinos_e'  ]
        numu  = self.Spectra.spectra['neutrinos_mu' ]
        nutau = self.Spectra.spectra['neutrinos_tau']
        P_e_mu   = 0.199
        P_e_tau  = 0.221
        P_mu_tau = 0.368

        nue_earth , numu_earth , nutau_earth = [] , [] , []

        for x_e, x_mu, x_tau in zip(nue,numu,nutau):
            nue_earth  .append( (1-P_e_mu-P_e_tau)  * x_e   + (P_e_mu) * x_mu + (P_e_tau)  * x_tau )
            numu_earth .append( (1-P_e_mu-P_mu_tau) * x_mu  + (P_e_mu) * x_e  + (P_mu_tau) * x_tau )
            nutau_earth.append( (1-P_e_tau-P_mu_tau)* x_tau + (P_e_tau)* x_e  + (P_mu_tau) * x_mu  )

        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])

        self.Spectra.flux_earth['e'  ]           =  self.Spectra.flux_source['e']
        self.Spectra.flux_earth['neutrinos_e'  ]['dndlogx'] = nue_earth
        self.Spectra.flux_earth['neutrinos_mu' ]['dndlogx'] = numu_earth
        self.Spectra.flux_earth['neutrinos_tau']['dndlogx'] = nutau_earth


    def calculate_fluxes(self):
        # declaring what to do
        if 'PPPC' in self.maddm_card['indirect_flux_source_method']  or 'cosmixs' in self.maddm_card['indirect_flux_source_method'].lower():
            logger.info(f"Calculating cosmic rays fluxes using gammas and neutrinos spectra from the {self.maddm_card['indirect_flux_source_method']} tables.")
            if not self.options['pppc4dmid_path']:
                logger.error("PPPC4DMID/CosmiXs not installed, will not calculate fluxes.")
                return
        elif 'pythia' in self.maddm_card['indirect_flux_source_method'] or 'vincia' in self.maddm_card['indirect_flux_source_method']:
            logger.info('Calculating cosmic rays fluxes using pythia8 ' + '(vincia) '*(self.maddm_card['indirect_flux_source_method'] == 'vincia') + 'gammas and neutrinos spectra.')
        else:
            return
             
        # self.Spectra.spectra = = {'x':[] , 'antiprotons':[], 'gammas':[], 'neutrinos_e':[], 'neutrinos_mu':[], 'neutrinos_tau':[], 'positrons':[] }
        cr_spectra = list(self.Spectra.spectra.keys())
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])
        if str(self.mode['indirect']).startswith('flux'):

             x = np.array (self.Spectra.spectra['x'] )
             E = x*mdm
             self.Spectra.flux_source['e'] = E
             for spec in cr_spectra:
                   if spec in ['x', 'log10x']: continue
                   if spec not in self.Spectra.flux_earth or len(self.Spectra.spectra[spec]) != len(x): continue
                   if spec.startswith('neutrinos') and len(self.Spectra.flux_earth[spec]['dndlogx']) != len(x): continue
                   self.dNdE_dPhidE(channel = spec)           
                   Phi = self.Phi(chan= spec) # Phi takes care of the J factor so it is calculate at earth!
                   
                   #Only needed for dPhidE
                   #for energy in energies:
                   #    self.dNdE_dPhidE( energy,  x=x, dndlogx=dndlogx)
                   #    dNdE   = self.dNdE_int
                   #    dPhidE = self.dPhidE
                   #    dNdE_a  .append(dNdE)
                   #    dPhidE_a.append(dPhidE)
                   #self.Spectra.flux_source[chan]['dNdE']   = dNdE_a
                   #self.Spectra.flux_source[chan]['dPhidE'] = dPhidE_a
                   
                   self.last_results['flux_%s' % spec] = Phi 

    # dndlogx for each different channel
    def dNdE_dPhidE(self, channel=''):
        # input: values of x=Ekin/mDM and dn/dlogx (as PPPC tables)
        # - converts to E and dN/dE at source
        # - gives the differential flux dPhi/dE (calculated for the same values as dE)
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])

        # spectra input
        E = self.Spectra.flux_source['e']
        # astrophysical input
        sigv = (self.last_results['tot_SM_xsec'] if
                self.maddm_card['indirect_flux_source_method'].lower().startswith(('pppc', 'cosmixs'))
                else self.last_results['taacsID'])
        halo_profile = self.maddm_card['halo_profile']
        jfact = self.maddm_card['jfactors'][halo_profile]

        # *** generic differential flux dPhi/dE at earth        
        if 'gammas' in channel:
           dndlogx = np.array( self.Spectra.spectra[channel] )
           dNdE = dndlogx / (E*2.30259) 
           self.Spectra.flux_source[channel]['dNdE'] = dNdE  # simply convertion from dNdlogx to dN/dE
           dPhidE = 1.0/(self.norm_Majorana_Dirac() *2* math.pi*mdm*mdm)*sigv*jfact * dNdE  # diff.flux for the energy == interp.
                   
        elif 'neutrinos' in channel:
           dndlogx = np.array( self.Spectra.flux_earth[channel]['dndlogx'] )
           dNdE = dndlogx / (E*2.30259)
           self.Spectra.flux_source[channel]['dNdE'] = dNdE  # simply convertion from dNdlogx to dN/dE                                                                             
           dPhidE = 1.0/(self.norm_Majorana_Dirac() *2* math.pi*mdm*mdm)*sigv*jfact * dNdE  # diff.flux for the energy == interp.  
        
        self.Spectra.flux_earth[channel]['dPhidE'] = dPhidE

    
    def dNdlog10x_int(self, log10x, channel= ''):
        return np.interp(log10x, self.Spectra.spectra['log10x'], self.Spectra.spectra[channel])

    def Phi(self, chan=''):
        # this function integrates over the energy the differential spectrum to give the total flux 
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])
        sigv = (self.last_results['tot_SM_xsec'] if
                self.maddm_card['indirect_flux_source_method'].lower().startswith(('pppc', 'cosmixs'))
                else self.last_results['taacsID'])
        halo_profile = self.maddm_card['halo_profile']
        jfact = self.maddm_card['jfactors'][halo_profile]

        npts =  self.maddm_card['npts_for_flux']

        x_min, x_max = self.Spectra.spectra['log10x'][[0,-1]]
        grid = np.linspace(x_min, x_max, npts+1)
        yield_integral = aux.integrate(self.dNdlog10x_int, grid, channel=chan)
        return sigv*jfact*yield_integral/(self.norm_Majorana_Dirac()*2*math.pi*mdm*mdm)

    def norm_Majorana_Dirac(self):
        # (0=own anti) -> this works when there is the factor 2pi in the denominator
        dirac_maj = self.param_card.get_value('qnumbers ' + str (self.proc_characteristics['dm_candidate'][0] ), 4) 
        if   dirac_maj == 0:
            return 4
        elif dirac_maj == 1: 
            return 8 
    
    def save_MadDM_card(self,scan=False):
        # saves the maddm run card inside the output directory
        run_name = self.run_name
        if not scan:
            if not os.path.isfile(pjoin(self.dir_path, 'output', run_name, 'maddm_card.dat') ):
                self.maddm_card.write(pjoin(self.dir_path, 'output', run_name, 'maddm_card.dat'))
        else:
            run_name = run_name.rsplit('_',1)[0]
            if not os.path.isfile(pjoin(self.dir_path, 'output', run_name+'_maddm_card.dat') ):
                self.maddm_card.write(pjoin(self.dir_path, 'output', run_name+'_maddm_card.dat'))
        
    
    def write_scan_output(self, out_path = '', keys = '', header = False, write_strings = False):
        if out_path and header:
            nice_keys = []
            for k in keys:
                if 'taacsID#' in k:
                    k = k.replace('taacsID#','')
                # if '%_relic_' in k:
                #     k = k.replace('%_relic_','')
                #     k = '%_relic_' + self.pdg_particle_map.format_particles(k)
                k = k.replace('taacsID','tot_Xsec')
                nice_keys.append(k)
            
            summary = open(out_path, 'w')                                                                                                                            
            
            for ind, key in enumerate(nice_keys, 1):
                summary.write('# [%02d] : %s\n' % (ind, key))
            indirect_mode = getattr(self, 'mode', {}).get('indirect')
            if indirect_mode:
                summary.write('# indirect_mode = %s\n' % indirect_mode)
            # meaning of the direct-detection columns present in the scan
            for prefix, note in SCAN_COLUMN_NOTES:
                if any(k.startswith(prefix) and (prefix != 'DD_' or k.endswith('_limit_code'))
                       and not (prefix == 'R_DD_' and k.startswith('R_DD_e_')) for k in nice_keys):
                    summary.write('# ' + note + '\n')

            summary.write('\n\n\n')
            summary.close()

            if getattr(self, '_output_level', 'all') != 'off':
                self.save_MadDM_card(scan=True)
        elif (out_path and not header):
            s = '\t'
            summary = open(out_path, 'a+')
            summary.write('%s\t' % self.last_results['run'])

            formatter = self.form_n if not write_strings else self.form_s

            for k in keys:
                if k == 'run':
                    continue
                # A threshold or unavailable spectrum can remove an observable at later points.
                num = formatter(self.last_results.get(k, -1.))
                summary.write(num + s)
            summary.write('\n')
            summary.close()
    
    def xlzd_exposure(self):
        """Exposure of the XLZD projections to show (maddm_card xlzd_limits), '' if off."""
        card = getattr(self, 'maddm_card', None)
        value = str(card['xlzd_limits']).lower() if card is not None and 'xlzd_limits' in card else 'off'
        return value if value in ExpConstraints.XLZD_EXPOSURES else ''

    def dd_scan_keys(self):
        """DM-nucleon columns of the scan output and of the MultiNest default observables: R_DD_<E> with the code of
        the limit of R (not for PICO-60, always SD_p), DD_LZ_SI_fraction, R_fog_Xe, the published limits
        lim_sigmaN_<X>_<E> of the limits of E (PICO-60: SD_p; XENONnT: SI and SD_n) and the xenon fog
        SigmaN_fog_<SI|SD_p|SD_n>"""
        keys = []
        for exp in self.dd_experiments():
            keys.append('R_DD_' + exp)
            if exp != 'PICO':
                keys.append('DD_%s_limit_code' % exp)
        keys += ['DD_LZ_SI_fraction', 'R_fog_Xe']
        for exp in self.dd_experiments():
            keys += ['lim_sigmaN_%s_%s' % (X, exp) for X in DD_MODEL_KEYS
                     if DD_MODEL_LIMIT[X] in ExpConstraints.DD_LIMIT_KEYS[exp]]
        return keys + list(direct_references.FOG_KEYS)

    def dd_experiments(self):
        """DM-nucleon experiments of the report: LZ, PICO-60, XENONnT (2025), XENONnT (2026) and the XLZD projection
        when xlzd_limits is set"""
        return ['LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026'] + (['XLZD'] if self.xlzd_exposure() else [])

    def dd_published_limits(self, mdm):
        """{experiment: {limit: published limit [cm^2]}} at mdm and at the rhoDM of the card (warnings are given by
        the lim_sigmaN_* of the run)"""
        self.limits.set_rhoDM(self.maddm_card['rhoDM'])
        return collections.OrderedDict((exp, self.limits.dd_limits_at(mdm, exp, self.xlzd_exposure(), quiet=True))
                                       for exp in self.dd_experiments())

    def dd_counts(self, mdm):
        """{'LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026', 'fog': counts} at the DM mass mdm
        (rapidd.calc_dRdE.nucleon_counts_mdm: N_model with the alphas and the halo of the current point, held fixed
        when mdm changes, and N_ref/sigma of the reference tables of LZ 2024, PICO-60, XENONnT (2025), XENONnT (2026)
        and the xenon fog)"""
        from rapidd.calc_dRdE import nucleon_counts_mdm
        alphaq, halo_path = self._dd_rescaling_context
        counts = nucleon_counts_mdm(self.maddm_card, alphaq, mdm, tuple(DD_REFERENCES.values()), halo_path=halo_path)
        return collections.OrderedDict((exp, counts[ref]) for exp, ref in DD_REFERENCES.items())

    def dd_rescaling_point(self, mdm):
        """(counts of dd_counts, {X: sigma_X}) at the DM mass mdm for the alphas of the current point, (None, None) without
        DM-quark process"""
        if getattr(self, '_dd_rescaling_context', None) is None:
            return None, None
        from rapidd.alpha_map import sigmaSI_nucleon_mdm, sigmaSD_nucleon_mdm
        alphaq = self._dd_rescaling_context[0]
        sigma = dict(zip(DD_MODEL_KEYS, tuple(sigmaSI_nucleon_mdm(self.maddm_card, alphaq, mdm)) +
                         tuple(sigmaSD_nucleon_mdm(self.maddm_card, alphaq, mdm))))
        return self.dd_counts(mdm), sigma

    def direct_detection_table(self):
        """DM-nucleon results of the current point for both reports: verdicts = one per experiment (R_E, limit,
        label, projection), rows = the four model cross sections with their rescaled limit for each experiment"""
        res = self.last_results
        verdicts = []
        for exp in self.dd_experiments():
            name, target = DD_EXPERIMENTS[exp]
            limit = res.get('DD_%s_limit' % exp, '')
            if exp == 'XLZD':
                label = 'XLZD %s (projected)' % self.xlzd_exposure().replace('ty', ' t yr')
            else:
                label = '%s (%s%s)' % (name, target, ', %s limit' % limit if limit else '')
            short = 'XLZD %s' % self.xlzd_exposure().replace('ty', ' t yr') if exp == 'XLZD' else name
            verdicts.append(dict(exp=exp, label=label, R=res.get('R_DD_' + exp, -1.), limit=limit,
                                 projection=exp == 'XLZD', name=short, target=target))
        rows = [dict(n='SigmaN_' + X, key=X, sig=res.get('sigmaN_' + X, -1.),
                     lims=collections.OrderedDict((v['exp'], res.get('lim_sigmaN_%s_resc_%s' % (X, v['exp']), -1.))
                                                  for v in verdicts))
                for X in DD_MODEL_KEYS]
        return dict(verdicts=verdicts, rows=rows)

    def dd_mass_range(self, exp):
        """(lowest, highest) tabulated DM mass [GeV] of the published DM-nucleon limits of the experiment exp, None if
        none is loaded"""
        keys = [k for k in ExpConstraints.DD_LIMIT_KEYS.get(exp, {}).values() if k in self.limits._dd_limit_mdm]
        if not keys:
            return None
        return (min(float(np.min(self.limits._dd_limit_mdm[k])) for k in keys),
                max(float(np.max(self.limits._dd_limit_mdm[k])) for k in keys))

    def dd_screen_verdicts(self, table):
        """verdicts of the direct_detection_table shown on screen: all, except the experiments of
        DD_SCREEN_IN_RANGE_ONLY without a published limit at the DM mass of the run"""
        res = self.last_results
        return [V for V in table['verdicts'] if V['exp'] not in DD_SCREEN_IN_RANGE_ONLY or
                any(res.get('lim_sigmaN_%s_%s' % (X, V['exp']), -1.) > 0 for X in DD_MODEL_KEYS)]

    @staticmethod
    def dd_screen_name(exp):
        """name of the experiment in the screen table, without parentheses (XENONnT 2025)"""
        return DD_EXPERIMENTS[exp][0].replace('(', '').replace(')', '')

    @staticmethod
    def dd_verdict(R, projection=False):
        """verdict of R_E (plain text): NO LIMIT (R < 0), EXCLUDED (R > 1), ALLOWED"""
        if R < 0:
            return 'NO LIMIT'
        if R > 1:
            return 'EXCLUDED (within reach)' if projection else 'EXCLUDED'
        return 'ALLOWED'

    @staticmethod
    def dd_limit_text(value):
        """rescaled limit for the reports: the number, 'no limit' (-1), 'n/a' (-2)"""
        if value == -2:
            return 'n/a'
        if value < 0:
            return 'no limit'
        return '%.2e' % value

    def dd_rescaled_limits(self, mdm, m_max, npoints=25):
        """(rescaled_limits, rescaled_fog) of DD_limits.json: for each experiment the limits sigma_X/R_E(m) of the four
        cross sections on a log grid of DM masses from the lowest tabulated mass of the experiments to m_max, holding
        the alphas of the point fixed (R_E and sigma_X recomputed at each mass from the model rates and the reference
        tables), and the xenon neutrino fog sigma_X/R_fog_Xe(m) (fog of the reference model of R_LZ). Values <= 0 are
        null."""
        rho = self.maddm_card['rhoDM']
        self.limits.set_rhoDM(rho)
        xlzd = self.xlzd_exposure()
        lows = []
        for exp in self.dd_experiments():
            for limit, key in self.limits.DD_LIMIT_KEYS[exp].items():
                key = self.limits._xlzd_key(key, 'XLZD_' + xlzd) if exp == 'XLZD' else key
                if key in self.limits._dd_limit_mdm:
                    lows.append(float(np.min(self.limits._dd_limit_mdm[key])))
        m_end = min(float(m_max), self.limits.DD_EXTRAPOLATION_MAX)
        if not lows or min(lows) >= m_end:
            return [], []
        masses = np.geomspace(min(lows), m_end, npoints)
        series = collections.OrderedDict((exp, dict(mass=[], limit=[], sigma=dict((X, []) for X in DD_MODEL_KEYS)))
                                         for exp in self.dd_experiments() + ['fog'])
        positive = lambda v: float(v) if v is not None and np.isfinite(v) and v > 0 else None
        for m in masses:
            counts, sigma = self.dd_rescaling_point(float(m))
            if counts is None:
                return [], []
            published = collections.OrderedDict((exp, self.limits.dd_limits_at(float(m), exp, xlzd, quiet=True))
                                                for exp in self.dd_experiments())
            out = dd_rescaled_results(counts, published, sigma)
            for exp in self.dd_experiments():
                c = series[exp]
                c['mass'].append(float(m)); c['limit'].append(out['DD_%s_limit' % exp])
                for X in DD_MODEL_KEYS:
                    c['sigma'][X].append(positive(out['lim_sigmaN_%s_resc_%s' % (X, exp)]))
            # neutrino fog of the reference model of R_LZ: sigma_X / R_fog_Xe
            limit = out['DD_LZ_limit']
            fog = direct_references.evaluate(float(m), rhoDM=rho)
            R = dd_fog_ratio(counts.get('fog'), limit, fog.get('SigmaN_fog_' + limit, -1.) if limit else -1.)
            c = series['fog']
            c['mass'].append(float(m)); c['limit'].append(limit)
            for X in DD_MODEL_KEYS:
                c['sigma'][X].append(positive(dd_rescaled_limit(sigma[X], R)))
        rescaled_limits, rescaled_fog = [], []
        for exp, c in series.items():
            if exp == 'fog':
                label, style = 'Xe neutrino fog', 'fog'
            elif exp == 'XLZD':
                label, style = 'XLZD %s (projected)' % xlzd.replace('ty', ' t yr'), 'projection'
            else:
                label, style = DD_EXPERIMENTS[exp][0], 'limit'
            entry = dict(experiment=exp, label=label, style=style, **c)
            (rescaled_fog if exp == 'fog' else rescaled_limits).append(entry)
        return rescaled_limits, rescaled_fog

    def write_dd_limits(self, directory):
        """DD_limits.json of the run: the cross sections of the point (predictions), the published DM-nucleon limits
        (limits: LZ, PICO-60, XENONnT (2025) and (2026), the XLZD projection when xlzd_limits is 200ty or 1000ty), the xenon neutrino fog (fog),
        and as functions of the DM mass the limits and the fog rescaled to the model (rescaled_limits, rescaled_fog:
        sigma_X/R), all at the rhoDM of the card (plotted in DD_limits.pdf by run_products)."""
        import json
        mdm = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])
        rho = self.maddm_card['rhoDM']
        self.limits.set_rhoDM(rho)
        # the limits reach 10 mDM (with the extrapolation of _dd_limit above the tables)
        m_max = 10. * mdm
        limits = []
        def add(kind, nucleons, label, style, key):
            table = self.limits.dd_limit_table(key, m_max)
            if table is not None:
                limits.append(dict(kind=kind, nucleons=nucleons, label=label, style=style,
                                   mass=table[0], sigma=table[1], table_max=table[2]))
        add('SI', 'pn', 'LZ (2024)', 'limit', 'si')
        add('SD', 'p', 'PICO-60 (2019)', 'limit', 'sd_proton')
        add('SD', 'p', 'LZ (2024)', 'limit', 'sd_proton_lz')
        add('SD', 'n', 'LZ (2024)', 'limit', 'sd_neutron')
        for year in ('2025', '2026'):
            add('SI', 'pn', 'XENONnT (%s)' % year, 'limit', 'si_xenonnt_' + year)
            add('SD', 'n', 'XENONnT (%s)' % year, 'limit', 'sd_neutron_xenonnt_' + year)
        xlzd = self.xlzd_exposure()
        if xlzd:
            label = 'XLZD %s (projected)' % xlzd.replace('ty', ' t yr')
            add('SI', 'pn', label, 'projection', 'si_xlzd_' + xlzd)
            add('SD', 'p', label, 'projection', 'sd_proton_xlzd_' + xlzd)
            add('SD', 'n', label, 'projection', 'sd_neutron_xlzd_' + xlzd)
        fog = []
        for key, (mass, sigma) in direct_references.fog_tables(rho).items():
            kind, nucleons = {'SigmaN_fog_SI': ('SI', 'pn'), 'SigmaN_fog_SD_p': ('SD', 'p'),
                              'SigmaN_fog_SD_n': ('SD', 'n')}[key]
            fog.append(dict(kind=kind, nucleons=nucleons, label='Xe neutrino fog', style='fog',
                            mass=mass, sigma=sigma, table_max=mass[-1]))
        rescaled_limits, rescaled_fog = self.dd_rescaled_limits(mdm, m_max)
        data = dict(mDM=mdm, rhoDM=rho, xsi=self.last_results.get('xsi', 1.), xlzd_limits=xlzd or 'off',
                    predictions={k: self.last_results.get('sigmaN_' + k, -1.) for k in DD_MODEL_KEYS},
                    limits=limits, fog=fog, rescaled_limits=rescaled_limits, rescaled_fog=rescaled_fog,
                    notes=['predictions: the cross sections of the model (sigma_SI_p, sigma_SI_n, sigma_SD_p, '
                           'sigma_SD_n), compared with rescaled_limits: the published limits of each experiment '
                           'rescaled to the model, sigma_X/R with R = N_model/N_ref(sigma_lim) (N_model: RAPIDD chiral '
                           'EFT with the halo of the card, alphas held fixed, recomputed at each mass; N_ref: the '
                           'reference-count tables of RAPIDD, built with the inputs of each collaboration; null where '
                           'undefined; field limit: the published limit used). rescaled_fog: sigma_X/R_fog_Xe, with '
                           'the fog of the reference model of R_LZ. PICO-60: 19F with a step efficiency at 3.29 keV, '
                           'reference model one-body NREFT (Fitzpatrick et al.) with the PICO-60 halo. XENONnT '
                           '(2025) (arXiv:2409.17868) and (2026) (S2-only, arXiv:2601.11296): SI and SD_n, NR '
                           'efficiencies of the data releases in [0.5, 5] keV, SD reference models Klos et al. 2013 '
                           '(2025) and HMS central (2026).',
                           'limits: the published limits; fog: the xenon neutrino fog.',
                           'Limits rescaled by 0.3/rhoDM; above table_max they are extrapolated as sigma(m_max)*mDM/m_max, '
                           'except XENONnT (2025) and (2026), which have no limit outside 3 - 12 and 3 - 8 GeV.',
                           'XLZD: SI arXiv:2410.17137, SD arXiv:2203.02309 (projected median 90% CL).',
                           'Neutrino fog: ' + direct_references.FOG_SOURCE + '; reference, not an exclusion.'])
        with open(pjoin(directory, 'DD_limits.json'), 'w') as out:
            json.dump(data, out, indent=1, allow_nan=False)

    def print_results(self):    
        """ print the latest results on screen """
        
        for label, messages in sorted(self.last_results.get('ID_incomplete_warnings', {}).items()):
            for message in messages:
                logger.warning('%s: %s', label, message)

        # Determine xsi for thermal scenarios with DM < DM tot.                
        dm_scen = 0
        if self.last_results['xsi'] > 0 and self.last_results['xsi'] < 1:
            xsi  = self.last_results['xsi']
            dm_scen = True
        else: 
            xsi = 1
            dm_scen = False

        xsi2 = xsi**2

        mdm= self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])

        under_message  = '%s UNDERABUNDANT     %s' % ('\033[33m', bcolors.ENDC)
        above_message  = '%s OVERABUNDANT      %s' % (bcolors.FAIL, bcolors.ENDC)
        within_message = '%s WITHIN EXP ERROR  %s' % (bcolors.OKGREEN, bcolors.ENDC)

        # skip this if there is a sequential scan going on.
        if self.last_results['Omegah^2'] < 0.:
            pass_relic = ""
        if self.last_results['Omegah^2'] < self.limits._oh2_planck - 2*self.limits._oh2_planck_width:
            pass_relic = under_message
        elif self.last_results['Omegah^2'] > self.limits._oh2_planck + 2*self.limits._oh2_planck_width:
            pass_relic = above_message
        else:
            pass_relic = within_message                                                                

        omega    = self.last_results['Omegah^2']
        x_f      = self.last_results['x_f']
        sigma_xf = self.last_results['sigmav(xf)']
        xsi      = self.last_results['xsi']        

        logger.info("MadDM Results", '$MG:BOLD')
        if dm_scen: 
              logger.info("Define xsi = Relic density/Planck measurement for thermal scenarios.")
              logger.info("Rescaling theory prediction for xsi(direct det.) and xsi^2(indirect det.) for thermal scenarios.\n")

        # halo used by the direct and indirect detection results below
        if any(self.mode[key] for key in ('direct_nucleon', 'direct_electron', 'indirect', 'spectral')):
            rho = pbar_interface.cr_config.local_density(self.maddm_card)
            profile = halo_model.velocity_profile(self.maddm_card)
            logger.info('Local Galactic halo (%s): rho = %.4g GeV/cm^3, vMP = %.4g km/s, vescape = %.4g km/s',
                        profile.name, rho, profile.primary.scale, profile.primary.cutoff)

        if self.mode['relic']:
            logger.info("\n****** Relic Density\nOMEGA IS %f" % omega)
            logger.info( self.form_s('Relic Density') + '= ' + self.form_n(omega)   + '      '  +  pass_relic )
            logger.info( self.form_s('x_f'          ) + '= ' + self.form_s(self.form_n(x_f      ) ) )
            logger.info( self.form_s('sigmav(xf)'   ) + '= ' + self.form_s(self.form_n(sigma_xf ) + ' cm^3 s^-1') )
            logger.info( self.form_s('xsi'          ) + '= ' + self.form_s(self.form_n(xsi      ) ) )
            logger.info('')
            logger.info('Channels contributions:')
            skip = []
            for proc in [k for k in self.last_results.keys() if k.startswith('%_relic_')]:
                if self.last_results[proc] == 0.:
                    skip.append(proc.replace(r"%_relic_", ""))
                    continue
                logger.info( self.form_s(proc.replace(r"%_relic_", "")) + ': %.2f %%' % self.last_results[proc] )
            if len(skip) != 0:
                logger.info('No contribution from processes: %s', ', '.join(skip))

        # direct detection: one column per model scenario, Model (Thermal) = xsi * Model (All DM) only for 0 < xsi < 1
        dd_cols, dd_facs = dd_model_columns(self.last_results.get('xsi', 1.))
        dd_thermal_line = 'Thermal = xsi * All DM, with xsi = Omega/Omega_Planck = %.2e.' % dd_facs[0]

        def dd_block(value, verdict, color, width):
            """value and verdict of one model column; the colour codes go around the padded verdict (alignment)"""
            number = '%.2e' % value if value >= 0 else '-'
            return '%8s  %s%-*s%s' % (number, color, width, verdict, bcolors.ENDC)

        def dd_header(label, width, heads, tail):
            """header of a table of dd_block columns (4 spaces between them, 2 before the limits of tail)"""
            return ('%-*s' % (width, label) + ''.join('%-22s' % h for h in heads[:-1]) + '%-20s' % heads[-1] +
                    tail).rstrip()

        def dd_row(label, width, cells, tail):
            """row of a table: label, the (value, verdict, colour) cells of the model columns, the limits"""
            return '  %-*s' % (width - 2, label) + '    '.join(dd_block(v, t, c, 8) for v, t, c in cells) + '  ' + tail

        if self.mode['direct_nucleon']:
            table = self.direct_detection_table()
            self.last_results['direct_results'] = table

            logger.info('\n****** Direct detection (DM-nucleon):')
            if len(dd_cols) > 1:
                logger.info(dd_thermal_line)
            # verdict of each cross section: EXCLUDED if above at least one of the rescaled limits of the current
            # experiments, ALLOWED if below all of them (the XLZD projection never enters); none for a zero cross
            # section or without prediction
            current = [V['exp'] for V in table['verdicts'] if not V['projection']]

            def nucleon_cell(sig, lims):
                if not sig > 0:
                    return sig, '', ''
                limits = [lim for exp, lim in lims.items() if exp in current and lim > 0]
                if not limits:
                    return sig, 'NO LIMIT', bcolors.GRAY
                if any(sig > lim for lim in limits):
                    return sig, 'EXCLUDED', bcolors.FAIL
                return sig, 'ALLOWED', bcolors.OKGREEN

            width = 27
            # columns of the experiments (XENONnT only inside the mass range of its limits), each as wide as its
            # heading (at least 13)
            shown = self.dd_screen_verdicts(table)
            names = [self.dd_screen_name(V['exp']) for V in shown]
            col = [max(13, len(n) + 5) for n in names]
            ul_heads = ''.join('%*s' % (w, n + ' ul') for w, n in zip(col, names))
            logger.info(dd_header('Cross section [cm^2]', width, dd_cols, ul_heads))
            for D in table['rows']:
                cells = [nucleon_cell(dd_scaled(D['sig'], f), D['lims']) for f in dd_facs]
                logger.info(dd_row(D['n'], width, cells, ''.join('%*s' % (w, self.dd_limit_text(D['lims'][V['exp']]))
                                                                 for w, V in zip(col, shown))))
            # R_DD of each experiment shown (the XLZD projection too), right-aligned with its ul column: one row with
            # the title for All DM alone, one row per model column under the title otherwise
            prefix = width + 22 * len(dd_cols) - 2
            r_title = 'R_DD = expected signal / signal at 90% CL'
            r_heads = ''.join('%*s' % (w, n) for w, n in zip(col, names))
            logger.info('')
            logger.info(('%-*s' % (prefix, '' if len(dd_cols) == 1 else r_title) + r_heads).rstrip())
            r_rows = [(r_title, 1.)] if len(dd_cols) == 1 else [('  ' + c, f) for c, f in zip(dd_cols, dd_facs)]
            for label, f in r_rows:
                cells = ['no limit' if V['R'] < 0 else '%.2e' % dd_scaled(V['R'], f) for V in shown]
                logger.info(('%-*s' % (prefix, label) + ''.join('%*s' % (w, c) for w, c in zip(col, cells))).rstrip())
            logger.info('')
            logger.info('  ul: published 90% CL limits rescaled to the model:')
            logger.info('    - a model is excluded if R_DD > 1 for at least one experiment%s'
                        % (' (XLZD excluded)' if len(current) < len(table['verdicts']) else ''))
            logger.info('    - n/a = cross section is 0;')
            logger.info('    - no limit = mass outside the limit table or no reference signal.')
            hidden = [V['exp'] for V in table['verdicts'] if V not in shown]
            if hidden:
                ranges = [self.dd_mass_range(exp) for exp in hidden]
                logger.info('  %s: not shown, no limit at this DM mass (limits at %s GeV; see MadDM_results.txt).'
                            % (', '.join(self.dd_screen_name(exp) for exp in hidden),
                               ', '.join('%g - %g' % r for r in ranges if r)))
            if 'XLZD' in [V['exp'] for V in table['verdicts']]:
                logger.info('  XLZD ul: projected sensitivity (%s), not used for the verdicts.'
                            % self.xlzd_exposure().replace('ty', ' t yr'))
            self.dd_fog_screen('nucleon', dd_cols, dd_facs, width)
            self._log_recoil_files(['dRdE_nucleon.dat', 'dRdt_nucleon.dat', 'dRdE_modul_avg_nucleon.dat'])

        if self.mode['direct_electron'] and (mdm <= self.maddm_card['direct_electron_dm_mass_max'] or self.maddm_card['direct_electron_mode']=='always'):

            # XENON10 / XENON1T S2-only results (the Xenon rates are always computed, also if not written)
            has_s2 = 'Xenon10_signal' in self.last_results
            sigma_e = self.last_results['sigma_e']
            width = 27
            logger.info('\n****** Direct detection (DM-electron):')
            if len(dd_cols) > 1:
                logger.info(dd_thermal_line)
            if sigma_e < 0:
                logger.info('  Sigma_e: no theory prediction')
            else:
                # XENONnT (2026), DAMIC-M, DarkSide-50 as published and rescaled to the model (*): always shown, NO LIMIT
                # outside their mass range; XENON10, XENON1T S2-only (**): limit on sigma_e equivalent to
                # p-value < 1 - CL
                rows = []
                for exp, (name, _, _) in DME_EXPERIMENTS.items():
                    rows += [('Sigma_e_' + name, self.last_results.get('lim_sigma_e_' + exp, -1)),
                             ('Sigma_e_%s (*)' % name, self.last_results.get('lim_sigma_e_%s_rescaled' % exp, -1))]
                s2_rows = [('Sigma_e_XENON%s (**)' % e, self.last_results.get('lim_sigma_e_XENON%s' % e, -1))
                           for e, use in (('10', __dme_use_xenon10_pvalue__), ('1T', __dme_use_xenon1t_pvalue__))
                           if use and has_s2]
                rows += s2_rows
                width = max([27] + [len(label) + 4 for label, _ in rows])
                logger.info(dd_header('Cross section [cm^2]', width, dd_cols, '%12s' % 'Upper limit'))
                for label, ul in rows:
                    cells = []
                    for f in dd_facs:
                        sig = sigma_e * f
                        if not ul > 0:
                            cells.append((sig, 'NO LIMIT', bcolors.GRAY))
                        elif sig > ul:
                            cells.append((sig, 'EXCLUDED', bcolors.FAIL))
                        else:
                            cells.append((sig, 'ALLOWED', bcolors.OKGREEN))
                    logger.info(dd_row(label, width, cells, '%12s' % ('%.2e' % ul if ul > 0 else 'no limit')))
                logger.info('')
                logger.info('  (*)  = ' + DME_RESCALED_NOTE)
                if s2_rows:
                    logger.info('  (**) = from the recoil spectrum of the model and the S2-only data')
            self.dd_fog_screen('electron', dd_cols, dd_facs, width)
            self._log_recoil_files(['dRdE_electron.dat', 'dRdne_electron_XENON10.dat', 'dRdS2_electron_XENON10.dat',
                                    'dRdS2_electron_XENON1T.dat', 'dRdt_electron.dat', 'dRdE_modul_avg_electron.dat',
                                    'dRdE_electron_Si.dat', 'dRdQ_electron_Si.dat', 'dRdE_modul_avg_electron_Si.dat'])

        # INDIRECT DETECTION
        detailled_keys = [k for k in self.last_results.keys() if k.startswith('taacsID#')]

        def print_sigmav_with_limits(detailled_keys, filter_, exp_label, no_lim):
            ''' filter is a lambda for the processes to display 
                this method returns True if there are light quarks in the final states
            '''
            skip = []
            light_s = False
            if len(detailled_keys) > 0:
                for key in detailled_keys:
                    process = key.split('#')[-1]
                    if not filter_(process):
                        continue
                    finalstate = ".".join(self.str_processes[process].final_states)
                    if '3.-3' in finalstate or '2.-2' in finalstate or '1.-1' in finalstate:
                        light_s = True
                    s_alldm   = self.last_results[key]
                    s_thermal = s_alldm * xsi2
                    if s_alldm <= 10**(-100): 
                        skip.append(process)
                        continue
                    s_ul = self.last_results['lim_' + key]
                    self.print_ind(process, s_thermal, s_alldm, s_ul, exp = exp_label, thermal= dm_scen, no_lim = no_lim) 

            if len(skip) >= 1:        
                logger.info('Skipping zero cross section processes for: %s', ', '.join(skip))
            return light_s

        if self.mode['indirect'] or self.mode['spectral']:
            logger.info('\n****** Indirect detection:')
            rule = self._mw_shm_rule
            if rule is not None:
                logger.info('Galactic rates: RMS relative speed %.4g km/s (%d integration speeds)',
                            halo_model.rms_speed(rule)*halo_model.C_KMS, len(rule))
            elif self.mode['indirect']:
                logger.info('Galactic charged and GCE rates: fixed vave = %.4g c', self.maddm_card['vave_indirect_pbar'])
            logger.info('<sigma v> method: %s ' % self.maddm_card['sigmav_method'])

        if self.mode['indirect']:
            logger.info('====== continuum spectrum final states')
            halo_vel = self.maddm_card['vave_indirect_cont']
            logger.info('DM particle halo velocity: %s c ' % halo_vel)
            sigtot_alldm     = self.last_results['taacsID']
            sigtot_SM_alldm  = self.last_results['tot_SM_xsec']
            sigtot_th        = sigtot_alldm * xsi2
            sigtot_SM_th     = sigtot_SM_alldm * xsi2

            if not pbar_interface.card_value(self.maddm_card, 'dwarf_limits', True):
                logger.info('Dwarf analysis OFF (dwarf_limits=False); annihilation rates only:')
                print_sigmav_with_limits(detailled_keys,
                    filter_=lambda process: not self.is_spectral_finalstate(self.str_processes[process]),
                    exp_label='', no_lim=True)
                self.print_ind('DM DM > all', sigtot_th, sigtot_alldm, -1., thermal=dm_scen, no_lim=True)
            else:
                logger.info('*** Print <sigma v> [cm^3 s^-1] with Fermi dSph limits')
                if halo_vel > self.vave_indirect_cont_range[0] and halo_vel < self.vave_indirect_cont_range[1]:
                    light_s = print_sigmav_with_limits(detailled_keys, filter_ = lambda process: not self.is_spectral_finalstate(self.str_processes[process.replace("taacsID#","")]), exp_label = 'Fermi dSph', no_lim = False)
                    if light_s:
                        logger.info('Using generic Fermi dSph limits for light quarks (u,d,s)')

                    if self.last_results.get('Fermi_omitted_sigmav', 0.) > 0 and self.mode['indirect'] != 'sigmav':
                        used = self.last_results.get('Fermi_model_sigmav', sigtot_SM_alldm)
                        self.print_ind('DM DM > supported channels', used*xsi2, used,
                                       self.last_results['Fermi_sigmav'], thermal=dm_scen,
                                       no_lim=not (self.vave_indirect_cont_range[0] < halo_vel < self.vave_indirect_cont_range[1]))
                    elif self.maddm_card['sigmav_method']!= 'inclusive':     
                        self.print_ind('DM DM > all',sigtot_th , sigtot_alldm, self.last_results['Fermi_sigmav'],  thermal= dm_scen)
                    else: 
                        self.print_ind('DM DM > SM SM', sigtot_SM_th , sigtot_SM_alldm, self.last_results['Fermi_sigmav'],  thermal= dm_scen)
                    logger.info('')
            
                else:
                    light_s = print_sigmav_with_limits(detailled_keys, filter_ = lambda process: not self.is_spectral_finalstate(self.str_processes[process.replace("taacsID#","")]), exp_label = 'Fermi dSph', no_lim = True)
                    if light_s:
                        logger.info('Using generic Fermi dSph limits for light quarks (u,d,s)')
                
                    if self.last_results.get('Fermi_omitted_sigmav', 0.) > 0 and self.mode['indirect'] != 'sigmav':
                        used = self.last_results.get('Fermi_model_sigmav', sigtot_SM_alldm)
                        self.print_ind('DM DM > supported channels', used*xsi2, used,
                                       self.last_results['Fermi_sigmav'], thermal=dm_scen,
                                       no_lim=not (self.vave_indirect_cont_range[0] < halo_vel < self.vave_indirect_cont_range[1]))
                    elif self.maddm_card['sigmav_method']!= 'inclusive':     
                        self.print_ind('DM DM > all',sigtot_th , sigtot_alldm, self.last_results['Fermi_sigmav'],  thermal= dm_scen, no_lim = True)
                    else: 
                        self.print_ind('DM DM > SM SM', sigtot_SM_th , sigtot_SM_alldm, self.last_results['Fermi_sigmav'],  thermal= dm_scen, no_lim = True)
            
                    logger.info('')
                    logger.warning('Fermi dSph limits cannot be calculated since DM halo velocity not compatible with dSph.')
   
        if self.mode['indirect']:
            self.print_pbar_results()
        if self.mode['indirect'] in ('flux_source', 'flux_earth'):
            dbar_interface.print_results(getattr(self, '_dbar_result', {}), logger.info)
            result=getattr(self,'_gce_result',{})
            logger.info('====== Galactic-center excess: prompt spectral fit')
            if result.get('status')=='ok':
                logger.info('Best-fit <sigma v> = %.6e -%.3e +%.3e cm^3/s',result['sigmav_best_cm3s'],result['error_minus_cm3s'],result['error_plus_cm3s'])
                logger.info('GCE one-sided 95%% <sigma v> upper limit = %.6e cm^3/s', result['sigmav95_cm3s'])
                logger.info('GCE chi2 / dof = %.6g / %s; upper-limit rows checked separately',result['chi2'],result['ndof'])
                logger.info('GCE best fit exceeds %d of %d systematic upper-band checks',sum(row['exceeds_sys_upper'] for row in result['upper_limit_checks']),result['upper_limit_bins'])
            else:
                logger.info('GCE fit: NOT EVALUATED (%s)', result.get('reason', result.get('status', 'not_evaluated')))
            if self._cr_earth_summary:
                for species in cr_earth.ACTIVE:
                    row = self._cr_earth_summary.get(species)
                    if row:
                        logger.info('%s flux at Earth: %s', species, row.get('file', row['status']))

        if self.mode['spectral']:
            logger.info('====== line spectrum final states')
            halo_vel = self.maddm_card['vave_indirect_line']
            if self._mw_shm_rule is None:
                logger.info('DM particle halo velocity: %s c', halo_vel)
            logger.info('*** Print <sigma v> [cm^3 s^-1] with %s single-channel line limits' % ', '.join([name.replace('_', ' ') for name in self.line_experiments.iternames()]))

            # if halo_vel > self.vave_indirect_line_range[0] and halo_vel < self.vave_indirect_line_range[1]:
            print_sigmav_with_limits(detailled_keys, filter_ = lambda process: self.is_spectral_finalstate(self.str_processes[process.replace("taacsID#","")]), exp_label = 'Line GC', no_lim = False)

            if self._mw_shm_rule is None and not (self.vave_indirect_line_range[0] < halo_vel < self.vave_indirect_line_range[1]):
                logger.warning('DM halo velocity not compatible with GC, line limits application is this case is not guaranteed.')
            logger.info('')
            logger.info('*** Line limits from ' + ', '.join([name.replace('_', ' ') for name in self.line_experiments.iternames()]))
            self.print_line_results(xsi2)

            # else:
            #     print_sigmav_with_limits(detailled_keys, filter_ = lambda process: self.is_spectral_finalstate(process.split('_')[-1]), exp_label = 'Line GC', no_lim = True)
            #     logger.info('')
            #     logger.warning('Line limits cannot be calculated since DM halo velocity not compatible with GC.')

        # Internal: save the results as a numpy dictionary
        # np.save(pjoin(self.dir_path, 'output','Results'), self.last_results)

        logger.info('')


    def create_symlink_to_events(self, indirect_directory, events_run, output_run):
        ''' when sigmav_method != inclusive, then we need to create a symlink to the events_run directory in the output_dir '''
        if os.path.isdir(events_run) and not os.path.islink(pjoin(output_run, 'Output_' + indirect_directory)):
            os.symlink( pjoin(events_run), pjoin(output_run, 'Output_' + indirect_directory) )  

    def save_remove_output(self, scan=False):
        """Publish the results in every run folder and retain the requested products."""
        from . import run_products

        run_name = self.last_results['run']
        assert run_name == self.run_name
        level = self._output_level
        indirect = self.mode['indirect']
        flux_mode = indirect in ('flux_source', 'flux_earth')
        output_dir = pjoin(self.dir_path, 'output')
        run_dir = pjoin(output_dir, run_name)

        self.save_summary_single(relic=self.mode['relic'], direct=self.mode['direct_nucleon'],
                                 direct_electron=self.mode['direct_electron'], indirect=indirect,
                                 spectral=self.mode['spectral'], fluxes_source=flux_mode)

        if self.mode['direct_nucleon']:
            try:
                self.write_dd_limits(run_dir)
            except (OSError, ValueError, TypeError) as error:
                logger.warning('Could not write DD_limits.json: %s', error)
        self.write_run_result_json(run_dir)

        for directory in self.indirect_directories:
            events_run = pjoin(self.dir_path, directory, 'Events', run_name)
            if level == 'off':
                if os.path.isdir(events_run):
                    shutil.rmtree(events_run)
            elif self.maddm_card['sigmav_method'] != 'inclusive':
                self.create_symlink_to_events(directory, events_run, run_dir)

        run_products.copy_scan_plotters(output_dir)
        if level == 'off':
            run_products.keep_summary_files(run_dir)
            return
        if not scan:
            self.save_MadDM_card()
        if flux_mode:
            self.save_spec_flux(run_dir, spec_source=True, flux_earth=True)
        source_method = self.maddm_card['indirect_flux_source_method'] if flux_mode else None
        mass = (self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])
                if self._dbar_comparison else None)
        run_products.write_run_products(run_dir, recoil=True, source_method=source_method, dbar_mass=mass)

    def write_run_result_json(self, directory):
        """Save the scalar analysis results also reported in the text summary."""
        import json

        def write(name, values):
            values = {key: value.item() if isinstance(value, np.generic) else value
                      for key, value in values.items()}
            values = {key: None if isinstance(value, float) and not np.isfinite(value) else value
                      for key, value in values.items()}
            with open(pjoin(directory, name), 'w') as out:
                json.dump(values, out, indent=2, allow_nan=False)
                out.write('\n')

        results = self.last_results
        mass = self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])
        if self.mode['relic']:
            write('Relic_density.json', dict(mass_GeV=mass, omega_h2=results['Omegah^2'],
                  reference_omega_h2=self.limits._oh2_planck, reference_error=self.limits._oh2_planck_width,
                  xsi=results['xsi'], x_f=results['x_f'], sigmav_xf_cm3s=results['sigmav(xf)']))
        if self.mode['direct_electron']:
            skipped = (mass > self.maddm_card['direct_electron_dm_mass_max'] and
                       self.maddm_card['direct_electron_mode'] != 'always')
            keys = ['sigma_e', self.DD_MEDIATOR_FLAG['electron'], *self.dme_scan_keys(),
                    'pvalue_Xenon10_thermal', 'pvalue_Xenon1T_thermal']
            write('DD_electron_limits.json', dict(mass_GeV=mass, xsi=results['xsi'],
                  status='skipped_mass_cut' if skipped else 'evaluated',
                  **{k: results[k] for k in keys if k in results}))
        if self.mode['spectral']:
            lines = {k: v for k, v in results.items() if k.startswith('line_')}
            for key, value in results.items():
                stem, separator, process = key.partition('#')
                if separator and stem in ('taacsID', 'err_taacsID', 'lim_taacsID'):
                    name = process.removesuffix('_experiment') if stem == 'lim_taacsID' else process
                    if name in self.str_processes and self.is_spectral_finalstate(self.str_processes[name]):
                        lines[key] = value
            if lines:
                write('Gamma_line_limits.json', dict(mass_GeV=mass, **lines))

    # This aux function saves the spectra/fluxes in the given directory out_dir
    def save_spec_flux(self, out_run, spec_source = False, flux_source = False, flux_earth = False):

        spec_method = self.maddm_card['indirect_flux_source_method']
       
        if spec_source:
            x = self.Spectra.spectra['log10x']
            for spec in self.Spectra.spectra.keys():
                header = '# ' + spec + '\t' + self.maddm_card['indirect_flux_source_method'] + ' spectra at source\n' + '# Log10(x=Ekin/mDM)    dn/dlogx'
                if 'x' not in spec:
                    dndlogx = self.Spectra.spectra[spec]
                    if np.ndim(dndlogx) != 1 or len(dndlogx) != len(x) or not len(x):
                        continue
                    errors = self.Spectra.errors[spec]
                    aux.write_data_to_file(x, dndlogx, errors = errors, filename = pjoin(out_run, spec + '_spectrum_' + spec_method +'.dat'), header = header)

        if flux_earth:
            e = self.Spectra.flux_source['e']
            for species, values in self.Spectra.flux_earth.items():
                if species == 'e':
                    continue
                differential = values['dPhidE']
                if not len(e) or len(differential) != len(e):
                    continue
                header = '# %s: target-integrated prompt flux (%s source)\n' % (species, spec_method)
                header += '# E[GeV]    dPhi/dE [cm^-2 s^-1 GeV^-1]'
                aux.write_data_to_file(e, differential, errors=False,
                    filename=pjoin(out_run, species+'_dphide_'+spec_method+'.dat'), header=header)

    def print_ind(self,what, sig_th, sig_alldm, ul,  thermal=False ,direc = False , exp='Fermi dSph', no_lim = False,
                  what_width=20, mark=''):
        ''' to print the output on screen. Set no_lim = True to avoid printing the experimental ul (e.g. Fermi dSph ul for wrong dm velocity).
            what_width: width of the label column; mark: footnote mark after "<exp> ul", e.g. (*) '''
        
        alldm_mess = self.det_message_screen(sig_alldm , ul)
        what = '{0:{1}}'.format(what, what_width)
        exp = exp + ' ul' + (' ' + mark if mark else '')

        if not direc and not no_lim:

            if thermal:
                th_mess    = self.det_message_screen(sig_th    , ul)
                line = what + self.form_s('Thermal = '+ self.form_n(sig_th))  + '   ' + self.form_s(th_mess)
                line = line +              '\t' + self.form_s('All DM = '  + self.form_n(sig_alldm) ) + '   ' + self.form_s(alldm_mess)
                line = line + '\t' + '{0:16}'.format(exp) + ' = ' +  self.form_n(ul)

            else:                                                                                                                                                           
                line = what  + self.form_s('All DM = ' + self.form_n(sig_alldm) ) + '   ' + self.form_s(alldm_mess)                               
                line = line + '\t' + '{0:16}'.format(exp) + ' = ' +  self.form_n(ul)

        elif not direc and no_lim:

            if thermal:
                th_mess    = self.det_message_screen(sig_th    , -1)
                line = what + self.form_s('Thermal = ' +  self.form_n(sig_th))  + '   ' + self.form_s(th_mess)
                line = line +              '\t' + self.form_s('All DM = ' + self.form_n(sig_alldm) ) + '   ' + self.form_s(alldm_mess)
            else:
                line = what+ self.form_s('All DM = ' + self.form_n(sig_alldm)) + '   ' + self.form_s(alldm_mess)

        logger.info(line)
    
    def print_line_results(self, xsi2):
        ''' method to print and format the line analysis results '''
        def colored_message(n1, n2):
            ''' don't use det_message_screen because you can't ensure alignment:
                there the colors are already inside the string, so they are kept into account
                while filling the available space;
                so return the color and the message separately to handle alignment.
            '''
            if n2 <= 0:
                return "NO LIMIT", bcolors.GRAY
            elif n1 > n2 and n2 > 0:
                return "EXCLUDED", bcolors.FAIL
            else:
                return "ALLOWED", bcolors.OKGREEN
        if any(experiment.roi_description is None for experiment in self.line_experiments):
            logger.info("Halo profile for legacy/custom line limits: %s", self.last_results["density_profile"])
        for line_exp in self.line_experiments:
            str_part = "line_%s_" % line_exp.get_name()
            logger.info("==== %s %s====" % (line_exp.get_name().replace('_', ' '), "="*max([0, 100 - len(line_exp.get_name())])))
            logger.info("ROI: %.1f" % self.last_results[str_part + "roi"])
            str_part_peak = str_part + 'peak'
            energy_peaks = collections.OrderedDict(sorted([(k, v) for k, v in self.last_results.items() if str_part_peak in k and not any(['states' in k, 'error' in k, 'like' in k, 'pvalue' in k]) and v != -1], key = lambda item: item[1])) # key = "line_<exp_name>_peak_<num>", value = energy peak
            roi_warning = self.last_results[str_part + "roi_warning"]
            if roi_warning != "":
                logger.warning(roi_warning)
            if line_exp.roi_description:
                logger.info("%s [arXiv:%s]", line_exp.roi_description, line_exp.arxiv_number)
                logger.info("Local DM density used for this template: %.4g GeV/cm^3", line_exp.rho_sun)
            else:
                logger.info("J = %.6e GeV^2 cm^-5" % self.last_results[str_part + "Jfactor"])
            quantity = line_exp.peak_quantity
            logger.info("detection range: %.4e -- %.4e GeV" % (line_exp.detection_range[0], line_exp.detection_range[1]))
            if len(energy_peaks) == 0:
                logger.info(bcolors.BOLD + "No peaks found: out of detection range." + bcolors.ENDC)
            else:
                # find first column maximum length for nice table format
                # for each peak, the first column has a length = len("peak" + "<peak_number>" + "(<label_merged>)")
                first_col_len = max([len("peak_%d(%s)" % (int(k.split('_')[-1]), self.last_results[k + '_states'])) for k in energy_peaks.keys()])
                row_format = r"{" + "0:%ds" % first_col_len + r"}"
                if self.mode['relic']:
                    mid_line_len = 10+1+8+3+10+1+8+3+10
                    headers_low = "{0:s}   {2:^12s}   {3:^10s} {1:8s}   {4:^10s} {1:8s}   {5:^10s}".format(" "*first_col_len, "", "", "All DM", "Thermal", "UL")
                else:
                    mid_line_len = 10+1+8+3+10
                    headers_low = "{0:s}   {2:^12s}   {3:^10s} {1:8s}   {4:^10s}".format(" "*first_col_len, "", "", "All DM", "UL")
                len_headers = len(headers_low)
                headers_up_format = r"{" + "0:%ds" % (len_headers - mid_line_len) + r"}{" + "1:^%ds" % (mid_line_len) + r"}"
                headers_mid_format = r"{" + "0:%ds" % first_col_len + r"}{" + "1:^%ds" % (len_headers - mid_line_len - first_col_len) + r"}{" + "2:-^%ds" % (mid_line_len) + r"}"
                logger.info("-"*len_headers)
                title = "Flux" if quantity == "flux" else "Equivalent two-photon <sigma v>"
                logger.info(headers_up_format.format(" ", "%s [%s]" % (title, line_exp.peak_units)))
                logger.info(headers_mid_format.format(" ", "Energy [GeV]", ""))
                logger.info(headers_low)
                logger.info("-"*len_headers)
                for k, peak in energy_peaks.items():
                    num = int(k.split('_')[-1])
                    error_code = self.last_results[str_part + "peak_%d_error" % num]
                    flux    = self.last_results[str_part + quantity + "_%d" % num]
                    flux_UL = self.last_results[str_part + quantity + "_UL_%d" % num]
                    allowed_or_excluded, color       = colored_message(flux, flux_UL)
                    allowed_or_excluded_th, color_th = colored_message(flux*xsi2, flux_UL)
                    error_string = "   %s# error: %s%s" % ('\033[33m', error_code, bcolors.ENDC) if error_code != 0 else ''
                    if self.mode['relic']:
                        logger.info(row_format.format("peak_%d(%s)" % (num, self.last_results[k + "_states"])) + "   {0:^12.4e}   {1:^10.4e} {6:s}{2:<8s}{8:s}   {3:^10.4e} {7:s}{4:<8s}{8:s}   {5:^10.4e}".format(peak, flux, allowed_or_excluded, flux*xsi2, allowed_or_excluded_th, flux_UL, color, color_th, bcolors.ENDC) + error_string)
                    else:
                        logger.info(row_format.format("peak_%d(%s)" % (num, self.last_results[k + "_states"])) + "   {0:^12.4e}   {1:^10.4e} {4:s}{2:<8s}{5:s}   {3:^10.4e}".format(peak, flux, allowed_or_excluded, flux_UL, color, bcolors.ENDC) + error_string)
                    try:
                        like    = self.last_results[str_part + "like_%d"    % num]
                        pvalue  = self.last_results[str_part + "pvalue_%d"  % num]
                        logger.debug("peak_%d: loglike = %.4e, p-value = %f" % (num, like, pvalue))
                    except KeyError:
                        continue
                logger.info("-"*len_headers)

    def save_summary_single(self, relic = False, direct = False , direct_electron = False, indirect = False , spectral = False , fluxes_source = False , fluxes_earth = False):

        point = self.last_results['run']
        # creting symlink to Events folder in Inidrect output directory
        #if not os.path.exists(pjoin(self.dir_path, 'output' , point)) :
        #    os.symlink(pjoin(self.dir_path,'Indirect','Events'), pjoin(self.dir_path, 'output' , 'Output_Indirect') )
                    
        def form_s(stringa):
            formatted = '{0:30}'.format(stringa)
            return  formatted
        
        def form_n(num):
            formatted = '{0:3.2e}'.format(num)
            return formatted
        
        mdm= self.param_card.get_value('mass', self.proc_characteristics['dm_candidate'][0])

        out = open(pjoin(self.dir_path, 'output', point, 'MadDM_results.txt'),'w')
 
        out.write('################################################\n')
        out.write('#                 MadDM v. ' + str(self.MadDM_version) +'                 #\n' )
        out.write('################################################\n\n\n')

        for label, messages in sorted(self.last_results.get('ID_incomplete_warnings', {}).items()):
            for message in messages:
                out.write('# WARNING ['+label+']: '+message+'\n')
        for key in sorted(self.last_results):
            if key.endswith(('_omitted_sigmav', '_omitted_fraction')):
                out.write('%s = %.10e\n' % (key, self.last_results[key]))

        if direct or direct_electron or indirect or spectral:
            rho = pbar_interface.cr_config.local_density(self.maddm_card)
            profile = halo_model.velocity_profile(self.maddm_card)
            out.write('# Galactic halo for recoil rates and Galactic signals\n')
            out.write('halo_velocity_profile = %s\n' % profile.name)
            out.write('rhoDM = %.10e # GeV/cm^3\nvMP = %.10e # km/s\nvescape = %.10e # km/s\n' %
                      (rho, profile.primary.scale, profile.primary.cutoff))
            out.write('# Velocity inputs and tabulation: %s\n' % halo_model.VELOCITY_OUTPUT)
        if indirect or spectral:
            halo = self._mw_velocity_info()
            out.write('mw_velocity_model = %s\n' % halo['velocity_model'])
            if halo['velocity_model'] == 'halo':
                out.write('mw_shm_rms_relative_speed_kms = %.10e\nmw_shm_npts = %d\n' %
                          (halo['velocity']*halo_model.C_KMS, halo['nodes']))

        if relic:
            out.write('################################################\n')
            out.write('# Relic Density                                #\n')
            out.write('################################################\n\n')

            relic, planck , message = self.last_results['Omegah^2'] , self.limits._oh2_planck , self.det_message(self.last_results['Omegah^2'], self.limits._oh2_planck) 
    
            out.write(form_s('Omegah2')       + '= ' + form_n(relic)  + '\n')
            out.write(form_s('Omegah_Planck') + '= ' + form_n(planck) + '\n')
            if self.last_results['xsi'] > 0: 
                out.write(form_s('xsi')   + '= ' + form_n(self.last_results['xsi'])        + ' \t # xsi = (Omega/Omega_Planck)\n' )
            out.write(form_s('x_f')       + '= ' + form_n(self.last_results['x_f'])        + '\n' ) 
            out.write(form_s('sigmav_xf') + '= ' + form_n(self.last_results['sigmav(xf)']) + ' \t # cm^3 s^-1\n' ) 
            out.write("# % of the relic density channels\n")
            for proc in [k for k in self.last_results.keys() if k.startswith('%_relic_')]:
                out.write( form_s("%_" + proc.replace('%_relic_','')) + '= %.2f %%\n' % self.last_results[proc] )

        # direct detection: [Model (Thermal), Model (All DM)] for 0 < xsi < 1, else the All DM value alone
        dd_cols, dd_facs = dd_model_columns(self.last_results.get('xsi', 1.))
        dd_thermal = len(dd_cols) > 1
        dd_cols_text = ', '.join(dd_cols)
        dd_scenario = ('# Thermal = xsi * All DM, with xsi = Omega/Omega_Planck = %s.\n' % form_n(dd_facs[0])
                       if dd_thermal else '# Assuming All DM.\n')
        dd_width = 20 if dd_thermal else 11  # value column before the comments

        def dd_values(value):
            values = [form_n(dd_scaled(value, f)) for f in dd_facs]
            return '[' + ', '.join(values) + ']' if dd_thermal else values[0]

        def dd_mediator(key):
            out.write('\n# Light-mediator check:\n# 0 ok; 1 light/massless t-channel mediator; 2 several t-channel '
                      'mediators; 4 near-degenerate s/u-channel mediator.\n')
            out.write(form_s(key) + '= ' + '%d' % self.last_results.get(key, -1) + '\n')

        if direct:

            out.write('\n################################################\n')
            out.write('# Direct Detection - Nuclear Recoil            #\n')
            out.write('################################################\n')
            out.write(dd_scenario)
            table = self.direct_detection_table()
            out.write('# R_DD_<experiment> = expected signal / signal at its 90% CL limit' +
                      (': [%s].\n' % dd_cols_text if dd_thermal else '.\n'))
            out.write('# > 1: excluded; -1: no limit (mass outside the limit table, no reference signal); 0: no signal of '
                      'the model.\n')
            for V in table['verdicts']:
                note = V['label']
                if V['projection']:
                    note += ', projected median 90% CL sensitivity, LZ efficiency'
                out.write(form_s('R_DD_' + V['exp']) + '= ' + '%-*s' % (dd_width, dd_values(V['R'])) + ' # ' + note + '\n')
            out.write(form_s('DD_LZ_SI_fraction') + '= ' +
                      '%-*s' % (dd_width, form_n(self.last_results.get('DD_LZ_SI_fraction', -1.))) +
                      ' # Fraction of the LZ signal of the model from its SI couplings, N_SI / (N_SI + N_SD)\n')
            uls = ['%s ul' % DD_EXPERIMENTS[V['exp']][0] for V in table['verdicts']]
            out.write('\n# Cross sections of the model [cm^2] and the published limits rescaled to the model (sigma / R_DD):\n'
                      '# [%s]\n'
                      '# -1: no limit or no prediction; -2: n/a (zero cross section) or no sensitivity (R_DD = 0).\n'
                      % ', '.join(dd_cols + uls))
            for D in table['rows']:
                values = [dd_scaled(D['sig'], f) for f in dd_facs] + list(D['lims'].values())
                out.write(form_s(D['n']) + '= [' + ', '.join(form_n(v) for v in values) + ']\n')
            self.dd_fog_file('nucleon', out, form_s, form_n, dd_cols_text if dd_thermal else '', dd_values)
            dd_mediator(self.DD_MEDIATOR_FLAG['nucleon'])

        if direct_electron and (mdm <= self.maddm_card['direct_electron_dm_mass_max'] or self.maddm_card['direct_electron_mode']=='always'):

            out.write('\n################################################\n')
            out.write('# Direct Detection - Electron Recoil           #\n')
            out.write('################################################\n')
            out.write(dd_scenario)
            cross_DMe = self.last_results['sigma_e']
            has_s2 = 'Xenon10_signal' in self.last_results  # Xenon rates computed
            s2 = [(e, use) for e, use in (('10', __dme_use_xenon10_pvalue__), ('1T', __dme_use_xenon1t_pvalue__))
                  if use and has_s2]
            out.write('# Cross sections of the model and 90%% CL upper limits [cm^2]: [%s, Upper limit]\n' % dd_cols_text)
            out.write('# -1: no limit (mass outside the range, no reference table) or no prediction; -2: no signal of '
                      'the model in the window of the experiment.\n')
            out.write('# (*)  %s\n' % DME_RESCALED_NOTE)
            if s2:
                out.write('# (**) from the recoil spectrum of the model and the S2-only data\n')
            rows = []
            for exp, (name, _, _) in DME_EXPERIMENTS.items():
                rows += [('Sigma_e_' + name, exp, ''), ('Sigma_e_%s_resc' % name, exp + '_rescaled', '(*)')]
            rows += [('Sigma_e_XENON%s' % e, 'XENON%s' % e, '(**)') for e, _ in s2]
            entries = []
            for key, suffix, mark in rows:
                values = [dd_scaled(cross_DMe, f) for f in dd_facs] + [self.last_results.get('lim_sigma_e_' + suffix, -1)]
                entries.append((form_s(key) + '= [' + ', '.join(form_n(v) for v in values) + ']', mark))
            mark_width = max(len(e) for e, _ in entries) + 1
            for entry, mark in entries:
                out.write(('%-*s# %s' % (mark_width, entry, mark) if mark else entry) + '\n')
            out.write('\n# R_DD_e_<experiment> = expected signal / signal at its 90%% CL limit, N_model/N_ref(sigma_lim)%s.\n'
                      '# > 1: excluded; -1: no limit; 0: no signal of the model. XENON10, XENON1T: s/s_up of the '
                      'S2-only data.\n' % (': [%s]' % dd_cols_text if dd_thermal else ''))
            for exp in list(DME_EXPERIMENTS) + ['XENON%s' % e for e, _ in s2]:
                values = [dd_scaled(self.last_results.get('R_DD_e_' + exp, -1.), f) for f in dd_facs]
                text = '[' + ', '.join(form_n(v) for v in values) + ']' if dd_thermal else form_n(values[0])
                out.write(form_s('R_DD_e_' + exp) + '= ' + text + '\n')
            if s2:
                cls = {'10': __dme_xenon10_cl__, '1T': __dme_xenon1t_cl__}
                same = len(set(cls[e] for e, _ in s2)) == 1
                out.write('\n# p-values from the binned S2-only data%s%s\n'
                          % (' (excluded if < %.2g)' % (1. - cls[s2[0][0]]) if same else '',
                             ': [%s]' % dd_cols_text if dd_thermal else ''))
                for e, _ in s2:
                    values = [self.last_results.get('pvalue_Xenon%s_thermal' % e, -1)] if dd_thermal else []
                    values.append(self.last_results.get('pvalue_Xenon%s' % e, -1))
                    text = '[' + ', '.join(form_n(v) for v in values) + ']' if dd_thermal else form_n(values[0])
                    out.write(form_s('Xenon%s_pvalue' % e) + '= ' + text +
                              ('' if same else ' # excluded if < %.2g' % (1. - cls[e])) + '\n')
            self.dd_fog_file('electron', out, form_s, form_n, dd_cols_text if dd_thermal else '', dd_values)
            dd_mediator(self.DD_MEDIATOR_FLAG['electron'])

        if indirect is True:
            indirect = getattr(self, 'mode', {}).get('indirect', True)
        if indirect or spectral:

            dwarfs_enabled = pbar_interface.card_value(self.maddm_card, 'dwarf_limits', True)
            sigmav_meth = self.maddm_card['sigmav_method'] # method actually used
            method = self.maddm_card['indirect_flux_source_method']
            
            out.write('\n################################################\n')
            out.write('# Indirect Detection                           #\n')
            out.write('################################################\n')
            if indirect:
                out.write('Fermi_status = %s\n' % self.last_results.get('Fermi_status', 'not_evaluated'))
                if self.last_results.get('ID_all_bounds_disabled'):
                    out.write('# WARNING: '+INDIRECT_BOUNDS_OFF_WARNING+'\n')

            if dwarfs_enabled or spectral:
                out.write('# Results in brackets display [prediction, upper limit]\n\n')
            else:
                out.write('# Annihilation rates only; dwarf analysis disabled\n\n')
            out.write('# Annihilation cross section computed with the method: ' + sigmav_meth)

            def collect_processes(processes, filter_):
                proc_list = []
                for name in processes:                                                                                                                                     
                    proc = name.replace('taacsID#','')
                    if not filter_(proc):
                        continue
                    proc_list.append(proc)
                return proc_list

            def print_sigmav(proc_list, fileout):
                ''' writes the line proc_name = sigmav, proc is in PDG format. '''
                for proc in proc_list:
                    #proc = [proc_names for proc_names, proc_pdg in self.processes_names_map.iteritems() if proc == proc_pdg][0] # this allows to convert back from PDG
                    proc_th, proc_ul = self.last_results['taacsID#' + proc] , self.last_results['lim_taacsID#' + proc]
                    if not dwarfs_enabled and not self.is_spectral_finalstate(self.str_processes[proc]):
                        fileout.write(form_s(proc)+'= '+form_n(proc_th)+' # cm^3/s; dwarf analysis disabled\n')
                        continue
                    fileout.write(form_s(proc) + '= '+ form_s('['+ form_n(proc_th)+',' + form_n(proc_ul)+']') + '\n')

            detailled_keys = [key for key in self.last_results.keys() if key.startswith('taacsID#')]

            cont_procs = collect_processes(detailled_keys, filter_ = lambda process: not self.is_spectral_finalstate(self.str_processes[process.replace("taacsID#","")]))
            if cont_procs:
                out.write('\n# <sigma v>[cm^3 s^-1] of continuum spectrum final states'+
                          (' and Fermi dSph limits (if available, else -1)\n' if dwarfs_enabled else
                           '; dwarf analysis disabled, no limits evaluated\n'))
                print_sigmav(cont_procs, out)
            line_procs = collect_processes(detailled_keys, filter_ = lambda process: self.is_spectral_finalstate(self.str_processes[process.replace("taacsID#","")]))
            if line_procs:
                out.write('\n# <sigma v>[cm^3 s^-1] of line spectrum final states and %s single-channel line limits (if available, else -1)' % ', '.join([name.replace('_', ' ') for name in self.line_experiments.iternames()]) + '\n')
                print_sigmav(line_procs, out)

            if indirect and not dwarfs_enabled:
                out.write('\n# Dwarf analysis disabled; no dwarf likelihood or bound evaluated\n')
                out.write('Total_xsec = %.10e # cm^3/s\nTotalSM_xsec = %.10e # cm^3/s\n' %
                          (self.last_results['taacsID'], self.last_results['tot_SM_xsec']))
            if indirect == 'sigmav' and dwarfs_enabled:
                out.write('\n# Fermi dSph channel table details in Fermi_dSph_limits.json\n')
                out.write('Total_xsec = %.10e # cm^3/s\n' % self.last_results['taacsID'])
            if indirect in ('flux_source', 'flux_earth', True) and dwarfs_enabled:
                tot_th, tot_ul, tot_sm = (self.last_results[key] for key in
                                          ('taacsID', 'Fermi_sigmav', 'tot_SM_xsec'))
                pvalue_th, likelihood_th = (self.last_results[key] for key in ('pvalue_th', 'like_th'))
                pvalue_nonth, likelihood_nonth = (self.last_results[key] for key in ('pvalue_nonth', 'like_nonth'))
                out.write('\n# Global Fermi dSph Limit computed with ' + method + ' spectra\n')
                if self.last_results.get('Fermi_n_dwarfs', -1) > 0:
                    out.write('Fermi_n_dwarfs = %d\nFermi_dwarf_selection = %s\n' %
                              (self.last_results['Fermi_n_dwarfs'], self.last_results['Fermi_dwarf_selection']))
                if self.last_results.get('Fermi_omitted_sigmav', 0.) > 0 and self.mode['indirect'] != 'sigmav':
                    used = self.last_results.get('Fermi_model_sigmav', tot_sm)
                    out.write(form_s('Fermi_supported_xsec')+'= '+form_s('['+form_n(used)+','+form_n(tot_ul)+']')+'\n')
                    out.write('Fermi_model_sigmav = %.10e # supported contributions, cm^3/s\n' % used)
                elif sigmav_meth != 'inclusive':
                                                                           
                    out.write(form_s('Total_xsec')+ '= '+ form_s('['+ form_n(tot_th)+ ',' + form_n(tot_ul) +']') + '\n')
                else:
                    out.write(form_s('TotalSM_xsec')+ '= '+ form_s('['+ form_n(tot_sm)+ ',' + form_n(tot_ul) +']') + '\n')
                out.write( form_s('Fermi_Likelihood')+ '= '+ form_s(form_n(likelihood_nonth))  +'\n' )
                out.write( form_s('Fermi_pvalue'    )+ '= '+ form_s(form_n(pvalue_nonth    ))  +'\n')

                if self.last_results['xsi'] < 1:
                    out.write( form_s('Fermi_Likelihood(Thermal)')+ '= '+ form_s(form_n(likelihood_th))  +'\n' )
                    out.write( form_s('Fermi_pvalue(Thermal)'    )+ '= '+ form_s(form_n(pvalue_th    ))  +'\n ')

            if indirect:
                self.save_pbar_summary(out)
            if indirect in ('flux_source', 'flux_earth', True):
                dbar_interface.save_summary(out, getattr(self, '_dbar_result', {}))
                if getattr(self, '_gce_result', {}).get('status') == 'disabled':
                    out.write('\n# GCE analysis disabled; no fit evaluated\nGCE_status = disabled\n')
                else:
                    gce_interface.summary(out,getattr(self,'_gce_result',{}))
                earth = getattr(self, '_cr_earth_summary', None)
                if earth:
                    out.write('\n# Charged fluxes at Earth (IS and TOA)\n')
                    for species in cr_earth.ACTIVE:
                        row = earth.get(species)
                        if row:
                            out.write('%s_flux_earth = %s\n' % (species, row.get('file', row['status'])))
                    out.write('# Flux inputs, units and settings: %s\n' % cr_earth.DIAGNOSTICS)

            # line limits
            if spectral:
                out.write('\n# Gamma-line spectrum and line limits\n')
                out.write('# Peak energies in GeV. A limit of -1 indicates an unavailable peak constraint.\n')
                # out.write('\n' + form_s("Density_profile") + '= %s\n' % self.last_results["density_profile"].get_name())
                # for k, v in self.last_results["density_profile"].get_parameters_items(): # print astrophysical parameters
                #     out.write(form_s(k.replace('profile_', '')) + '= ' + form_n(v) + '\n')
                for line_exp in self.line_experiments:
                    str_part = "line_%s_" % line_exp.get_name()
                    out.write('# %s (ArXiv:%s)\n' % (line_exp.get_name().replace('_', ' '), line_exp.arxiv_number))
                    out.write(form_s("ROI") + '= %1.1f\n' % self.last_results[str_part + "roi"])
                    quantity = line_exp.peak_quantity
                    if line_exp.roi_description:
                        out.write('# %s\n' % line_exp.roi_description)
                        out.write('# Local density %.4g GeV/cm^3. Equivalent two-photon <sigma v> [%s].\n' %
                                  (line_exp.rho_sun, line_exp.peak_units))
                    else:
                        out.write('# Flux [%s], J-factor [GeV^2 cm^-5].\n' % line_exp.peak_units)
                        out.write(form_s("J-factor") + '= ' + form_n(self.last_results[str_part + "Jfactor"]) + '\n')
                    str_part_peak = str_part + 'peak'
                    energy_peaks = collections.OrderedDict(sorted([(k, v) for k, v in (self.last_results).items() if str_part_peak in k and '_states' not in k and '_error' not in k and v != -1], key = lambda item: item[1])) # key = "line_<exp_name>_peak_<num>", value = energy peak
                    if len(energy_peaks) == 0:
                        # this happens when all the peaks are -1, so either if peaks are out of detection range or halo velocity is not compatible with galactic center
                        # if velocity is in the range, print out that peaks are not in the detection range, otherwise print out all -1
                        if (getattr(self, '_mw_shm_rule', None) is not None or
                            self.vave_indirect_line_range[0] < self.maddm_card['vave_indirect_line'] < self.vave_indirect_line_range[1]):
                            out.write('# No peaks found: out of detection range.\n')
                            continue
                        else: # recompute energy_peaks without assuming values != -1
                            energy_peaks = collections.OrderedDict(sorted([(k, v) for k, v in (self.last_results).items() if str_part_peak in k and '_states' not in k and '_error' not in k], key = lambda item: item[1])) # key = "line_<exp_name>_peak_<num>", value = energy peak
                    peaks_string  = ''
                    fluxes_string = ''
                    like_string = ''
                    for k, peak in (energy_peaks).items():
                        num        = int(k.split('_')[-1])
                        error_code = self.last_results[str_part + "peak_%d_error"  % num]
                        error_str  = "# error: %s" % error_code if error_code != 0 else ''
                        flux       = self.last_results[str_part + quantity + "_%d" % num]
                        flux_UL    = self.last_results[str_part + quantity + "_UL_%d" % num]
                        peaks_string  += form_s("peak_%d(%s)" % (num, self.last_results[k + "_states"])) + '= ' + form_n(peak) + ' \t ' + error_str + '\n'
                        fluxes_string += form_s(quantity + "_%d" % num) + '= [' + form_n(flux) + ',' + form_n(flux_UL) + ']\n'
                        energy_key = "limit_energy_%d" % num
                        if str_part + energy_key in self.last_results:
                            fluxes_string += form_s(energy_key) + '= ' + form_n(self.last_results[str_part + energy_key]) + '\n'
                        try:
                            like       = self.last_results[str_part + "like_%d"        % num]
                            pvalue     = self.last_results[str_part + "pvalue_%d"      % num]
                            like_string   += form_s("-2*log(Likelihood)_%d" % num) + '= '+ form_n(like) + '\n' + form_s("p-value_%d" % num) + '= '+ form_n(pvalue) + '\n'
                        except KeyError:
                            continue
                    out.write(peaks_string)
                    out.write(fluxes_string)
                    out.write(like_string)


        out.close()

    def det_message_screen(self,n1,n2):
        if n2 <= 0 :                 return '%s NO LIMIT %s' % (bcolors.GRAY, bcolors.ENDC)
        elif   n1 > n2 and n2 > 0 : return '%s EXCLUDED %s' % (bcolors.FAIL, bcolors.ENDC)
        elif   n2 >= n1           : return '%s ALLOWED %s'  % (bcolors.OKGREEN, bcolors.ENDC)
        elif   n1 <= 0            : return 'No Theory Prediction'

    def det_message(self,n1,n2):
        if n2 < 0 :                 return 'NO LIMIT'
        elif   n1 > n2 and n2 > 0 : return 'EXCLUDED'
        elif   n2 >= n1           : return 'ALLOWED'
        elif   n1 <= 0            : return 'No Theory Prediction'        
    
    def form_s(self,stringa):
        formatted = '{0:20}'.format(stringa)
        return  formatted
    def form_n(self,num):
        formatted = '{0:8.2e}'.format(num)
        return formatted
    
    def ask_run_configuration(self, mode=None, force=False):
        """ask the question about card edition / Run mode """
        process_data = self.proc_characteristics
        scan_parameters.normalize_card_file(pjoin(self.dir_path, 'Cards', 'param_card.dat'),
                                             pjoin(self.dir_path, 'Cards', 'ident_card.dat'))
        if not hasattr(self, 'mode') or not force:
            self.mode, cmd_quest = self.ask('', '0', mode=mode, 
                        data=self.proc_characteristics,
                        ask_class=MadDMSelector, timeout=60, path_msg=' ',
                        return_instance=True, force=force)
            # automatically switch to keep_wgt option
            #edit the maddm_card to be consistent with self.mode
            cmd_quest.get_cardcmd()
            # write Cards/.lastmode to recover 
            cmd_quest.write_switch()
    
            self.maddm_card = cmd_quest.maddm
            for key, value in self.mode.items():
                if value == 'ON' or value is True:
                    self.mode[key] = True
    
                elif value == 'OFF':
                    self.mode[key] = False
            # create the inc file for maddm
            logger.debug('2to2 in ask_run_configuration: %s' % self._two2twoLO)

        self.auto_width = set() #ensure to reset auto_width! at the 
        self.check_param_card(pjoin(self.dir_path, 'Cards', 'param_card.dat'))
        self.param_card = check_param_card.ParamCard(pjoin(self.dir_path, 'Cards', 'param_card.dat'))
        
        # if 'forbid_fast' is True, then we can't use 'inclusive' --> switch to 'reshuffling'
        # if self.proc_characteristics['forbid_fast'] and self.maddm_card['sigmav_method'] in ['inclusive']:
        #     logger.error("Can't use '%s' method, because it is forbidden in this case. Switched automatically to 'reshuffling'." % self.maddm_card['sigmav_method'])
        #     cmd_quest.setDM('sigmav_method','reshuffling',loglevel=30)

        def check_mode_and_dirs(mode, one_dir_exists):
            ''' check:
                if MODE 'OFF': OK
                if MODE 'ON' : check if at least one dirs for that MODE exists: if so: OK, if not: PROBLEM!
                we need to check each mode with this method and see if both independently are OK.
                Indeed: if 2to2lo is not set by sigmav_method being inclusive, then we need to be sure the
                user has not used the option during generation, while then setting a different sigmav_method from inclusive
                So the condition is that if the MODE is OFF then no problem at all, but if it's ON, we need to check
                that there is at least one directory for that MODE (tree or LI doesn't care), otherwise that would
                mean they have not been created as a consequence for the choice of the user.
                mode and one_dir_exists are both bool.
            '''
            if not mode:
                return True
            elif one_dir_exists:
                return True
            else:
                return False

        # set self._two2twoLO if we need to use inclusive method
        if self.maddm_card['sigmav_method'] in ['inclusive']:
            self._two2twoLO = True
        # if the 'if' above is not executed then we have that sigmav_method can be either 'reshuffling' or 'madevent'
        # so we should check if there is at least one directory for 'cont' or 'line' if respectively the modes 'indirect' or 'spectral' are ON
        # in this case we can go ahead (see the __doc__ of the function above), otherwise we can't use Madevent
        elif check_mode_and_dirs(self.mode['indirect'], any(exist for dir_, exist in self.indirect_directories.items() if 'cont' in dir_)) and\
             check_mode_and_dirs(self.mode['spectral'], any(exist for dir_, exist in self.indirect_directories.items() if 'line' in dir_)):
             self._two2twoLO = False
        else:
            misc.sprint(os.listdir(self.dir_path))
            raise Exception('Madevent output for indirect detection not available')
        
        logger.debug('2to2: %s' % self._two2twoLO)

        #set fortran switch and write include file
        if not self.in_scan_mode:
            # create the inc file for maddm
            self.maddm_card.set('do_relic_density', self.mode['relic'], user=False)
            self.maddm_card.set('do_direct_detection', True if self.mode['direct_nucleon'] else False, user=False)
            self.maddm_card.set('do_direct_electron', True if self.mode['direct_electron'] else False, user=False)
            self.maddm_card.set('do_indirect_detection', True if self.mode['indirect'] else False, user=False)
            self.maddm_card.set('do_indirect_spectral', self.mode['spectral'], user=False)
            self.maddm_card.set('do_flux', True if (self.mode['indirect'] and self.mode['indirect'] != 'sigmav') else False, user=False)
            self.maddm_card.set('only2to2lo', self._two2twoLO, user=False)
            #self.maddm_card.set('do_indirect_spectral', self.mode['spectral'], user=False)
            #self.maddm_card.set('run_multinest', self.mode['run_multinest'], user=False)

        if not self.in_scan_mode and not self.mode['nestscan']:
            logger.info("Start computing %s" % ','.join([name for name, value in self.mode.items() if value]))
        return self.mode

    def compile(self):
        """compile the code"""

        #logger.info(self.mode)

        if self.in_scan_mode:
            return
        # Interactive shortcuts and repeated launches must agree with the
        # switches compiled into the Fortran main program.
        self._two2twoLO = self.maddm_card['sigmav_method'] == 'inclusive'
        self.maddm_card.set('do_indirect_detection', bool(self.mode['indirect']), user=False)
        self.maddm_card.set('do_indirect_spectral', bool(self.mode['spectral']), user=False)
        self.maddm_card.set('only2to2lo', self._two2twoLO, user=False)
        if not os.path.isfile(pjoin(self.dir_path, 'include', 'maddm_mw_rates.inc')):
            raise self.InvalidCmd(
                'This process directory lacks include/maddm_mw_rates.inc: %s. '
                'Restart MadDM from %s and run output with a new directory name. '
                'Copy your existing Cards/*.dat files before launching the new output.'
                % (self.dir_path, MDMDIR))
        self.maddm_card.write_include_file(pjoin(self.dir_path, 'include'),
                                          mw_rates_required=self.mode['indirect'] == 'flux_earth')
        pbar_interface.check_generated_switches(
            self.dir_path, self.mode['indirect'], self.mode['spectral'], self._two2twoLO)
        # Remove old executables so a failed build cannot be mistaken for a new one.
        for name in ('maddm.x', os.path.join('src', 'maddm.x')):
            try:
                os.remove(pjoin(self.dir_path, name))
            except FileNotFoundError:
                pass
        misc.compile(['all'], cwd=self.dir_path)
        if not os.path.isfile(pjoin(self.dir_path, 'maddm.x')):
            raise RuntimeError('Compilation did not produce maddm.x')
        logger.info("compilation done")

    ############################################################################
    def do_open(self, line):
        """Open a text file/ eps file / html file"""

        args = self.split_arg(line)
        # Check Argument validity and modify argument to be the real path
        self.check_open(args)
        file_path = args[0]

        misc.open_file(file_path)
    
    ############################################################################
    def check_open(self, args):
        """ check the validity of the line """

        if len(args) != 1:
            self.help_open()
            raise self.InvalidCmd('OPEN command requires exactly one argument')

        if args[0].startswith('./'):
            if not os.path.isfile(args[0]):
                raise self.InvalidCmd('%s: not such file' % args[0])
            return True

        # if special : create the path.
        if not self.dir_path:
            if not os.path.isfile(args[0]):
                self.help_open()
                raise self.InvalidCmd('No MadEvent path defined. Unable to associate this name to a file')
            else:
                return True

        path = self.dir_path
        if os.path.isfile(os.path.join(path,args[0])):
            args[0] = os.path.join(path,args[0])
        elif os.path.isfile(os.path.join(path,'Cards',args[0])):
            args[0] = os.path.join(path,'Cards',args[0])
        # special for card with _default define: copy the default and open it
        elif '_card.dat' in args[0]:
            name = args[0].replace('_card.dat','_card_default.dat')
            if os.path.isfile(os.path.join(path,'Cards', name)):
                files.cp(os.path.join(path,'Cards', name), os.path.join(path,'Cards', args[0]))
                args[0] = os.path.join(path,'Cards', args[0])
            else:
                raise self.InvalidCmd('No default path for this file')
        elif os.path.isfile(os.path.join(path, '%s_card.dat' % args[0])):
            args[0] = os.path.join(path, '%s_card.dat' % args[0])
        elif os.path.isfile(os.path.join(path, 'Cards' ,'%s_card.dat' % args[0])):
            args[0] = os.path.join(path, 'Cards', '%s_card.dat' % args[0])
        elif not os.path.isfile(args[0]):
            raise self.InvalidCmd('No default path for this file')

class Indirect_PY8Card(banner_mod.PY8Card):
    def __init__(self, *args, **kwargs):
        self.mode_vincia = kwargs.pop("mode_vincia", False)
        super(Indirect_PY8Card, self).__init__(*args, **kwargs)
    
    def default_setup(self):
        """ Sets up the list of available PY8 parameters."""
        
        self.add_param("Main:timesAllowErrors", 10, hidden=True, comment="allow a few failures before quitting")
        self.add_param("Main:NumberOfEvents", -1,  comment="number of events to go trough")
        self.add_param("Main:mDM", 1000.0, hidden=True, comment=" mass of the Dark matter")
        self.add_param("Main:outdir" , './', hidden=True, comment="specify output dir") 
        self.add_param("Main:nbins" , 180, comment="number of bins unsed for the spetra") 
        # Init
        self.add_param("Init:showChangedSettings", True, hidden=True, comment="list changed settingspython")
        self.add_param("Init:showChangedParticleData", True, hidden=True, comment="print changed particle and decay data")
        # Next
        self.add_param("Next:numberCount", 1000, hidden=True, comment="print message every n events")
        self.add_param("Next:numberShowInfo", 1, hidden=True, comment="print event information n times")
        self.add_param("Next:numberShowProcess", 1, hidden=True, comment="print process record n times")
        self.add_param("Next:numberShowEvent", 1, hidden=True, comment="print event record n times")
        #Beam
        self.add_param("Beams:frameType", 4, hidden=True,comment='Tell Pythia8 that an LHEF input is used.')
        self.add_param("Beams:LHEF", "unweighted_events.lhe.gz", hidden=True)
        self.add_param("PDF:lepton", False, hidden=True, comment="radiation from initial particles")
        # Parton level
        self.add_param("PartonLevel:MPI", False, hidden=True, comment="multiparton interactions")
        self.add_param("PartonLevel:ISR", False, hidden=True, comment="initial-state radiation")
        self.add_param("PartonLevel:FSR", True, hidden=True, comment="final-state radiation")
        # Weakshower <- allow the user to switch this ON
        self.add_param("PartonShowers:model", 1)
        self.add_param("TimeShower:weakShower", False, comment="Run weak-shower for FSR")
        self.add_param("TimeShower:weakShowerMode", 0, comment="Determine which branchings are allowed (0 -> W and Z)")
        self.add_param("TimeShower:pTminWeak", 0.1)
        self.add_param("WeakShower:vetoWeakJets", True)
        self.add_param("WeakShower:singleEmission", False)
        self.add_param("WeakShower:enhancement",1.0,comment="enhanced weak shower rate")
        # decay all particles
        self.add_param("13:mayDecay", True, hidden=True, comment="decays muons")
        self.add_param("211:mayDecay", True, hidden=True, comment="decays pions")
        self.add_param("321:mayDecay", True, hidden=True, comment="decays Kaons")
        self.add_param("130:mayDecay", True, hidden=True, comment="decays K_LO")
        self.add_param("310:mayDecay", True, hidden=True, comment="decays K_SO")
        self.add_param("2112:mayDecay", True, hidden=True, comment="decays neutron")
        # disabling some events checks for bug below 100 GeV
        self.add_param("Check:event", False, hidden=True, comment="avoid pythia crushing")
        self.add_param("Check:beams", False, hidden=True, comment="avoid pythia crushing")
        # Tuning for the following parameters taken from Tab 2 of https://arxiv.org/pdf/2303.11363.pdf
        self.add_param("StringZ:deriveBLund", True)
        self.add_param("StringZ:aLund", 0.601)
        self.add_param("StringZ:bLund", 0.897)
        self.add_param("StringZ:avgZLund", 0.540)
        self.add_param("StringPT:Sigma", 0.307)
        self.add_param("StringZ:aExtraDiquark", 1.671)
        # Coalescence parameters
        self.add_param("Main:methodDbar", 4.0)
        self.add_param("Main:p_coalescence", 0.196)
        self.add_param("Main:d_coalescence", 1.750)
        self.add_param("Main:sigma_coalescence", 3.0)
        # Vincia?
        if self.mode_vincia:
            self.add_param("Vincia:ewMode", 3, comment="Vincia EW mode")
        # self.add_param("PartonShowers:model", 2)
        # self.add_param("Vincia:ewMode", 3, comment="Vincia EW mode")
        # self.add_param("StringZ:deriveBLund", False)
        # self.add_param("StringZ:aLund", 0.337409)
        # self.add_param("StringZ:bLund", 0.784682)
        # self.add_param("StringZ:avgZLund", 0.55)
        # self.add_param("StringPT:Sigma", 0.296569)
        # self.add_param("StringZ:aExtraDiquark", 1.246986)

class MadDMSelector(cmd.ControlSwitch, common_run.AskforEditCard):
    """ 
       self.switch is a dict of type string values
    """

    to_control= [('relic', 'Compute the Relic Density'),
                 ('direct_nucleon', 'Compute direct detection - nucleon recoil'),
                 ('direct_electron', 'Compute direct detection - electron recoil'),
                 ('indirect', 'Compute indirect detection/flux (cont spectrum)'),
                 ('spectral', 'Compute indirect detection in aX (line spectrum)'),
                 ('nestscan', 'Run Multinest scan'),
                ]
    to_init_card = ['param', 'maddm', 'pythia8']
    PY8Card_class = Indirect_PY8Card
    _generated_switches = {
        'relic': ('has_relic_density', 'relic_density'),
        'indirect': ('has_indirect_detection', 'indirect_detection'),
        'spectral': ('has_indirect_spectral', 'indirect_spectral_features'),
    }

    def _unavailable_switch(self, key):
        """Distinguish missing output processes from a missing dependency."""
        if key == 'direct_electron' and self.availmode['has_direct_electron'] and not self._rapidd_ready:
            return ('Requires RAPIDD', 'run `install RAPIDD` at the main MadDM prompt.')
        if key in self._generated_switches:
            flag, process = self._generated_switches[key]
            if not self.availmode[flag]:
                return ('No processes generated',
                        'this output lacks the required processes. From the main MadDM prompt, '
                        'run `add %s`, then `output` to a new directory and launch it.' % process)
            if key in ('indirect', 'spectral') and not HAS_NUMPY:
                return ('NumPy not available', 'NumPy is required in the Python environment running MadDM.')
            if key == 'spectral' and not HAS_SCIPY:
                return ('SciPy not available', 'SciPy is required in the Python environment running MadDM.')
        return None

    def _print_generated_options(self, key):
        unavailable = self._unavailable_switch(key)
        return unavailable[0] if unavailable else self.print_options(key, keep_default=True)

    def set_switch(self, key, value, user=True):
        unavailable = self._unavailable_switch(key)
        if unavailable and str(value).strip().lower() != 'off':
            logger.warning('%s is unavailable: %s', key, unavailable[1])
            return
        return super(MadDMSelector, self).set_switch(key, value, user=user)
    
    integer_bias = len(to_control) + 1 # integer corresponding to the first entry in self.cards
    
    ####################################################################
    # everything related to relic option
    ####################################################################    
    def set_default_relic(self):
        """set the default value for relic=
           if relic has been generated when calling indirect detection, then it is set as 'OFF' by default.
           the 'Not Avail.' case happens when relic has not been generated neither explicitly nor through indirect detection
        """
        
        if not self.availmode['has_relic_density']:
            self.switch['relic'] = 'Not Avail.'
        else:
            self.switch['relic'] = 'OFF' if self.availmode['relic_density_off'] else 'ON'

    def print_options_relic(self):
        return self._print_generated_options('relic')


    def get_allowed_relic(self):
        """Specify which parameter are allowed for relic="""
        
        
        if hasattr(self, 'allowed_relic'):
            return getattr(self, 'allowed_relic')
        
        if self.availmode['has_relic_density']:
            self.allowed_relic = ['ON', 'OFF']
        else:
            self.allowed_relic = []
        
        return self.allowed_relic

    ####################################################################
    # everything related to direct_nucleon option
    ####################################################################
    def set_default_direct_nucleon(self):
        """set the default value for direct_nucleon="""

        if self.availmode['has_direct_detection']:
            self.switch['direct_nucleon'] = 'ON'

        else:
            self.switch['direct_nucleon'] = 'Not Avail.'

    def get_allowed_direct_nucleon(self):
        """Specify which parameter are allowed for direct_nucleon="""


        if hasattr(self, 'allowed_direct_nucleon'):
            return getattr(self, 'allowed_direct_nucleon')

        if self.availmode['has_direct_detection']:

            self.allowed_direct_nucleon =  ['ON','OFF']
            return self.allowed_direct_nucleon
        else:
            return []

    def check_value_direct_nucleon(self, value):
        """ allow direct_nucleon=ON in top of standard mode """

        if value in self.get_allowed('direct_nucleon'):
            return True

        value =value.lower()
        if value in ['on'] and self.availmode['has_direct_detection' ]:
            return 'ON'

    def get_cardcmd_direct_nucleon(self, value):
        """return the command to set the maddm_card consistent with the switch"""
        
        cmd =[]

        if value in ['ON', 'direct']:
            cmd.append('set do_direct_detection True')
        else:
            cmd.append('set do_direct_detection False')

        return cmd

    ####################################################################
    # everything related to direct_electron option
    ####################################################################    
    def set_default_direct_electron(self):
        self.switch['direct_electron'] = 'ON' if self.get_allowed_direct_electron() else 'Not Avail.'

    def get_allowed_direct_electron(self):
        if self.availmode['has_direct_electron'] and self._rapidd_ready:
            return ['ON', 'OFF']
        return []

    def print_options_direct_electron(self):
        return self._print_generated_options('direct_electron')

    ####################################################################
    # everything related to indirect option
    ####################################################################    
    
    
    def set_default_indirect(self):
        """set the default value for indirect="""
        
        if not HAS_NUMPY:
            self.switch['indirect'] = 'Not Avail. (numpy missing)'
        elif self.availmode['has_indirect_detection']:
            self.switch['indirect'] = 'sigmav'     
        else:
            self.switch['indirect'] = 'Not Avail.'

    def print_options_indirect(self):
        return self._print_generated_options('indirect')

    def get_allowed_indirect(self):
        """Specify which parameter are allowed for indirect="""
        
        
        if hasattr(self, 'allowed_indirect'):
            return getattr(self, 'allowed_indirect')

        if not HAS_NUMPY:
            self.allowed_indirect =  ['OFF']
        elif self.availmode['has_indirect_detection']:
            self.allowed_indirect =  ['OFF', 'sigmav', 'flux_source', 'flux_earth']
        else:
            self.allowed_indirect = []
        return self.allowed_indirect

    
    def check_value_indirect(self, value):
        """Resolve aliases only to modes supported by this output."""
        value = value.strip().lower()
        if value == 'off':
            return 'OFF'
        aliases = {'on': 'sigmav', 'earth': 'flux_earth', 'source': 'flux_source',
                   'py8': 'flux_source', 'py': 'flux_source', 'pythia': 'flux_source', 'pythia8': 'flux_source'}
        value = aliases.get(value, value)
        return value if value in self.get_allowed('indirect') else False

    ####################################################################
    # everything related to spectral option
    ####################################################################    
    def set_default_spectral(self):
        """set the default value for spectral="""
        
        if not HAS_NUMPY:
            self.switch['spectral'] = 'Not Avail. (numpy missing)'
        elif not HAS_SCIPY:
            self.switch['spectral'] = 'Not Avail. (scipy missing)'
        elif self.availmode['has_indirect_spectral']:
            self.switch['spectral'] = 'ON'     
        else:
            self.switch['spectral'] = 'Not Avail.'

    def print_options_spectral(self):
        return self._print_generated_options('spectral')

    def get_allowed_spectral(self):
        """Specify which parameter are allowed for spectral="""
        if hasattr(self, 'allowed_indirect_spectral'):
            return getattr(self, 'allowed_indirect_spectral')

        if not HAS_NUMPY or not HAS_SCIPY:
            self.allowed_indirect_spectral =  ['OFF']
        elif self.availmode['has_indirect_spectral']:
            self.allowed_indirect_spectral =  ['OFF', 'ON']
        else:
            self.allowed_indirect_spectral = []
        return self.allowed_indirect_spectral
                
    ####################################################################
    # everything related to multinest option
    ####################################################################    
    def set_default_nestscan(self):
        """set the default value for nestscan="""
        
        if aux.module_exists('pymultinest'):
            self.switch['nestscan'] = 'OFF'
        else:
            self.switch['nestscan'] = 'Not Avail.'

    def get_allowed_nestscan(self):
        """Specify which parameter are allowed for relic="""
        
        if hasattr(self, 'allowed_nestscan'):
            return getattr(self, 'allowed_nestscan')
        
        if aux.module_exists('pymultinest'):
            self.allowed_nestscan = ['ON', 'OFF']
        else:
            self.allowed_nestscan = []
        
        return self.allowed_nestscan

    
    def __init__(self, question, *args, **opts):

        self.me_dir = opts['mother_interface'].dir_path
        self.availmode = opts.pop('data', collections.defaultdict(bool))
        self._rapidd_ready = rapidd_library_ready()
        # call the initialisation of the ControlSwith part
        
        # if os.path.exists(pjoin(self.me_dir, 'Cards', '.lastrun')):
        #     self.default_switch = {}
        #     for line in  open(pjoin(self.me_dir, 'Cards', '.lastrun')):
        #         if not line: continue
        #         key, value = line.split()
        #         self.default_switch[key] = value
        

        cmd.ControlSwitch.__init__(self, self.to_control, opts['mother_interface'], *args, **opts)
        # initialise the various card to control
        question = ''
        
        param_card_path = pjoin(opts['mother_interface'].dir_path, 'Cards', 'param_card.dat')
        pythia8_card_path = pjoin(opts['mother_interface'].dir_path, 'Cards', 'pythia8_card.dat')

        cards = [param_card_path, 'maddm', 'multinest', pythia8_card_path]
        
        tmp_allow_arg = list(self.allow_arg)
        opts = dict(opts)
        opts['allow_arg'] = []
        
        common_run.AskforEditCard.__init__(self, question, cards,
                                            *args, **opts )

        self.allow_arg += tmp_allow_arg
        self.question = self.create_question()

               
    def write_switch(self, path=None):
        """store value of the switch for the default at next run"""
        
        if not path:
            path = pjoin(self.me_dir, 'Cards', '.lastrun')
        fsock = open(path,'w')
        for key, value in self.answer.items():
            fsock.write('%s %s\n' % (key,value))
        fsock.close()
           
           
    def detect_card_type(self, path):
        """detect card type -> add multinest"""
        
        output = super(MadDMSelector, self).detect_card_type(path)
        
        if output == 'unknown':
            text = open(path).read()
            if 'livepoints' in text: return 'multinest'
            if 'prefix' in text: return 'multinest'
            
        return output
     
    def init_maddm(self, path):
        """ initialize cards for the reading/writing of maddm"""
        
        self.maddm_def = MadDMCard(self.paths['maddm_default'], consistency=False)
        try:
            self.maddm = MadDMCard(self.paths['maddm'], consistency=False)
        except Exception as e:
            logger.error('Current maddm_card is not valid. We are going to use the default one.')
            logger.error('problem detected: %s' % e) 
            files.cp(self.paths['maddm_default'], self.paths['maddm'])
            self.maddm = MadDMCard(self.paths['maddm'])

        self.already_warned = set([])
        self.old_vave_indirect = self.maddm['vave_indirect']
        
        self.special_shortcut.update({'nevents': ([int],['Main:numberOfEvents %(0)s']),
                                      'fast':([],[lambda self: self.pass_to_fast_mode]),
                                      'precise':([],[lambda self: self.pass_to_precise_mode]),
                                      'limit':([],[lambda self: self.direct_mode_removed]),
                                      'limit_and_rates':([],[lambda self: self.direct_mode_removed])
                                      })
        self.special_shortcut_help.update({'nevents': 'number of events to generate for indirect detection if sigmav_method is madevent/reshuffling',
                                           'fast': 'modify the maddm_card to favor fast computation (but less precise) of the indirect mode',
                                           'precise': 'modify the maddm_card to favor accuracy over speed computation for the indirect mode',
                                           'limit': 'removed: the direct detection rates are always computed',
                                           'limit_and_rates': 'removed: the direct detection rates are always computed'
                                          }
                                          )
    
        self.maddm_set = list(set(list(self.maddm_def.keys()) + self.maddm_def.hidden_param))
        return list(self.maddm.keys()) 

    
    def direct_mode_removed(self):
        """the old shortcuts 'set limit' and 'set limit_and_rates' of the removed direct_mode"""
        logger.error("direct_mode was removed: the direct detection rates are always computed. "
                     "direct_nucleon_targets and direct_electron_targets select the spectra that are written.")

    def pass_to_fast_mode(self):
        """pass to fast mode according to the paper"""
        
        if self.availmode['forbid_fast']:
            logger.error("setting fast mode is only valid when loop-induced processes are not considered.")
            return
        indirect = self.answer['indirect']
        if indirect in ['OFF', None]:
            logger.error("setting fast mode is only valid when indirect mode is getting called.")
            return 
        self.do_set("sigmav_method inclusive")
        self.do_set("indirect_flux_source_method CosmiXs")
        
    def pass_to_precise_mode(self):
        """pass to precise mode according to the paper"""
        
        indirect = self.answer['indirect']
        spectral = self.answer['spectral']
        if indirect in ['OFF', None] and spectral in ['OFF', None]:
            logger.error("setting precise mode is only valid when indirect or spectral mode is getting called.")
            return 
        self.do_set("sigmav_method reshuffling")
        self.do_set("indirect_flux_source_method pythia8")
        self.do_set("Main:numberOfEvents 1000000")
        self.do_set("TimeShower:weakShower = on")

    # def toggle_vincia(self):
    #     """Toggle Vincia"""
    #     
    #     indirect = self.answer['indirect']
    #     if 'flux' not in indirect:
    #         logger.error("setting Vincia is only valid when computation of the spectra is activated")
    #         return
    #
    #     old_value = self.maddm['indirect_flux_source_method']
    #     if old_value == "pythia8":
    #         self.do_set("indirect_flux_source_method vincia")
    #         self.PY8Card_class = Indirect_VinciaCard
    #     else:
    #         self.do_set("indirect_flux_source_method pythia8")
    #         self.PY8Card_class = Indirect_PY8Card
    #     self.do_set("TimeShower:weakShower = on")
    #
    #     pythia8_card_path = pjoin(self.me_dir, 'Cards', 'pythia8_card.dat')
    #     default_card_path = pjoin(self.me_dir, 'Cards', self.maddm['indirect_flux_source_method'] + '_card_default.dat')
    #     shutil.copy(default_card_path, pythia8_card_path)
    #     logger.info("Set new pythia8_card.dat on " + self.maddm['indirect_flux_source_method'] + " template", "$MG:BOLD")

    def get_cardcmd(self):
        """ return the list of command that need to be run to have a consistent 
            set of cards with the switch value choosen """
        
        cmd = super(MadDMSelector,self).get_cardcmd()
        for c in cmd:
            self.exec_cmd(c)        

        return cmd 

    def create_question(self):
        """create the new question depending of the status"""
        
        # Technical note: 
        # Note that some special trigger happens for 
        #    8/9 trigger via self.trigger_9 and self.trigger_10
        #    If you change the numbering, please change the name of the 
        #    trigger function accordingly.
        
        question = cmd.ControlSwitch.create_question(self, help_text=False)
        question +="""\n%(start_green)s You can also edit the various input card%(stop)s:
 * Enter the name/number to open the editor
 * Enter a path to a file to replace the card
 * Enter %(start_bold)sset NAME value%(stop)s to change any parameter to the requested value
 /=============================================================================\\ 
 |  7. Edit the model parameters    [%(start_underline)sparam%(stop)s]                                    |  
 |  8. Edit the MadDM options       [%(start_underline)smaddm%(stop)s]                                    |
"""

        current_val  = self.answer # use that to be secure with conflict -> always propose card
        if current_val['nestscan'] == "ON" or self.switch["nestscan"] ==  "ON":
            question += """ |  9. Edit the Multinest options  [%(start_underline)smultinest%(stop)s]                                 |\n"""
    
        if current_val['indirect'].startswith('flux') or self.switch["indirect"].startswith('flux'):
            question += """ | 10. Edit the Showering Card for flux  [%(start_underline)sflux%(stop)s]                                |\n"""
        
        question+=""" \\=============================================================================/\n"""
        self.question =  question % {'start_green' : '\033[92m',
                         'stop':  '\033[0m',
                         'start_underline': '\033[4m',
                         'start_bold':'\033[1m', 
                        }
        return self.question
    
    def define_paths(self, **opt):
        
        super(MadDMSelector, self).define_paths(**opt)
        self.paths['maddm'] = pjoin(self.me_dir,'Cards','maddm_card.dat')
        self.paths['maddm_default'] = pjoin(self.me_dir,'Cards','maddm_card_default.dat')
        self.paths['multinest'] = pjoin(self.me_dir,'Cards','multinest_card.dat')
        self.paths['multinest_default'] = pjoin(self.me_dir,'Cards','multinest_card_default.dat')
        self.paths['flux'] = pjoin(self.me_dir,'Cards','pythia8_card.dat')
        self.paths['flux_default'] = pjoin(self.me_dir,'Cards','pythia8_card_default.dat')
    

    def default(self, line):
        """Default action if line is not recognized"""
        key = line.strip().lower()
        if key.isdigit() and 1 <= int(key) <= len(self.to_control):
            key = self.to_control[int(key)-1][0]
        unavailable = self._unavailable_switch(key)
        if unavailable:
            logger.warning('%s is unavailable: %s', key, unavailable[1])
            self.value = 'reask'
            return
        try:
            return cmd.ControlSwitch.default(self, line, raise_error=True)
        except cmd.NotValidInput as error:
            return common_run.AskforEditCard.default(self, line)     
        
    def trigger_9(self, line):
        """ trigger function for default function:
            allows to modify the line/ trigger action.
            
            check that nestscan can be ON
               if it is, set it ON,
               otherwise, print a warning and set the line to reask the 
               question (return False)
        """
        
        #  1) do like the user type "multinest=ON"
        #  2) go to the line edition
        self.set_switch('nestscan', "ON", user=True) 
        if self.switch['nestscan'] == "ON":
            return '9 %s' % line
        # not valid nestscan - > reask question
        else:
            return 

    def trigger_10(self, line):
        """ trigger function for default function:
            allows to modify the line/ trigger action.
            
            check that indirect can be ON
               if it is, set it ON,
               otherwise, print a warning and set the line to reask the 
               question (return False)
        """
        
        #  1) do like the user type "indirect=flux_source" (if not in flux)
        #  2) forbid sigmav_method = inclusive
        #  3) forbid PPPC4DMID
        #  4) go to the line edition
        #1.
        if not self.switch['indirect'].startswith('flux_'):
            self.set_switch('indirect', "flux_source", user=True) 
            if not self.switch['indirect'] == 'flux_source':
                # not valid indirect - > reask question
                return 
            logger.warning('switching indirect mode to flux_source since sigmav does not support flux')
           
        #2. check that sigmav_method is not inclusive
        if self.maddm['sigmav_method'] == 'inclusive':
            self.setDM('sigmav_method', 'reshuffling',loglevel=30)
            
        #3. ensure pythia8 is on
        if self.maddm['indirect_flux_source_method'] != 'pythia8' and self.maddm['indirect_flux_source_method'] != 'vincia':
            self.setDM('indirect_flux_source_method', 'pythia8',loglevel=30)
        
        return '10 %s' % line
    
    trigger_flux = trigger_10
    
    def do_compute_widths(self, line):
        """normal fct but ensure that self.maddm_card is up-to-date"""
        
        try:
            self.mother_interface.maddm_card = self.maddm
        except Exception as error:
            logger.error("Invalid command: %s " % error)
            return
        return super(MadDMSelector, self).do_compute_widths(line)
            
    def do_help(self, line, conflict_raise=False, banner=True):
        """proxy for do_help"""
             
        if line:
            if banner:                      
                logger.info('*** HELP MESSAGE ***', '$MG:BOLD')
            card = common_run.AskforEditCard.do_help(self, line, conflict_raise=conflict_raise, banner=False)
        else:
            if banner:
                logger.info('*** HELP MESSAGE FOR CARD EDITION ***', '$MG:BOLD')
            card = common_run.AskforEditCard.do_help(self, line, conflict_raise=conflict_raise, banner=False)
            logger.info('*** HELP MESSAGE FOR CHANGING SWITCH ***', '$MG:BOLD')
            card = cmd.ControlSwitch.do_help(self, line, list_command=False)
            if banner:                      
                logger.info('*** END HELP ***', '$MG:BOLD')
            
            logger_tuto.info("""
This question allows you BOTH to define what you are going to run (via the value at the top).
But also to edit the content of the various file defining the  run/benchmark (bottom).

To bypass the computation of relic density you can do
> relic=OFF            

You can also edit the card referenced.
Note that you can 
   1) edit any parameter like this:
       > set mxd 10
       [use auto completion if you need to search a name]
   2) run a scan over parameter space
        > set mxd scan:[10, 20, 40]
        > set mxd scan:[10**i for i in range(5)]
   3) ask to compute the width automatically for a particle
        > set wy0 Auto  
        
When you are done with such edition, just press enter (or write 'done' or '0')          
""") 

            return
            
        args = self.split_arg(line)
        
        if not args:
            args =['']
        
        start = 0
        
        if args[start] in ['maddm', 'maddm_card']:
            card = 'maddm'
            start += 1
            
        #### MADDM CARD 
        if args[start] in [l.lower() for l in self.maddm.keys()] and card in ['', 'maddm']:
            if args[start] not in self.maddm_set:
                args[start] = [l for l in self.maddm_set if l.lower() == args[start]][0]

            if args[start] in self.conflict and not conflict_raise:
                conflict_raise = True
                logger.info('**   AMBIGUOUS NAME: %s **', args[start], '$MG:BOLD')
                if card == '':
                    logger.info('**   If not explicitely speficy this parameter  will modif the maddm_card file', '$MG:BOLD')

            self.maddm.do_help(args[start])
            
        ### CHECK if a help exist (only for those wihtout a do_xxx)
        if len(args) == 1:
            if not hasattr(self, 'do_%s' % args[0]) and hasattr(self, 'help_%s' % args[0]):
                getattr(self, 'help_%s' %args[0])()
            
        if banner:                      
            logger.info('*** END HELP ***', '$MG:BOLD')  
        return card    

    def help_spectral(self):
        logger.info("spectral flag can take two values: ON/OFF")
        logger.info("  It controls if you are going to compute the indirect detection into the final state(s) a X (X = a, h, z)")

    def help_indirect(self):
        
        logger.info("indirect flag can take three values: sigmav, flux_source, flux_earth")
        logger.info("   for each of those flag, we propose two mode of computation fast or precise")
        logger.info("   this can be setup (and tweak) within the maddm_card.") 
        logger.info("    A quick way to setup such mode is to type: 'set fast' or 'set precise'")
        logger.info()
        logger.info("  sigmav: ", "$MG:BOLD")
        logger.info("     computation of the velocity-weighted annihilation cross section at present time.")
        logger.info('     ')
        logger.info("  flux_source", "$MG:BOLD")
        logger.info("")
        logger.info("     computation of the energy spectra before any propagation.")
        logger.info("")
        logger.info("  flux_earth:", "$MG:BOLD")
        logger.info("     Propagates the antiproton and antideuteron spectra using Cards/propagation_card.dat.")
                
    def help_direct_nucleon(self):

        logger.info("direct_nucleon flag can take two values: ON/OFF")
        logger.info("  It controls if you are going to compute the DM-nucleon elastic spin-independent and spin-dependent")
        logger.info("  cross sections and the nuclear recoil for direct detection")
        self.help_direct_targets()

    help_direct = help_direct_nucleon
        
    def help_direct_electron(self):
        logger.info("direct_electron flag can take two values: ON/OFF")
        logger.info("  It controls if you are going to compute the electronic recoil for direct detection")
        self.help_direct_targets()

    def help_direct_targets(self):
        logger.info("  the recoil rates are always computed; the maddm_card parameters select the spectra written:")
        logger.info("    direct_nucleon_targets (%s): dRdE_nucleon.dat" % ', '.join(DD_NUCLEON_TARGETS))
        logger.info("    direct_electron_targets (%s): dRdE_electron.dat (si: dRdE_electron_Si.dat and"
                    % ', '.join(DD_ELECTRON_TARGETS))
        logger.info("      dRdQ_electron_Si.dat, rate per electron-hole pair); with xe also dRdne_electron_XENON10.dat")
        logger.info("      (rate per number of electrons), dRdS2_electron_XENON10.dat and dRdS2_electron_XENON1T.dat")
        
    def help_relic(self):
        logger.info("relic flag can take two values: ON/OFF")
        logger.info("  It controls if you are going to compute the relic density for the current benchmark")
      
    def do_update(self, line, timer=0):
        """syntax: update dependent: Change the mass/width of particles which are not free parameter for the model.
                    update missing:   add to the current param_card missing blocks/parameters.
           Bypass dependent mode but if request by the user
        """
         
        if timer == 0:
            return super(MadDMSelector, self).do_update(line)
        else: 
            args = self.split_arg(line)
            if args[0] == 'dependent':
                return
            else:
                return super(MadDMSelector, self).do_update(line)
         
    def update_to_full(self, line):
        """ trigger via update to_full LINE"""
        
        logger.info("update the maddm_card by including all the hidden parameter")
        self.maddm.full_template = True
        self.maddm.write(self.paths['maddm'], write_hidden=True)


    def postcmd(self, stop, line):
        """temporary to support 2.6.3"""
        
        stop = super(MadDMSelector, self).postcmd(stop, line)
        curr_version = misc.get_pkg_info()['version'] 
        if misc.get_older_version(curr_version, '2.6.4') != '2.6.4':
            common_run.AskforEditCard.postcmd(self, stop, line)
        return stop
    
    def check_card_consistency(self):
        
        super(MadDMSelector, self).check_card_consistency()

        #if there are any new jfactors, make sure to write them in
        #logger.debug('Updating the Jfactor file')
        #self.write_jfactors()

        # check if user uses old variable 'vave_indirect':
        # check if in user_set: warn the user and put it in self.maddm.already_warned set
        # however, it could happen the user uses the old name again: check if the new value is different from the older one,
        # if this is the case, then warn the user again.
        if ('vave_indirect' in self.maddm.user_set) and ('vave_indirect' not in self.already_warned) and (self.maddm['vave_indirect'] != self.old_vave_indirect):
            logger.warning("You are using an old parameter name 'vave_indirect'. Fall back to the updated name 'vave_indirect_cont'.")
            self.already_warned.add('vave_indirect')
            self.old_vave_indirect = self.maddm['vave_indirect']
            self.setDM('vave_indirect_cont', self.maddm.get('vave_indirect'), loglevel = 30)

        # If direct detection is ON ensure that quark mass are not zero
        if self.switch['direct_nucleon'] != 'OFF':
            to_change = []
            for i in range(1,7):
                if self.param_card.get_value('mass', i) == 0.:
                    to_change.append(i)
            if to_change:
                logger.warning('For direct detection the quark mass need to be different of zero. Automatically adding such masses (PDG 2014).')
                quark_masses = {1: 4.8e-3, 2: 2.3e-3,  3: 95e-3, 4: 1.275, 5: 4.18, 6: 173.21}
                for i in to_change:
                    self.do_set('param_card mass %s %s' % (i, quark_masses[i]))
                    
        def_key = [k.lhacode for k in self.param_card['mass']]
        for key in self.param_card_default['mass']:
            if key.lhacode not in def_key:
                to_add = check_param_card.Parameter(block='mass', lhacode=key.lhacode, value=1e10, comment='for DD')
                self.param_card['mass'].append(to_add)
                self.do_set('param_card mass %s %s' % (key.lhacode, 1e10))
                self.do_set('param_card decay %s %s' % (key.lhacode, 0))
                self.param_card.write(self.paths['param'])

        # check consistency of sigmav_method, on the basis of forbid_fast option
        if self.availmode['forbid_fast'] and self.maddm['sigmav_method'] == 'inclusive':
            logger.warning("setting 'sigmav_method' to 'inclusive' is only valid when loop-induced processes are not considered. Switched to 'reshuffling'.")
            self.setDM('sigmav_method','reshuffling',loglevel=30)

        # check whether the user selects PPPC4DMID
        if self.maddm['indirect_flux_source_method'].startswith("PPPC"):
            answer = ''
            while(answer.lower() not in ['y', 'n']):
                answer = input(bcolors.WARNING + "You selected " + self.maddm['indirect_flux_source_method'] + " as the method to compute indirect detection spectra.\nHowever, MadDM ships an improved version of the spectra, that can be selected with 'CosmiXs', do you want to use these? (Y/n) " + bcolors.ENDC).lower()
                if answer == "" or answer == "y":
                    logger.warning("Switching to 'CosmiXs'")
                    self.setDM('indirect_flux_source_method','CosmiXs',loglevel=30)
                    break
                if answer == "n":
                    logger.warning("Keep 'indirect_flux_source_method' to " + self.maddm['indirect_flux_source_method'])
                    break
        # check pythia card consistency
        card_parameters = {}
        if self.maddm['indirect_flux_source_method'] == 'pythia8':
            card_parameters = {
                "PartonShowers:model": 1,
                "StringZ:deriveBLund": True,
                "StringZ:aLund": 0.601,
                "StringZ:bLund": 0.897,
                "StringZ:avgZLund": 0.540,
                "StringPT:Sigma": 0.307,
                "StringZ:aExtraDiquark": 1.671
            }
        elif self.maddm['indirect_flux_source_method'] == 'vincia':
            #self.add_param("Vincia:ewMode", 3, comment="Vincia EW mode")
            card_parameters = {
                "PartonShowers:model": 2,
                "Vincia:ewMode": 3,
                "StringZ:deriveBLund": False,
                "StringZ:aLund": 0.337409,
                "StringZ:bLund": 0.784682,
                "StringZ:avgZLund": 0.55,
                "StringPT:Sigma": 0.296569,
                "StringZ:aExtraDiquark": 1.246986
            }
        for par, value in card_parameters.items():
            self.do_set('pythia8_card %s %s' % (par, value))
        
    def reload_card(self, path):
        """ensure that maddm object are kept in sync"""
        
        if path == self.paths.get('param'):
            scan_parameters.normalize_card_file(path, pjoin(os.path.dirname(path), 'ident_card.dat'))
        if path == self.paths['maddm']:
            try:
                self.maddm = MadDMCard(path) 
            except Exception as e:
                logger.error('Current maddm_card is not valid. We are going to use the default one.')
                logger.error('problem detected: %s' % e)
                logger.error('Please re-open the file and fix the problem.')
                logger.warning('using the \'set\' command without opening the file will discard all your manual change')
        else:
            return super(MadDMSelector,self).reload_card(path)
        
        
    def complete_set(self, text, line, begidx, endidx, formatting=True):
        """ Complete the set command"""
        possibilities = super(MadDMSelector,self).complete_set(text, line, begidx, endidx, formatting=False)
        args = self.split_arg(line[0:begidx])
        if len(args)>1 and args[1] == 'maddm_card':
            start = 2
        else:
            start = 1 
            if len(args) ==1:
                possibilities['category of parameter (optional)'] += \
                                self.list_completion(text, ['maddm_card'], line)
                
        if len(args)==start:
            correct = self.maddm_set + ['default']
            possibilities['maddm Card'] = self.list_completion(text, correct, line)   
        elif len(args)==start+1:
            allowed_for_run = []
            if args[-1].lower() in self.maddm.allowed_value:
                allowed_for_run = self.maddm.allowed_value[args[-1].lower()]
                if '*' in allowed_for_run: 
                    allowed_for_run.remove('*')
            elif isinstance(self.maddm[args[-1]], bool):
                allowed_for_run = ['True', 'False']
            opts = [str(i) for i in  allowed_for_run]
            possibilities['maddm Card'] = self.list_completion(text, opts)
        
        return self.deal_multiple_categories(possibilities, formatting)


    def do_set(self, line):
        """ edit the value of one parameter in the card"""
        
        path_setting = re.fullmatch(
            r'\s*(?:maddm_card\s+)?(pbar_secondary_file)(?=\s|=|$)\s*=?\s*(.*?)\s*',
            line, flags=re.IGNORECASE)
        if path_setting:
            key, value = path_setting[1].lower(), path_setting[2]
            if not value:
                raise self.InvalidCmd('Provide a value for ' + key)
            if value.lower() == 'default':
                value = self.maddm_def[key]
            self.setDM(key, value)
            self.maddm.write(self.paths['maddm'])
            return

        args = self.split_arg(line)
        # fix some formatting problem
        if '=' in args[-1]:
            arg1, arg2 = args.pop(-1).split('=')
            args += [arg1, arg2]
        if '=' in args:
            args.remove('=')
        args = [ a.lower() for a in args]
        
        if args[0] in ['maddm_card']:
            start = 1
            if args[1] == 'default':
                logging.info('replace %s by the default card' % args[0])
                self.maddm = MadDMCard(self.paths['maddm_default'])
        elif args[0] in [l.lower() for l in self.maddm_set] and args[0] not in self.conflict:
            start = 0

        #For setting the exp. constraints
        # set dd_si_limits <value> <width> / set dd_sd_limits <p|n> <value> <width>: hypothetical measured DM-nucleon
        # signal of the gaussian MultiNest likelihood. User-loaded limit tables (a file argument) were removed: the
        # limits rescaled to the model need the target, efficiency and reference model of each limit table.
        elif args[0] in ('dd_si_limits', 'dd_sd_limits'):
            usage = ('set dd_si_limits <observed value> <uncertainty>' if args[0] == 'dd_si_limits' else
                     'set dd_sd_limits <p or n> <observed value> <uncertainty>')
            values = args[1:] if args[0] == 'dd_si_limits' else args[2:]
            nucleon = None if args[0] == 'dd_si_limits' else (args[1] if len(args) > 1 else '')
            try:
                value, width = (secure_float_f77(values[0]), secure_float_f77(values[1])) if len(values) == 2 \
                    else (None, None)
            except Exception:
                value, width = None, None
            if value is None or nucleon not in (None, 'p', 'n'):
                if len(values) == 1:
                    logger.error('%s <file> was removed: user-loaded direct detection limit tables are no longer '
                                 'supported (the limits are rescaled to the model with the target, efficiency and '
                                 'reference model of each built-in limit table: LZ 2024, PICO-60, XENONnT (2025), '
                                 'XENONnT (2026), XLZD).' % args[0])
                logger.error('%s needs to be formatted as: %s (hypothetical measured signal of the gaussian '
                             'MultiNest likelihood)' % (args[0], usage))
                return
            if nucleon is None:
                self.limits._sigma_SI, self.limits._sigma_SI_width = value, width
            elif nucleon == 'p':
                self.limits._sigma_SDp, self.limits._sigma_SDp_width = value, width
            else:
                self.limits._sigma_SDn, self.limits._sigma_SDn_width = value, width
            return

        elif args[0] == 'relic_limits':
            logger.info('The info is interpreted as: <Oh^2>, CL width')
            self.limits._oh2_planck = secure_float_f77(args[1])
            self.limits._oh2_planck_width = secure_float_f77(args[2])

        elif args[0] == 'id_limits':
            if len(args)!= 4:
                logger.warning('You need to provide the following <ave. velocity> <ann. channel> <file path>')
                logger.warning('or  <ave. velocity> <ann. channel> <obs. cross section> <obs. uncertainty>')
                logger.warning('Annihilation channel can be (in pdg numbers): '+ str(self.limits._settable))
            logger.info('The file you use for indirect detection limits will be interpreted as:')
            logger.info('Column 1 - dark matter mass in GeV')
            logger.info('Column 2 - upper limit on the total annihilation cross section in cm^3/s at specified average velocity')

            if len(args) > 4:
                if args[2] in self.limits._settable:
                    self.limits._id_limit_vel[args[2]] = secure_float_f77(args[1])
                    self.limits._sigma_ID[args[2]] = secure_float_f77(args[3])
                    self.limits._sigma_ID_width[args[2]] = secure_float_f77(args[4])
                else:
                    logger.error('Final state not allowed for ID limits!')
            else:
                vel = secure_float_f77(args[1])
                channel = args[2]
                id_file = args[3]
                self.limits._id_limit_vel[channel] = vel
                self.limits._id_limit_file[channel] = id_file

                self.limits.load_constraints()
        elif args[0].lower() in self.switch:
            return self.default(line.strip())
        else:
            return super(MadDMSelector, self).do_set(line)

        if args[start+1] == 'default':
            default = self.maddm_def[args[start]]
            self.setDM(args[start], default)
        else:
            if args[start] in self.maddm.list_parameter or \
                   args[start] in self.maddm.dict_parameter:
                val = ' '.join(args[start+1:])
                val = val.split('#')[0]
                self.setDM(args[start], val)
            else:
                self.setDM(args[start], args[start+1:][0])
        # write the new file
        self.maddm.write(self.paths['maddm'])
        
    def setDM(self, name, value, loglevel=20):
        logger.log(loglevel,'modify parameter %s of the maddm_card.dat to %s' % (name, value), '$MG:BOLD')
        self.maddm.set(name, value, user=True)



class InvalidMaddmCard(banner_mod.InvalidRunCard):
    pass
             
class MadDMCard(banner_mod.RunCard):
    """MadDM card use the read/write of the runcard object"""
    
    filename = 'maddm_card'
    default_include_file = 'maddm_card.inc'
    initial_jfactors = {}
    initial_distances = {}
    full_template = False
    
    def __new__(cls, finput=None, **opt):
        """Bypass the standard RunCard one"""
        return super(banner_mod.RunCard, cls).__new__(cls, finput, **opt)

    def add_unknown_entry(self, name, value, *args, **opts):
        # Retired settings in old cards must not be registered or sent to Fortran.
        if name.strip().lower() in ('indirect_flux_earth_method', 'gce_rho_sun', 'pbar_rho_sun', 'halo_lmc_azimuth_deg', 'cr_pythia_response_dir'):
            return
        return super(MadDMCard, self).add_unknown_entry(name, value, *args, **opts)

    def fill_jfactors(self, filename=pjoin(MDMDIR,'Jfactors','jfactors.dat')):

        if MadDMCard.initial_jfactors:
            self['jfactors'] = dict(MadDMCard.initial_jfactors)
            self['distances'] = dict(MadDMCard.initial_distances)
            return
        try:
            infile = open(filename,'r')
            lines = infile.readlines()
            infile.close()
            temp = dict()
            temp2=dict()
            for line in lines:
                if line.startswith('#') or line.strip() == '':
                    continue
                spline = line.split()
                jfact = spline[0]
                dist = secure_float_f77(spline[1])
                val = secure_float_f77(spline[2].rstrip())
                temp[jfact] = val
                temp2[jfact]= dist
            self['jfactors'] = temp
            self['distances'] = temp2
            MadDMCard.initial_jfactors = dict(self['jfactors'])
            MadDMCard.initial_distances = dict(self['distances'])
            
        except OSError:
            logger.error('could not open Jfactor file %s ' % filename)
            return False

        #logger.info('Loaded the following Jfactors:')
        #logger.info('            Object      Distance [kpc]   Jfactor [GeV^2/cm^5]')
        #for jf, val in MadDMCard.initial_jfactors.iteritems():
        #    dist = self['distances'][jf]
        #    logger.info('%20s     %.2e           %.2e' %(jf, dist, val))

    def write_jfactors(self):

        if self['jfactors'] == MadDMCard.initial_jfactors:
            return
        if not madgraph.ReadWrite:
            return
        MadDMCard.initial_jfactors = dict(self['jfactors'])
        MadDMCard.initial_distances = dict(self['distances'])
        fsock = open(pjoin(MDMDIR,'Jfactors','jfactors.dat'),'w')
        for data, value in self['jfactors'].items():
            if data == '__type__':
                continue
            dist = self['distances'][data]
            fsock.write('%s %s %s\n' % (data, dist, value))
        fsock.close()
            

    def default_setup(self):
        """define the default value"""

        self.add_param('print_out', False, hidden=True, comment="status update" )
        self.add_param('print_sigmas', False, comment="print out the values of the annihilation cross section at x_f (s = 4m^2/(1-2/x_f))")
        
        self.add_param('relic_canonical', True)
        self.add_param('do_relic_density', True, system=True)
        self.add_param('do_direct_detection', False, system=True)
        self.add_param('do_direct_electron', False, system=True)
        self.add_param('do_flux', False, system=True, include=False)

        self.add_param('do_indirect_detection', False, system=True)
        self.add_param('do_indirect_spectral', False, system=True)
        self.add_param('only2to2lo', False, system=True)
        self.add_param('run_multinest', False, system=True, include=False)

        self.add_param('calc_taacs_ann_array', True)
        self.add_param('calc_taacs_dm2dm_array', True)
        self.add_param('calc_taacs_scattering_array', True)
        
        self.add_param('eps_ode', 0.01)
        self.add_param('xd_approx', False)
        self.add_param('running_as', True, comment='choose whether to run the strong coupling up to 2*m_chi energy scale', include=True)
        
        self.add_param('x_start', 50.0, hidden=True)
        self.add_param('x_end', 1000.0, hidden=True)
        self.add_param('dx_step', 1.0, hidden=True)
        
        self.add_param('ngrid_init', 50, hidden=True, comment="Initial number of points in the grid to integrate over (of dm velocity)")
        self.add_param('nres_points', 100, hidden=True, comment="Number of points to add for one width around each resonance peak. (the code will add points which exponentially increase in distance from the pole)")
        self.add_param('eps_wij', 0.01, hidden=True, comment="precision of the romberg integration for Wij (irrelevant if simpson's rule used)")
        self.add_param('iter_wij', 2, hidden=True, comment="minimum number of iterations in the romberg integration algorithm for both Wij (irrelevant if simpson's rule used)")
        
        # Direct Detection nucleon form factors (fPx - proton, fNx - neutron)
        #Scalar FF
        self.add_param('SPu', 0.0153, hidden=True, include=False)
        self.add_param('SPd',0.0191, hidden=True, include=False)
        self.add_param('SPs', 0.0447, hidden=True, include=False)
        self.add_param('SPg', 1 - 0.0153 - 0.0191 - 0.0447, hidden=True, include=False)
        self.add_param('SNu', 0.0110, hidden=True, include=False)
        self.add_param('SNd', 0.0273, hidden=True, include=False)
        self.add_param('SNs', 0.0447, hidden=True, include=False)
        self.add_param('SNg', 1 - 0.0110 - 0.0273 - 0.0447, hidden=True, include=False)
        # Vector FF
        self.add_param('VPu', 2.0, hidden=True, include=False)
        self.add_param('VPd', 1.0, hidden=True, include=False)
        self.add_param('VNu', 1.0, hidden=True, include=False)
        self.add_param('Vnd', 2.0, hidden=True, include=False)
        # Axial Vector FF
        self.add_param('AVPu',0.842, hidden=True, include=False)
        self.add_param('AVPd',-0.427, hidden=True, include=False)
        self.add_param('AVPs',-0.085, hidden=True, include=False)
        self.add_param('AVNu',-0.427, hidden=True, include=False)
        self.add_param('AVNd',0.842, hidden=True, include=False)
        self.add_param('AVNs',-0.085, hidden=True, include=False)
        # Sigma(mu,nu) FF
        self.add_param('SigPu',0.84, hidden=True, include=False)
        self.add_param('SigPd',-0.23, hidden=True, include=False)
        self.add_param('SigPs',-0.046, hidden=True, include=False)
        self.add_param('SigNu',-0.23, hidden=True, include=False)
        self.add_param('SigNd',0.84, hidden=True, include=False)
        self.add_param('SigNs',-0.046, hidden=True, include=False)
        # Galactic halo: local DM density and velocities, shared by the direct detection rates (RAPIDD)
        # and the Galactic indirect detection signals (rhoDM rescales the Milky Way fluxes as rhoDM^2).
        # Setting up the DM constants following Eur. Phys. J. C (2021) 81: 907.
        self.add_param('vMP', 238.0, include=False)
        self.add_param('vescape', 544.0, include=False)
        self.add_param('vEarth_mod', 29.8, include=False)
        self.add_param('vSun_r', 11.1, include=False)
        self.add_param('vSun_phi', 12.2, include=False)
        self.add_param('vSun_theta', 7.3, include=False)
        self.add_param('rhoDM', 0.3, include=False)
        # Annual modulation of the direct detection rates (RAPIDD, DM-nucleus and DM-electron):
        # the year (365.24 days) is divided in day_bins bins and the halo and the rates are computed
        # at the center of each bin, t_i = (i + 0.5) * 365.24/day_bins days since March 22.
        # The Earth velocity has modulus vEarth_mod and the direction of Eq. 11 of arXiv:2105.00599;
        # the annual-average rates use the fixed vector of March 9 (Eq. 12), independent of vEarth_mod.
        self.add_param('direct_modulation', False, include=False)
        self.add_param('day_bins', 12, include=False)

        # targets of the recoil spectra written (the rates are always computed) (one column per target in the same file; values checked in check_validity
        # against DD_NUCLEON_TARGETS, DD_ELECTRON_TARGETS: the unit tests exec default_setup alone)
        self.add_param('direct_nucleon_targets', ['xe'], typelist=str, include=False,
                       comment='targets of dRdE_nucleon.dat: one or more of xe, ge, ar, f')
        self.add_param('direct_electron_targets', ['xe'], typelist=str, include=False,
                       comment='targets of the DM-electron rates: one or more of xe, ar (dRdE_electron.dat), si (dRdE_electron_Si.dat, dRdQ_electron_Si.dat)')
        # nuclear structure of the DM-nucleus spectra saved in dRdE_nucleon.dat: chiral EFT
        # (SI: Hoferichter, Klos, Menendez, Schwenk 2019; SD: Hoferichter, Menendez, Schwenk 2020, with the two-body
        # currents) or the one-body NREFT responses (O_1, O_4). The ratios R of the DM-nucleon limits always use the
        # chiral EFT.
        self.add_param('dd_nuclear_responses', 'chiral_eft', allowed=['chiral_eft', 'nreft'], include=False,
                       comment='nuclear responses of dRdE_nucleon.dat: chiral_eft or nreft')

        # For electronic recoil
        self.add_param('direct_electron_mode', 'auto', allowed=['auto', 'always'], include=True)
        # projected XLZD limits shown with the direct_nucleon results (SI and SD, median 90% CL)
        self.add_param('xlzd_limits', 'off', allowed=['off', '200ty', '1000ty'], include=False,
                       comment='show the projected XLZD SI/SD limits for 200 or 1000 tonne-years after direct_nucleon')
        # above 10 GeV nuclear-recoil experiments are more sensitive than DM-electron searches
        self.add_param('direct_electron_dm_mass_max', 10., comment="Max value of DM mass allowed to make the electronic recoil computation in case direct_electron_mode is set to 'auto' (above it nuclear-recoil experiments are more sensitive)", include=True, hidden=True)

        # velocities for indirect detection
        self.add_param('vave_indirect_cont', 0.00002, include=True, fortran_name='vave_indirect')
        self.add_param('vave_indirect', -1.0, include=False, hidden=True)
        self.add_param('dwarf_limits', True, include=False,
                       comment='evaluate Fermi-LAT dwarf channel bounds and combined spectrum likelihood')
        self.add_param('pbar_limits', True, include=True, fortran_name='do_pbar_limits',
                       comment='evaluate the AMS-02 antiproton limit for the selected mode')
        self.add_param('vave_indirect_pbar', .00075, include=True,
                       comment='Legacy fixed-speed mode only (vave in units of c)')
        self.add_param('mw_velocity_model', 'halo', allowed=['halo', 'fixed'], include=False,
                       comment='Galactic annihilation: average over halo_velocity_profile or legacy fixed speed')
        self.add_param('halo_velocity_profile', 'SHM', allowed=cr_config.PROFILE_NAMES, include=False,
                       comment='Shared Galactic velocity law for RAPIDD recoils and annihilation')
        for name, default, comment in cr_config.PROFILE_INPUTS:
            self.add_param(name, default, include=False, comment=comment)
        self.add_param('mw_shm_npts', 16, include=False, comment='Number of Galactic relative-speed quadrature nodes')
        self.add_param('pbar_phi_min', 0., include=False)
        self.add_param('pbar_plot', True, include=False, comment='save AMS02_pbar_comparison.pdf after a flux fit')
        self.add_param('dbar_events', True, include=False, comment='AMS-02 and GAPS two-event sensitivity forecasts')
        self.add_param('dbar_phi', .7, include=False, comment='fixed GV potential when no pbar model-point fit is available')
        self.add_param('dbar_plot', True, include=False)
        self.add_param('gce_fit', True, include=False)
        self.add_param('gce_plot', True, include=False)
        self.add_param('gce_jbar', 120., include=False, comment='dimensionless ROI-averaged geometry, fixed reference')
        self.add_param('gce_rsun_kpc', 8.122, include=False)
        self.add_param('cr_halo_profile', 'NFW', include=False, allowed=['NFW','Einasto','Burkert'])
        self.add_param('cr_propagation_scheme', 'QUAINT', include=False, allowed=['QUAINT','BIG','SLIM','USER'])
        self.add_param('cr_propagation_set', 'MED', include=False, allowed=['MIN','MED','MAX'])
        self.add_param('pbar_secondary_file', 'auto', include=False, comment='optional override of the interstellar antiproton spectrum')
        self.add_param('pbar_phi_max', 2., include=False)
        self.add_param('pbar_pivot', 10., include=False, comment='IS secondary rigidity tilt pivot in GV')
        self.add_param('pbar_rigidity_min', 0., include=False)
        self.add_param('pbar_rigidity_max', -1., include=False, comment='negative uses all supplied points')
        self.add_param('pbar_table_convention', 'self_conjugate', include=False,
                       allowed=['self_conjugate', 'particle_antiparticle'],
                       comment='explicit native propagated-table source normalization assumption')
        self.add_param('vave_indirect_line', 0.00075, hidden = False, include = True)

        #indirect detection
        self.add_param('halo_profile', 'Draco', include=True, legacy=True)   ##### this naming doesn't make sense fix it!!!!!!!!

        self.add_param('jfactors', {'__type__':1.0}, include=False, hidden=True, system=True)
        self.add_param('distances', {'__type__':1.0}, include=False, hidden=True, system=True)
        self.add_param('npts_for_flux', 200, include=False, hidden=True) #number of points for the flux diff. distribution

        self.add_param('only_two_body_decays', True, include=False)
        #self.add_param('num_of_elements', 60)
        
        self.fill_jfactors()

        self.add_param('indirect_flux_source_method', 'pythia8', comment='choose between pythia8, vincia, PPPC4DMID and PPPC4DMID_ew', include=False,
                       allowed=['pythia8','vincia','PPPC4DMID','PPPC4DMID_ew','CosmiXs'])
        self.add_param('sigmav_method', 'reshuffling', comment='choose between inclusive, madevent, reshuffling', include=False,
                       allowed=['inclusive', 'madevent', 'reshuffling'])
        self.add_param('fermi_fast_dwarfs', 'top10', include=False, allowed=['top10', 'all'],
                       comment='Dwarfs in fast combined Fermi-LAT likelihood: top10 by nominal J or all')


        self.add_param('save_output', 'off', comment='off: summaries, JSON and MW velocities; spectra: full output except pbar, Dbar and GCE comparison PDFs; all: full output', include=False,
                       allowed=['spectra', 'all', 'off'])

        # line analysis parameters
        self.add_param('profile', 'einasto', comment='halo density profile for gamma-line searches, choose between gnfw, einasto, nfw, isothermal, burkert', include = False, \
                           hidden = False, allowed = ['gnfw', 'einasto', 'nfw', 'isothermal', 'burkert'])
        self.add_param('r_s', 20.0, comment='scale radius (in kpc)', include = False, \
                           hidden = False)
        self.add_param('gamma', 1.3, comment='gamma parameter, relevant for gnfw profile', include = False, \
                           hidden = False)
        self.add_param('alpha', 0.17, comment='alpha parameter, relevant for einasto profile', include = False, \
                           hidden = False)
        self.add_param('r_sun', 8.5, comment='distance of the galactic center from the Sun', include = False, \
                           hidden = True)
        self.add_param('rho_sun', 0.4, comment='dark matter density at the position of the Sun', include = False, \
                           hidden = True)
        self.add_param('fermi_line_dataset', 'foster',
                       comment='Galactic-center LAT line dataset: foster, fermi15, fermi2015, off',
                       include=False, allowed=['foster', 'fermi15', 'fermi2015', 'off'])
        self.add_param('hess_line_dataset', 'hess2026',
                       comment='Galactic-center H.E.S.S. line dataset: hess2026, hess2018, off',
                       include=False, allowed=['hess2026', 'hess2018', 'off'])
        self.add_param('foster_line_profile', 'nfw',
                       comment='Foster et al. published halo template: nfw or contracted_nfw (gamma=1.25)',
                       include=False, allowed=['nfw', 'contracted_nfw'])
        self.add_param('roi_fermi_2015', 'default', comment='ROI relevant for the Fermi-LAT 2015 results, set default to pick the ROI optimized for the chosen profile', include = False, \
                           hidden = False, allowed = ['default', 'r3', 'r16', 'r41', 'r90'])
        self.add_param('n_fwhm_separation', 5., comment='number of FWHM to take as the minimum energy separation between peaks to consider them well separated', include = False, \
                           hidden = True)
        self.add_param('peak_height_factor', 10., comment="minimum ratio between peaks' heights to have one of them significantly higher than the other", include = False, \
                           hidden = True)
        self.add_param('toggle_fermi_2015', 'on', comment="toggle experiment Fermi-LAT 2015 related to gamma-line searches (arxiv: 1506.00013)", include = False, \
                           hidden = True, allowed = ['on', 'off'])
        self.add_param('toggle_hess_2018', 'on', comment="toggle experiment HESS 2018 related to gamma-line searches (arxiv: 1805.05741)", include = False, \
                           hidden = True, allowed = ['on', 'off'])
        # template experiment
        self.add_param('toggle_template_line_experiment', 'off', comment="toggle experiment HESS 2018 related to gamma-line searches (arxiv: 1805.05741)", include = False, \
                           hidden = True, allowed = ['on', 'off'])
        self.add_param('template_line_experiment_name', 'TEMPLATE_name', comment="name of the template experiment for gamma-line searches", include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_arxiv', 'TEMPLATE_arxiv', comment="arxiv number of the template experiment gamma-line searches", include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_roi', 1., comment="default ROI of the template experiment gamma-line searches", include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_jfactor_strategy', 'normal', comment='strategy for J-factor computation', include = False, \
                           hidden = True, allowed = ['normal', 'inverted'])
        self.add_param('template_line_experiment_profile', 'einasto', comment='default halo density profile for the template experiment gamma-line searches, choose between gnfw, einasto, nfw, isothermal, burkert', include = False, \
                           hidden = True, allowed = ['gnfw', 'einasto', 'nfw', 'isothermal', 'burkert'])
        self.add_param('template_line_experiment_r_max', 'inf', comment='maximum value of line of sight (in kpc) to integrate over', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_r_s', 20.0, comment='scale radius (in kpc) of the default profile related to the template line experiment gamma-line searches', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_gamma', 1.3, comment='gamma parameter, relevant for gnfw profile related to the template line experiment gamma-line searches', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_alpha', 0.17, comment='alpha parameter, relevant for einasto profile related to the template line experiment gamma-line searches', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_mask_latitude', 0., comment='angle beta of the mask (in deg): observing the galactic centre from the position of the Sun, mask P, if abs(latitude(P)) < beta (refer to MadDM 3.3 documentation)', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_mask_longitude', 180., comment='angle lambda of the mask (in deg): observing the galactic centre from the position of the Sun, mask P, if abs(longitude(P)) > lambda (refer to MadDM 3.3 documentation)', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_mask_inner_angle', 0., comment='angle alpha_1 of the mask (in deg): observing the galactic centre from the position of the Sun, mask P, if abs(arctan(P.y/P.x)) < alpha_1/2 (refer to MadDM 3.3 documentation)', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_energy_resolution', 10., comment='percent value to be multiplied by the energy of the peak to find the resolution at that energy', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_detection_range_min', 0., comment='detection range minimum (in GeV)', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_detection_range_max', 1.e+6, comment='detection range maximum (in GeV)', include = False, \
                           hidden = True)
        self.add_param('template_line_experiment_constraints_file', 'None', comment='file containing 3 columns [ DM mass (GeV), <sigmav> (cm^3 s^-1), flux (cm^-2 s^-1) ] related to the constraints on gamma-line searches for the template experiment; comments must be prepended with \'#\'; this file must be placed in $MADDM_PATH/ExpData/', include = False, \
                           hidden = True)

    def write(self, output_file, template=None, python_template=False,
              write_hidden=False):
        """Write the run_card in output_file according to template 
           (a path to a valid run_card)"""

        #self.write_jfactors() 
        
        if not template:
            if self.full_template:
                template = pjoin(MDMDIR, 'Templates', 'Cards', 'maddm_card_full.dat')
            elif 'spd' in self.user_set and 'print_out' in self.user_set:
                self.full_template = True
                template = pjoin(MDMDIR, 'Templates', 'Cards', 'maddm_card_full.dat')
            else:
                template = pjoin(MDMDIR, 'Templates', 'Cards', 'maddm_card.dat')
            python_template = True

        # MG5 formats the cards that have list parameters with a lower-case mapping (KeyError on
        # %(vEarth_mod)s) and writes the lists of strings as python lists: the lists (the targets of the
        # direct detection rates) are written here as comma-separated values, read back as lists
        lists = {name: dict.__getitem__(self, name) for name in self.list_parameter}
        list_types, self.list_parameter = self.list_parameter, {}
        try:
            for name, value in lists.items():
                dict.__setitem__(self, name, ', '.join(str(v) for v in value))
            super(MadDMCard, self).write(output_file, template=template,
                                        python_template=python_template,
                                        write_hidden=write_hidden)
        finally:
            for name, value in lists.items():
                dict.__setitem__(self, name, value)
            self.list_parameter = list_types

    def check_validity(self):
        """ """
        
        super(MadDMCard, self).check_validity()

        if self['day_bins'] < 1:
            raise InvalidMaddmCard('day_bins should be >= 1, get %s' % self['day_bins'])
        # targets of the recoil spectra (case insensitive; MG5 list parameters with allowed values fail on
        # upper case entries, so they are checked here)
        for key, allowed in (('direct_nucleon_targets', DD_NUCLEON_TARGETS),
                             ('direct_electron_targets', DD_ELECTRON_TARGETS)):
            values = [str(v).lower() for v in self[key]]
            if not values or any(v not in allowed for v in values):
                raise InvalidMaddmCard('%s should be a list of targets among %s, get %s'
                                       % (key, ', '.join(allowed), ', '.join(str(v) for v in self[key]) or 'nothing'))
        
        if self['SPu'] + self['SPs'] + self['SPd'] + self['SPg'] -1 > 1e-3:
            raise InvalidMaddmCard('The sum of SP* parameter should be 1.0 get %s' % (self['SPu'] + self['SPs'] + self['SPd'] + self['SPg']))
        
        if self['SNu'] + self['SNs'] + self['SNd'] - self['SNg'] -1 > 1e-3:
            raise InvalidMaddmCard('The sum of SM* parameter should be 1.0 get %s' % (self['SNu'] + self['SNs'] + self['SNd'] + self['SNg']))
        
        cr_config.selection(self)
        if any(not math.isfinite(self[k]) or self[k]<=0 for k in ('gce_jbar','gce_rsun_kpc')):
            raise InvalidMaddmCard('Require positive finite GCE geometry inputs')
        try:
            cr_config.local_density(self)  # rhoDM > 0
            if _NUMERICAL_LOADED:
                halo_model.velocity_profile(self)
                halo_model.earth_speed(self, 0.)  # validates both Galactic and lab inputs
        except ValueError as error:
            raise InvalidMaddmCard(str(error))
        if not 8 <= self['mw_shm_npts'] <= 128:
            raise InvalidMaddmCard('Require 8 <= mw_shm_npts <= 128')
        if any(not 0. < self[k] < .01 for k in ('vave_indirect_pbar', 'vave_indirect_line')):
            raise InvalidMaddmCard('Require 0 < legacy vave_indirect_pbar and vave_indirect_line < 0.01')
        if self['pbar_limits'] or self['dbar_events'] or self['gce_fit']:
            if not 0. <= self['pbar_phi_min'] < self['pbar_phi_max']:
                raise InvalidMaddmCard('Require 0 <= pbar_phi_min < pbar_phi_max')
            if self['pbar_pivot'] <= 0.:
                raise InvalidMaddmCard('Require positive pbar_pivot')
        if not math.isfinite(self['dbar_phi']) or self['dbar_phi'] < 0.:
            raise InvalidMaddmCard('Require finite nonnegative dbar_phi [GV]')

        if self['sigmav_method'] == 'inclusive':
            self.set('only2to2lo', True, user=False)
            if self['indirect_flux_source_method'] == 'pythia8' or self['indirect_flux_source_method'] == 'vincia':
                if self['do_indirect_detection']:
                    logger.warning("since sigmav_method is on inclusive, indirect_flux_source_method has been switched to 'CosmiXs'")
                #if self['do_flux']:
                    #logger.warning('since sigmav_method is on inclusive, indirect_flux_source_method has been switch to PPPC4DMID')
                self['indirect_flux_source_method'] = 'CosmiXs'
        if self['sigmav_method'] != 'inclusive':
            self.set('only2to2lo', False, user=False)

    def write_include_file(self, output_dir, output_file=None, *, mw_rates_required=False):
        """MG5>=3 compatible: skip autodef/custom_fcts/fct_mod (unused by MadDM)"""
        self.check_validity()
        self.update_system_parameter_for_include()
        # This legacy Fortran switch controls MW rate output, used by both
        # analyses. Keep the user's Python likelihood setting unchanged.
        original_pbar = self['pbar_limits']
        try:
            self.set('pbar_limits', mw_rates_required or original_pbar or self['dbar_events'] or self['gce_fit'], user=False)
            for incname in self.includepath:
                self.write_one_include_file(output_dir, incname, output_file)
        finally:
            self.set('pbar_limits', original_pbar, user=False)

    def get_default(self, name, default=None, log_level=None):
        """MG5>=3.8: skip the *_default.dat lookup, which re-parses
        maddm_card_default.dat as a generic RunCardLO and produces
        misleading 'run_card' warnings (unused by MadDM)."""
        lower_name = name.lower()
        if lower_name not in self.user_set:
            if log_level is None:
                if lower_name in self.system_only:
                    log_level = 5
                elif lower_name in self.auto_set:
                    log_level = 5
                elif lower_name in self.hidden_param:
                    log_level = 10
                else:
                    log_level = 20
            if default is None:
                default = dict.__getitem__(self, lower_name)
            logger.log(log_level, '%s missed argument %s. Takes default: %s'
                                   % (self.filename, name, default))
            self[name] = default
            return default
        else:
            return self[name]
                
                
class Indirect_Cmd(me5_interface.MadEventCmdShell):
    
    options_configuration = dict(me5_interface.MadEventCmdShell.options_configuration)
    options_configuration.update({'pppc4dmid_path': './PPPC4DMID'})
    
    def __init__(self, *args, **opts):
        
        super(Indirect_Cmd, self).__init__(*args, **opts)
        self.history_header = ''
        self.options['automatic_html_opening'] = False
    
    def preloop(self,*args,**opts):
        super(Indirect_Cmd,self).preloop(*args,**opts)
        self.prompt = 'Indirect:%s' % self.prompt
    
    def do_plot(self, line):
        return
    
    def do_madanalysis5_parton(self, line):
        return
    def do_madanalysis5_hadron(self, line):
        return
    def create_root_file(self,*args, **opts):
        return

    def do_treatcards(self, line, mode=None, opt=None):
        # The default %e writer rounds the mass more coarsely than the
        # beam-energy excess m v**2/2 at Galactic and dwarf velocities.
        writer = check_param_card.ParamCard.write_inc_file

        def write_precise(card, output, ident, default, *args, **kwargs):
            return indirect_compat.write_precise_mass_include(
                writer, card, output, ident, default, *args, **kwargs)

        with misc.TMP_variable(check_param_card.ParamCard, 'write_inc_file', write_precise):
            return super().do_treatcards(line, mode, opt)

    def do_reweight(self, line):
        """MG5 3.8 does not remove plugin --mode options before event lookup."""
        args = self.split_arg(line)
        if '--mode=indirect' in args:
            args.remove('--mode=indirect')
            if not any(arg.startswith('--plugin=') for arg in args):
                args.append('--plugin=indirect')
            line = ' '.join(args)
        if '--plugin=indirect' not in args:
            return super(Indirect_Cmd, self).do_reweight(line)
        indirect_compat.require_reweight_build_tools()
        # MG5 otherwise takes the first plugin advertising this key. A second
        # old MadDM directory must not override the active plugin's reweighter.
        original_factory = misc.from_plugin_import
        def active_reweighter(paths, target_type, keyname=None, *values, **options):
            if target_type == 'new_reweight' and keyname == 'indirect':
                return MGoutput.Indirect_Reweight
            return original_factory(paths, target_type, keyname, *values, **options)
        with misc.TMP_variable(misc, 'from_plugin_import', active_reweighter):
            return super(Indirect_Cmd, self).do_reweight(line)


    def make_make_all_html_results(self, folder_names = [], jobs=[], get_attr=None):
        """keep track of the P results via an instance variable.
           Do not do the html output
           (same signature and return values as sum_html.make_all_html_results)
        """
        run = self.results.current['run_name']
        Presults = sum_html.collect_result(self, folder_names=folder_names, jobs=jobs)

        self.Presults = {}
        for i, P_comb in enumerate(Presults):
            P_comb.compute_values()
            # Subprocess IDs have variable digit counts (e.g. P1995_, P10000_).
            # A fixed offset drops a character from ordinary P1995_ names.
            process = re.sub(r'^P\d+_', '', os.path.basename(P_comb.name))
            self.Presults['xsec_%s' % process] = P_comb.xsec
            self.Presults['xerr_%s' % process] = P_comb.xerru

        if not get_attr:
            return Presults.xsec, Presults.xerru
        elif isinstance(get_attr, tuple):
            return [getattr(Presults, attr) for attr in get_attr]
        return getattr(Presults, get_attr)

    def check_nb_events(self):
        """Redefine maximum number of events for MadDM"""
        
        nb_event = int(self.run_card['nevents'])
        max_nb_events_allowed = int(1e8)
        if nb_event > max_nb_events_allowed:
            logger.warning("Attempting to generate more than 100M events")
            logger.warning("Limiting number to 100M. Use multi_run for larger statistics.")
            path = pjoin(self.me_dir, 'Cards', 'run_card.dat')
            os.system(r"""perl -p -i.bak -e "s/\d+\s*=\s*nevents/%d = nevents/" %s""" \
                                                                         % (max_nb_events_allowed, path))
            self.run_card['nevents'] = max_nb_events_allowed

        return
        


class Priors:
    priors = ['uniform', 'loguniform', 'user']

class Likelihoods:
    likelihoods = ['gaussian', 'half_gauss', 'user', 'off']
    observables = ['relic', 'directSI','directSD_p', 'directSD_n', 'indirect', 'spectral']


class Multinest(object):

    def __init__(self, run_interface):

        self.options = {
            'prior':'loguniform',
            'loglikelihood':{'relic':'gaussian', 'directSI':'half_gauss', 'directSD_p':'half_gauss', 'directSD_n':'half_gauss', 'directE':'half_gauss', 'indirect':'', 'spectral':''},
            'livepts':10000,
            'sampling_efficiency':'model',
            'parameters':[],
            'prefix':'mnest_',
            'half_gauss_width':{'spinSI':0.01, 'spinSD_p':0.01, 'spinSD_n':0.01, 'directE':0.01} #log of the width
        }

        self.maddm_run = run_interface
        self.line_experiment = "line_Fermi-LAT_2015_"

        self.param_blocks, _ = self.maddm_run.param_card.analyze_param_card()
        #self.parameter_vars = [] #names of parameters to scan over
        self.output_observables = []
        self.likelihood_parts = []

        self.counter = 0
        #self.Fermi   = Fermi_bounds()

    # observable -> (reference model X of R_DD_meas_<X>, legacy name of the half_gauss width)
    DIRECT_NUCLEON_LIKELIHOODS = {'directSI': ('SI', 'spinSI'),
                                  'directSD_p': ('SD_p', 'spinSD_p'),
                                  'directSD_n': ('SD_n', 'spinSD_n')}
    # experiments of the half-gauss DM-nucleon likelihood (the XLZD projection never enters)
    DIRECT_NUCLEON_EXPERIMENTS = ('LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026')

    def direct_nucleon_half_gauss_enabled(self):
        """DM-nucleon observables of the multinest card with the half_gauss likelihood"""
        return [obs for obs in self.DIRECT_NUCLEON_LIKELIHOODS
                if self.options.get('loglikelihood', {}).get(obs) == 'half_gauss']

    def direct_nucleon_half_gauss(self, results):
        """The single half-gauss DM-nucleon term of a point, added once whatever the number of half_gauss observables
        among directSI, directSD_p, directSD_n: R_max = max(R_DD_LZ, R_DD_PICO, R_DD_XENONnT_2025, R_DD_XENONnT_2026)
        (expected signal of the model over the signal at the published limit of the most constraining experiment; the
        XLZD projection never enters),
          -0.5 (log10 R_max / width)^2 if R_max > 1, else 0,
        with width (log10 of the Gaussian width) the smallest half_gauss_width of the enabled observables (the legacy
        names spinSI, spinSD_p, spinSD_n are still read). No contribution when no R is available (all -1)."""
        enabled = self.direct_nucleon_half_gauss_enabled() or list(self.DIRECT_NUCLEON_LIKELIHOODS)
        widths = self.options['half_gauss_width']
        width = min(widths.get(obs, widths.get(self.DIRECT_NUCLEON_LIKELIHOODS[obs][1], 0.01)) for obs in enabled)
        if not getattr(self, '_direct_nucleon_info', False):
            self._direct_nucleon_info = True
            logger.info('DM-nucleon likelihood: directSI, directSD_p and directSD_n are combined into one half-gauss '
                        'term from R_max = max(R_DD_LZ, R_DD_PICO, R_DD_XENONnT_2025, R_DD_XENONnT_2026) (model '
                        'signal over the signal at the limit of the most constraining experiment), width %s.' % width)
        R = max(results.get('R_DD_' + exp, -1.) for exp in self.DIRECT_NUCLEON_EXPERIMENTS)
        if R > 1:
            return -0.5*pow(np.log10(R), 2)/pow(width, 2)
        return 0.

    def direct_nucleon_loglike(self, obs, likelihood, results):
        """log-likelihood of the DM-nucleon results for the multinest observable obs (directSI, directSD_p,
        directSD_n):
          half_gauss: the single term of direct_nucleon_half_gauss (myloglike adds it once per point);
          gaussian:   -0.5 ((R - 1)/(width/value))^2 with the measured cross section value and its width of set
                      dd_si_limits / dd_sd_limits <value> <width> and R = R_DD_meas_<SI|SD_p|SD_n> = N_model^LZ /
                      N_ref^LZ(value), the expected LZ signal of the model over the signal of the reference model at
                      the measured cross section (dd_measurement_ratios);
          user / '':  0 (add your own log-likelihood here)."""
        R = results.get('R_DD_meas_' + self.DIRECT_NUCLEON_LIKELIHOODS[obs][0], -1)
        if likelihood == 'half_gauss':
            return self.direct_nucleon_half_gauss(results)
        if likelihood == 'gaussian':
            limits = self.maddm_run.limits
            value, width = {'directSI': (limits._sigma_SI, limits._sigma_SI_width),
                            'directSD_p': (limits._sigma_SDp, limits._sigma_SDp_width),
                            'directSD_n': (limits._sigma_SDn, limits._sigma_SDn_width)}[obs]
            value, width = secure_float_f77(value), secure_float_f77(width)
            if value > 0 and width > 0 and R >= 0:
                return -0.5*pow((R - 1.)/(width/value), 2)
            logger.error('Set dd_si_limits / dd_sd_limits <value> <width> to positive values to use the gaussian '
                         'likelihood for %s!' % obs)
            return 0.
        if likelihood in ('user', ''):
            #
            # HERE ADD YOUR OWN LOG LIKELIHOOD FOR DIRECT DETECTION
            #
            return 0.
        logger.error('You are not using a valid likelihood function for %s. Omitting the contribution!' % obs)
        return 0.
        
    # DM-electron limits of the half_gauss likelihood (directE): XENONnT (2026), DAMIC-M and DarkSide-50 rescaled to the
    # model (sigma_e / R_DD_e), XENON10 and XENON1T S2-only (from the recoil spectrum of the model); -1 = no limit at
    # this mass, -2 = no sensitivity
    DIRECT_ELECTRON_LIMITS = ('lim_sigma_e_XENONnT_2026_rescaled', 'lim_sigma_e_DAMICM_rescaled',
                              'lim_sigma_e_DS50_rescaled', 'lim_sigma_e_XENON10', 'lim_sigma_e_XENON1T')

    def direct_electron_half_gauss(self, results):
        """The half-gauss DM-electron term of a point: R_e = sigma_e / (smallest available limit of
        DIRECT_ELECTRON_LIMITS) (all DM, as the DM-nucleon R),
          -0.5 (log10 R_e / width)^2 if R_e > 1, else 0,
        with width the half_gauss_width of directE. No contribution without sigma_e or without limits."""
        width = self.options['half_gauss_width'].get('directE', 0.01)
        if not getattr(self, '_direct_electron_info', False):
            self._direct_electron_info = True
            logger.info('DM-electron likelihood: half-gauss term from R_e = sigma_e / the strongest of the XENONnT (2026), '
                        'DAMIC-M and DarkSide-50 (rescaled to the model, sigma_e / R_DD_e), XENON10 and XENON1T '
                        'limits, width %s.' % width)
        sigma = results.get('sigma_e', -1)
        limits = [results.get(key, -1) for key in self.DIRECT_ELECTRON_LIMITS]
        limits = [lim for lim in limits if lim > 0]
        if sigma <= 0 or not limits:
            return 0.
        R = sigma / min(limits)
        if R > 1:
            return -0.5*pow(np.log10(R), 2)/pow(width, 2)
        return 0.

    def direct_electron_loglike(self, likelihood, results):
        """log-likelihood of the DM-electron results (multinest observable directE):
          half_gauss: direct_electron_half_gauss;
          user / '':  0 (add your own log-likelihood here)."""
        if likelihood == 'half_gauss':
            return self.direct_electron_half_gauss(results)
        if likelihood in ('user', ''):
            #
            # HERE ADD YOUR OWN LOG LIKELIHOOD FOR DM-ELECTRON DIRECT DETECTION
            #
            return 0.
        logger.error('You are not using a valid likelihood function for directE (half_gauss, user). Omitting the '
                     'contribution!')
        return 0.

    # MultiNest (Fortran) stores the output file names in character(LEN=100) strings: a longer path is
    # truncated (e.g. mnest_post_equal_weights.da) or two files collide ('File already opened in another unit').
    MULTINEST_MAX_PATH = 100
    MULTINEST_LONGEST_SUFFIX = 'post_equal_weights.dat'

    @classmethod
    def short_outputfiles_basename(cls, chains_dir, prefix):
        '''Basename of the MultiNest output files whose file names fit in MULTINEST_MAX_PATH characters.
        If pjoin(chains_dir, prefix) is too long, the chains are written through a link /tmp/<short>/c -> chains_dir.
        Return the basename and the folder of the link (None if no link), to remove after the run.'''
        basename = pjoin(chains_dir, prefix)
        if len(basename + cls.MULTINEST_LONGEST_SUFFIX) < cls.MULTINEST_MAX_PATH:
            return basename, None
        short_dir = tempfile.mkdtemp(prefix='mdm', dir='/tmp' if os.path.isdir('/tmp') else None)
        os.symlink(os.path.abspath(chains_dir), pjoin(short_dir, 'c'))
        basename = pjoin(short_dir, 'c', prefix)
        if len(basename + cls.MULTINEST_LONGEST_SUFFIX) >= cls.MULTINEST_MAX_PATH:
            os.remove(pjoin(short_dir, 'c'))
            os.rmdir(short_dir)
            raise MadGraph5Error('The MultiNest prefix \'%s\' is too long: MultiNest accepts output file names of '
                                 'at most %i characters.' % (prefix, cls.MULTINEST_MAX_PATH - 1))
        logger.debug('MultiNest output path too long: writing the chains through the link %s' % basename)
        return basename, short_dir

    #Starts the multinest run.
    def launch(self, resume=True):
        import pymultinest

        self.param_card_orig = param_card_mod.ParamCard(self.maddm_run.param_card)

        for pdg in self.maddm_run.auto_width:
            self.param_card_orig.get('decay', pdg).value = 'Auto'
        
        if self.options['loglikelihood'] == {} or self.options['prior'] =='':
            logger.error("You have to set the priors and likelihoods before launching!")
            return False

        if len(self.options['parameters'])==0:
            logger.error("Multinest needs you need to set up parameters to scan over before launching! [multinest_card]")
            return False

        #Here print out some stuff about which parameters you're scanning over etc.
        parameters = self.options['parameters']
        logger.info("Scanning over the following [parameter, min, max]:")
        for i in range(len(parameters)):
            logger.info(str(parameters[i]))


        #if output_observables not set, automatically set it according to observables which are calculated
        #this is needed because maddm.out file contains too much information
        if self.output_observables == [] or 'default' in self.output_observables:
            if 'default' in self.output_observables:
                self.output_observables.remove('default')
            
            if self.maddm_run.mode['relic']:
                self.output_observables.append('Omegah^2')
                self.output_observables.append('sigmav(xf)')
                self.output_observables.append('x_f')
                self.output_observables.append('xsi')
                
            if self.maddm_run.mode['direct_nucleon']:
                # cross sections of the model and the ratios of the scan output (R_DD_LZ, R_DD_PICO,
                # R_DD_XENONnT_2025, R_DD_XENONnT_2026 enter the half_gauss likelihood)
                self.output_observables += ['sigmaN_' + X for X in DD_MODEL_KEYS]
                self.output_observables += self.maddm_run.dd_scan_keys()

            if self.maddm_run.mode['direct_electron']:
                # reference cross section and the limits of the DM-electron likelihood
                self.output_observables.append('sigma_e')
                self.output_observables += list(self.DIRECT_ELECTRON_LIMITS)

            if self.maddm_run.mode['indirect']:
                if 'inclusive' in self.maddm_run.maddm_card['sigmav_method']:
                    self.output_observables.append('tot_SM_xsec')
                else:
                    self.output_observables.append('taacsID')

                #self.output_observables.append('Fermi_sigmav')
                #self.output_observables.append('like_nonth')
                
                #detailled_keys = [k for k in self.maddm_run.last_results.keys() if k.startswith('taacsID#')]
                #for key in detailled_keys:
                #    self.output_observables.append(key)

            if self.maddm_run.mode['spectral']:
                xsecs = [k for k in self.maddm_run.last_results.keys() if k.startswith("taacsID#") and self.maddm_run.is_spectral_finalstate(self.maddm_run.str_processes[k.replace("taacsID#","")])]
                for proc in xsecs:
                    self.output_observables.append(proc)

            #FIX THIS! HERE ADD FLUXES        
            #if self.maddm_run.mode['CR_flux']:
            #    detailled_keys = [k for k in self.maddm_run.last_results.keys() if k.startswith('??????????')]
            #    for key in detailled_keys:
            #        self.output_observables.append(key)
        
        # add likelihoods parts for each category
        self.likelihood_parts = [mode for mode in ['relic', 'direct_nucleon', 'direct_electron', 'indirect', 'spectral'] if self.maddm_run.mode[mode]]

        # number of parameters to output
        # this includes the parameters which are scanned over (they go in first)
        # and the output parameters like relic density, dd cross section etc ...
        n_parameters = len(parameters)
        n_dimensions = n_parameters
        #mnest.parameter_vars = [parameters[i][0] for i in range(n_parameters)]

        n_parameters=n_parameters+len(self.output_observables)+len(self.likelihood_parts)


        logger.info("Multinest will run with the following parameters: " )
        for key, item in (self.options).items():
            logger.info("%20s :  %s" %(key, item))

        chains_dir = pjoin(self.maddm_run.dir_path, 'multinest_chains')
        basename, short_dir = self.short_outputfiles_basename(chains_dir, self.options['prefix'])
        try:
            pymultinest.run(self.myloglike, self.myprior,
                            n_dims=n_dimensions,
                            n_params=n_parameters,
                            importance_nested_sampling = False,
                            resume = resume,
                            verbose = False,
                            sampling_efficiency = self.options['sampling_efficiency'],
                            n_live_points = self.options['livepts'],
                            outputfiles_basename = basename)
        finally:
            if short_dir is not None:
                # remove only the link and its folder: the chains stay in chains_dir
                os.remove(pjoin(short_dir, 'c'))
                os.rmdir(short_dir)

        logger.info('Output written in %s' % pjoin(self.maddm_run.dir_path,'multinest_chains'))
        logger.info('Output  of .txt file formatted as:')
        logger.info('column[0] : Sample Probability (Weight)')
        logger.info('column[1] : -2 log(Likelihood)')
        for i, var in enumerate(self.options['parameters']):
            logger.info('column[%i] : %s' % (i+2, var[0]))
        for i, obs in enumerate(self.output_observables):
            logger.info('column[%i] : %s' % (i+2+len(self.options['parameters']), obs))
        for i, obs in enumerate(self.likelihood_parts):
            logger.info('column[%i] : -2*log(L_%s)' % (i+2+len(self.options['parameters'])+len(self.output_observables), obs))


        return True


    def write_log(self, file =''):
        if file =='':
            file =  pjoin(self.maddm_run.dir_path,'multinest_chains', self.options['prefix']+'info.log')
            with open(file, 'w+') as f:
                f.write('# Please refer to the Multinest README file for more info about output.\n')
                f.write('#  options \n')
                for option in self.options:
                    f.write('%s  :  %s \n' % (option, self.options[option]))
                f.write('#  output format\n')
                f.write('column[0] : Sample Probability (Weight)\n')
                f.write('column[1] : -2 log(Likelihood)\n')
                for i,var in enumerate(self.options['parameters']):
                    f.write('column[%i] : %s\n' % (i+2, var[0]))
                for i, obs in enumerate(self.output_observables):
                    f.write('column[%i] : %s\n' % (i+2+len(self.options['parameters']), obs))
                for i, obs in enumerate(self.likelihood_parts):
                    f.write('column[%i] : -2*log(L_%s)\n' % (i+2+len(self.options['parameters'])+len(self.output_observables), obs))



    def load_parameters(self, multinest_card):
        with open(multinest_card) as f:
            lines = f.readlines()
            for line in lines:
                if line.startswith('#'):
                    continue
                elif 'half_gauss' in line:
                    spline = line.split('#')[0].split()
                    type = spline[1]
                    half_gauss = spline[2]
                    self.options['loglikelihood'][type] = half_gauss
                    if len(spline)==4:
                        width_val = secure_float_f77(spline[3])
                        self.options['half_gauss_width'][type] = width_val
                else:
                    spline = line.split('#')[0].split()
                    if len(spline) ==0:
                        continue
                    #logger.debug(spline)
                    opt1 = spline[0]
                    if opt1 == 'scan_parameter':
                        var_name = spline[1]
                        min = spline[2]
                        max = spline[3]
                        self.options['parameters'].append([var_name, secure_float_f77(min), secure_float_f77(max)])
                    elif opt1 =='output_variables':
                        for j in range(1, len(spline)):
                            if spline[j] not in self.output_observables:
                                self.output_observables.append(spline[j])
                    elif len(spline)==3:
                        opt2 = spline[1]
                        if aux.isfloat(spline[2]):
                            value = int(spline[2])
                        else:
                            value = spline[2]

                        self.options.get(opt1)[opt2] = value
                    elif len(spline) ==2:
                        if aux.isfloat(spline[1]):
                            value = int(spline[1])
                        else:
                            value = spline[1]

                        self.options[opt1] = value

        logger.debug(self.options['parameters'])


    def change_parameter(self, name, val):

        if not self.param_blocks:
            logger.error('Parameter blocks have not been read in properly! Can not change the param. value!')
        else:
            try:
                block, lhaid = self.param_blocks[name][0]
                self.maddm_run.param_card[block].get(lhaid).value = val
            except:
                logger.error('change_parameter() can not find parameter %s in the param_card.dat file' % name)
                sys.exit()

    def myprior(self, cube, ndim, nparams):


        if self.options['prior']=='uniform':
            for i in range(ndim):
                param_min = self.options['parameters'][i][1]
                param_max = self.options['parameters'][i][2]

                cube[i] = param_min + cube[i] * (param_max - param_min)
        elif self.options['prior']=='loguniform':
            for i in range(ndim):
                param_min = self.options['parameters'][i][1]
                param_max = self.options['parameters'][i][2]
                cube[i] = np.power(10., np.log10(param_min) + cube[i]*(np.log10(param_max) - np.log10(param_min)))
        elif self.options['prior']=='user': #USER DEFINED
            for i in range(ndim):
                param_min = self.options['parameters'][i][1]
                param_max = self.options['parameters'][i][2]
                cube[i] = cube[i]
        else:
            logger.error('Not a valid prior choice! Only allowed priors are %s '% str(list(Priors.priors.keys())))


    def myloglike(self,cube, ndim, nparams):

        # log(L) of the point: sum of the log-likelihood contributions, each 0 for an allowed point
        chi = 0.0

        #Change the parameters and write them into an appropriate param_card.dat file.
        # reset param_card to original one (important for auto width)
        self.maddm_run.param_card = param_card_mod.ParamCard(self.param_card_orig)
        for i in range(len(self.options['parameters'])):
            logger.debug('Changing parameter %s to %.3e' %( self.options['parameters'][i][0], cube[i]))
            self.change_parameter(self.options['parameters'][i][0].lower(), cube[i])

        self.maddm_run.param_card.write(str(pjoin(self.maddm_run.dir_path, 'Cards', 'param_card.dat')))

        #Execute MadDM with the new parameters
        self.maddm_run.do_launch('-f')

        results = self.maddm_run.last_results
        results = collections.OrderedDict(sorted(results.items()))

        try:
#            if self.output_observables != []:
#            logger.debug('output obs: %s ' % self.output_observables)
            for i, observable in enumerate(self.output_observables):
                if observable in results:
                    cube[ndim+i] = results[observable]
                elif observable in self.param_blocks:
                    block, lhaid = self.param_blocks[observable][0]
                    lhaid2 = lhaid[0]
                    cube[ndim+i] = self.maddm_run.param_card.get_value(block, lhaid2)
                    logger.warning('LHAID: %.3e  VALUE: %.3e' %(lhaid2, self.maddm_run.param_card.get_value(block, lhaid2)))
                    
#            else:
#                for i, observable in enumerate(results):
#                    cube[ndim+i] = results[observable]
        except:
            logger.error('Observable %s does not exist' % observable)
            return

        if self.maddm_run.mode['relic']:
            omegah2 = results['Omegah^2']
        #<=========== for ID we will need each channel separately.
        
        #if self.maddm_run.mode['indirect']:   
            # sigmavID = {'tot': results['taacsID']}
            # id_vel = self.maddm_run.maddm_card['vave_indirect']
            #detailled_keys = [k.split("#")[1] for k in results.keys() if k.startswith('taacsID#')]
            #for key in detailled_keys:
            #    logger.debug('taacsID key: %s', key)
            #    sigmavID[key] = results['taacsID#%s' %(key)]
#            logger.debug('sigmavID : %s' % sigmavID)

        mdm = self.maddm_run.param_card.get_value('mass', self.maddm_run.proc_characteristics['dm_candidate'][0])
        #logger.debug('MDM: %.3e', mdm)
        logger.debug(self.maddm_run.mode['relic'])
        logger.debug(self.maddm_run.mode['direct_nucleon'])

        ndim_obs = ndim + len(self.output_observables)
        # sum of the SI, SD-p and SD-n log-likelihoods
        if 'direct_nucleon' in self.likelihood_parts:
            cube[ndim_obs+self.likelihood_parts.index('direct_nucleon')] = 0
            # one half-gauss DM-nucleon term per point, from the most constraining experiment
            if self.maddm_run.mode['direct_nucleon'] and self.direct_nucleon_half_gauss_enabled():
                direct_contrib = self.direct_nucleon_half_gauss(results)
                cube[ndim_obs+self.likelihood_parts.index('direct_nucleon')] += direct_contrib
                chi += direct_contrib
        if 'direct_electron' in self.likelihood_parts:
            cube[ndim_obs+self.likelihood_parts.index('direct_electron')] = 0

        for obs, likelihood in (self.options.get('loglikelihood')).items():

            #relic density
            if obs == 'relic' and self.maddm_run.mode['relic']:

                #if relic density evaluates to -1 (too early freezeout for example)
                #then discard this point by assigning some high log likelihood.
                if omegah2 < 0:
                    relic_contrib= __mnestlog0__
                else:
                    if likelihood == 'gaussian':
                        relic_contrib = -0.5*pow(omegah2 - self.maddm_run.limits._oh2_planck,2)/pow(self.maddm_run.limits._oh2_planck_width,2)
                    elif likelihood == 'half_gauss':
                        if omegah2 > 0:
                            #relic_contrib = np.log(0.5*(np.tanh((self.maddm_run.limits._oh2_planck - omegah2)\
                            #                           /self.maddm_run.limits._oh2_planck)+1.000001))
                            if omegah2 > self.maddm_run.limits._oh2_planck:
                                relic_contrib+= -0.5*pow(np.log10(self.maddm_run.limits._oh2_planck/omegah2),2)\
                                      /pow(np.log10(self.maddm_run.limits._oh2_planck_width),2)
                    elif likelihood =='user':
                        relic_contrib=0
                        #
                        # HERE ADD YOUR OWN LOG LIKELIHOOD FOR RELIC DENSITY
                        #
                    elif likelihood == '':
                        relic_contrib=0
                    else:
                        logger.error('You are not using a valid likelihood function for relic density. Omitting the contribution!')
                        relic_contrib += 0
                # add to cube
                cube[ndim_obs+self.likelihood_parts.index('relic')] = relic_contrib
                chi += relic_contrib

            # direct detection (DM-nucleon): half_gauss is one term per point (added once, below the loop)
            if self.maddm_run.mode['direct_nucleon'] and obs in self.DIRECT_NUCLEON_LIKELIHOODS \
                    and likelihood != 'half_gauss':
                if 'direct_nucleon' in self.likelihood_parts:
                    index = ndim_obs+self.likelihood_parts.index('direct_nucleon')
                    direct_contrib = self.direct_nucleon_loglike(obs, likelihood, results)
                    cube[index] += direct_contrib
                    chi += direct_contrib

            # direct detection (DM-electron)
            if obs == 'directE' and self.maddm_run.mode['direct_electron'] and \
                    'direct_electron' in self.likelihood_parts:
                electron_contrib = self.direct_electron_loglike(likelihood, results)
                cube[ndim_obs+self.likelihood_parts.index('direct_electron')] = electron_contrib
                chi += electron_contrib

            # indirect detection:
            # using Fermi Likelihood for combined gamma spectrum (only SM channels and relative SM xsection for PPPC sepctra)
            if obs == 'indirect' and self.maddm_run.mode['indirect']:
                if likelihood != '':
                    logger.warning("Likelihood for indirect detection (continuum spectrum) can't be specified, because it is taken from the Fermi-LAT searches in dSph.")
                indirect_contrib = results['like_nonth']
                # add to cube
                cube[ndim_obs+self.likelihood_parts.index('indirect')] = indirect_contrib
                chi += indirect_contrib

                
                '''
                id_vel = self.maddm_run.maddm_card['vave_indirect']

                for channel in [k for k in results.keys() if k.startswith('taacsID#')]:

                        channel = channel.split('#')[1]
                        finalstate = channel.split('_')[1]

                        BR = sigmavID[channel]/sigmavID['tot']
                        if finalstate in self.maddm_run.limits._allowed_final_states:
                            if self.maddm_run.limits._id_limit_vel[finalstate] == id_vel\
                                    and self.maddm_run.limits._id_limit_sigv:

                                if likelihood=='half_gauss':
                                    if sigmavID[channel] > self.maddm_run.limits.ID_max(mdm,finalstate)/max(BR, 1e-10):
                                        chi += -0.5*pow(np.log10(self.maddm_run.limits.ID_max(mdm,finalstate)\
                                                             /(max(BR, 1e-10)*sigmavID[channel])),2)/pow(0.01,2)
                                elif likelihood=='gaussian':
                                    chi +=  -0.5*pow(self.maddm_run.limits._sigma_ID[finalstate] - self.maddm_run.limits.sigma_SDn,2)\
                                                /pow(self.maddm_run.limits._sigma_ID_width[finalstate],2)
                                elif likelihood =='user':
                                    #
                                    # HERE ADD YOUR OWN LOG LIKELIHOOD FOR ID
                                    #
                                    chi +=0
                                elif likelihood == '':
                                    chi+=0
                            else:
                                logger.warning('Omitting the likelihood contribution for channel %s.' % finalstate)
                                logger.warning('The limit is not set or velocities mismatch!')
                        else:
                            logger.warning('No limit for channel %s. Omitting the likelihood contribution.' % finalstate)
                  '''

            if obs == 'spectral' and self.maddm_run.mode['spectral']:
                if likelihood != '':
                    logger.warning("Likelihood for indirect detection (line spectrum) can't be specified, because it is taken from the Fermi-LAT 2015 searches in the Galactic Centre.")
                # find the most constraining peak: -2log(L) higher, but exclude -1 (not computed or out of range peaks)
                like_peaks = [v for k, v in (results).items() if k.startswith(self.line_experiment + 'like') and v != -1.]
                spectral_contrib = max(like_peaks) if len(like_peaks) != 0 else 0.
                # add to cube
                cube[ndim_obs+self.likelihood_parts.index('spectral')] = spectral_contrib
                chi += spectral_contrib

                
        #Print the counter on the screen

        if self.counter % 100 ==0:
            toprint = 'Scanned over %i points.' % self.counter
            logger.info(toprint)
        self.counter += 1

        return chi
