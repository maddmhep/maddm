"""
===========================
Direct Detection Tutorial
===========================

Compute direct detection signal and limits for both **nuclear** and **electronic** recoils.

------------------------------------------------------------
1. Nuclear Recoils with RAPIDD and LZ/PICO-60/XENONnT limits
------------------------------------------------------------

For nuclear recoil interactions, MadDM compares the model with the upper limits from **LZ 2024**, **PICO-60**, **XENONnT
(2025)** and **XENONnT (2026)** (the light-DM searches, 3 - 12 and 3 - 8 GeV) (and, with
``xlzd_limits`` in the ``maddm_card.dat``, with the projected XLZD sensitivity), and uses the
`RAPIDD <https://github.com/cheekyparticle/RAPIDD_for_DM>`_ module to evaluate the differential recoil spectra.

The limits are published for reference models (an isoscalar SI coupling, SD couplings to neutrons only or to protons
only), while a model couples to protons and neutrons, whose amplitudes interfere in the nucleus. MadDM therefore shows the
four cross sections **of the model** (``SigmaN_SI_p``, ``SigmaN_SI_n``, ``SigmaN_SD_p``, ``SigmaN_SD_n``) and, next to each
one, the limit of each experiment **rescaled to the model**: the limit the experiment would have published on that cross
section for a model with the same coupling ratios. For each experiment RAPIDD computes one ratio
:math:`R = N_{\\rm model}/N_{\\rm ref}(\\sigma_{\\rm lim})`, the expected signal of the full model (SI and SD couplings, protons
and neutrons, chiral EFT structure factors with their two-body currents) over the signal of the reference model of the
published limit at the limit, computed with the inputs of the collaboration (signal model, responses, halo and efficiency,
precomputed in RAPIDD tables): the model is excluded if :math:`R > 1`, and the rescaled limit on each cross section is
:math:`\\sigma/R`. Comparing the proton and neutron cross sections directly with the published limits would ignore the
interference: it can exclude models whose xenon signal cancels, or (for SI couplings to protons only) be too aggressive by
:math:`(A/Z)^2 \\simeq 6`, because the SI limit is isoscalar. See the direct detection section of the documentation for the
details and the limits of validity (the rescaling is exact when the spectrum has the same shape as the reference one).


Example with a simplified scalar-mediated DM model
--------------------------------------------------

First, import the model and define the dark matter particle. Generally, for DMsimp models, you can choose between Xr (real scalar DM), Xc (complex scalar DM)
and Xd (Dirac spinor DM):

.. code-block:: text

    MadDM> import model DMsimp_s_spin0
    MadDM> define darkmatter xd

Then, generate the direct detection processes with:

.. code-block:: text

    MadDM> generate direct

At this point, you can set the parameter values of the model, stored in ``param_card_orig.dat``, by pressing 1, but this can also be done when launching the process.
Next, create the process folder. In this case, we call it ``DD_NR_spin0``, but you can choose any name you like. Then launch the process:

.. code-block:: text

    MadDM> output DD_NR_spin0
    MadDM> launch DD_NR_spin0

Select to run the ``direct_nucleon`` module (but it should be already ON) by entering:

.. code-block:: text

    MadDM> direct_nucleon = ON

If your model has both DM-nucleon and DM-electron interactions, you can set both ``direct_nucleon`` and ``direct_electron`` modules to ON,
and you will receive results for both types of interactions considered separately.

You can set the model parameters in the ``param_card.dat`` by pressing 7, or by editing the file directly in the process folder (in this case ``DD_NR_spin0/Cards/param_card.dat``).

You can set the MadDM parameters (such as the halo parameters, the targets and much more) in the ``maddm_card.dat`` by pressing 8,
or by editing the file directly in the process folder (in this case ``DD_NR_spin0/Cards/maddm_card.dat``).

Recoil spectra and targets
--------------------------

The direct detection rates are always computed: the ratios R need the rates of the model, and the XENON10 and XENON1T
results the xenon DM-electron rates.
The targets whose recoil spectra are written are chosen in the ``maddm_card.dat`` (comma-separated lists, one column per
target in the output files):

.. code-block:: text

    MadDM> set direct_nucleon_targets xe, ge, ar, f
    MadDM> set direct_electron_targets xe, ar, si

DM-nucleon scattering supports xenon (``xe``), germanium (``ge``), argon (``ar``) and fluorine (``f``); DM-electron
scattering supports xenon, argon and silicon (``si``, crystal response of QCDark2, in its own files). Both lists are ``xe`` by
default. Argon has no spin-dependent rate (no nuclear spin);
fluorine is the target of the PICO-60 bubble chamber (C\\ :sub:`3`\\ F\\ :sub:`8`) and is dominated by the proton spin.
The targets of the published limits and of the neutrino fogs are always computed, also when they are not written. You can
also compute the annual modulation of the rates (``set direct_modulation True``, see below).

Once you are all set, you can run the process by pressing Enter. This module will first evaluate the DM-nucleon cross sections and the
ratios R of LZ 2024, PICO-60, XENONnT (2025) and XENONnT (2026), with the limits rescaled to the model.
Next, it will use RAPIDD to save the differential nuclear recoil rates.
After running the above commands, the output will look like:

.. code-block:: text

    INFO: MadDM Results
    INFO: Local Galactic halo (SHM): rho = 0.3 GeV/cm^3, vMP = 238 km/s, vescape = 544 km/s
    INFO:
    ****** Direct detection (DM-nucleon):
    INFO: Cross section [cm^2]       Model (All DM)         LZ 2024 ul   PICO-60 ul  XENONnT 2025 ul
    INFO:   SigmaN_SI_p              6.16e-48  ALLOWED        6.22e-47     8.27e-44         1.40e-46
    INFO:   SigmaN_SI_n              6.14e-48  ALLOWED        6.20e-47     8.25e-44         1.39e-46
    INFO:   SigmaN_SD_p              0.00e+00                      n/a          n/a              n/a
    INFO:   SigmaN_SD_n              0.00e+00                      n/a          n/a              n/a
    INFO:
    INFO:                                                      LZ 2024      PICO-60     XENONnT 2025
    INFO: R_DD = expected signal / signal at 90% CL           9.90e-02     7.45e-05         4.42e-02
    INFO:
    INFO:   ul: published 90% CL limits rescaled to the model:
    INFO:     - a model is excluded if R_DD > 1 for at least one experiment
    INFO:     - n/a = cross section is 0;
    INFO:     - no limit = mass outside the limit table or no reference signal.
    INFO:   XENONnT 2026: not shown, no limit at this DM mass (limits at 3 - 8 GeV; see MadDM_results.txt).
    INFO:
    INFO: Neutrino fog (xenon): reference boundary, NOT an exclusion limit.
    INFO:   Sigma_fog [cm^2] taken from https://github.com/cajohare/NeutrinoFog
    INFO:     SigmaN_fog_SI   = 4.33e-48
    INFO:     SigmaN_fog_SD_p = 1.95e-40
    INFO:     SigmaN_fog_SD_n = 1.06e-42
    INFO:
    INFO:   Exp. signal / signal at Sigma_fog       Model (All DM)
    INFO:   R_fog_Xe                                1.51e+00  WITHIN REACH
    INFO:
    INFO: Recoil spectra: dRdE_nucleon.dat in /Users/yourname/yourprocessfolder/DD_NR_spin0/output/run_01
    INFO:
    INFO: Results written in: /Users/yourname/yourprocessfolder/DD_NR_spin0/output/run_01/MadDM_results.txt
    quit

where ``Model (All DM)`` refers to the DM-nucleon cross sections in case the DM particle contributes to the entire dark matter density of the universe
(default model parameters, with a DM mass of 10 GeV).
Each cross section of the model (always all four; with a thermal fraction xsi < 1 also a ``Model (Thermal)`` column, xsi
times ``Model (All DM)``) is compared with the limit of each experiment rescaled to the model (``ul`` = sigma / R, with
R = expected signal of the model / signal of the published limit at its 90% CL value, shown below the table): ``EXCLUDED`` if it is above at
least one of them, ``ALLOWED`` if it is below all of them (no verdict for a zero cross section). LZ publishes SI,
SD-neutron and SD-proton limits from the same data: R uses the limit whose reference model is closest to the signal of the
model, here SI. PICO-60 (fluorine) gets the same treatment with its SD-proton limit, so it also constrains this SI-only
model, through its SI signal on fluorine. XENONnT (2025) (3 - 12 GeV) and XENONnT (2026) (S2-only, 3 - 8 GeV) publish SI
and SD-neutron limits (an SD-proton model uses the SD-neutron one); they have no limit outside these masses and are then
not shown on screen: here XENONnT (2026) is left out, and both are always in ``MadDM_results.txt``. Since sigma > sigma / R
means R > 1, all the nonzero cross sections get the same verdict.
Here f_n is close to f_p, so the rescaled LZ limits are close to the published isoscalar limit (6.48e-47 at 10 GeV); the SD
cross sections are zero and have no rescaled limit (``n/a``). With ``xlzd_limits`` the XLZD projection is added as a further
column of limits, which does not enter the verdicts.
The xenon neutrino fog is a reference boundary, not an exclusion limit. ``DD_limits.pdf`` in the run folder shows each of the
four cross sections of the run against the rescaled limits (and the neutrino fog rescaled in the same way) as a function of
the DM mass, with the couplings of the point held fixed; ``MadDM_results.txt`` contains the same numbers (``R_DD_LZ``,
``R_DD_PICO``, ``R_DD_XENONnT_2025``, ``R_DD_XENONnT_2026`` and the table, -1 for no limit and -2 for n/a).

Results
-------

The results of each run will be stored inside the process folder you created, whose path is shown in the last line of the output.
Each time you launch the same process, MadDM creates a new folder ``output/run_XX`` within the process folder.

In this folder, you will find the cross sections in a file named ``MadDM_results.txt``.

You can also find the differential recoil rates in the ``dRdE_nucleon.dat`` file, which contains the differential recoil spectra vs energy
for DM-nucleon interactions, one column per target chosen with ``direct_nucleon_targets`` in the ``maddm_card.dat``
(one or more of ``xe``, ``ge``, ``ar``, ``f``; default ``xe``). The spectra are computed with the chiral EFT structure factors
(``dd_nuclear_responses = chiral_eft``, the default; ``nreft`` gives the one-body NREFT responses with the
:math:`\\mathcal O_1` and :math:`\\mathcal O_4` couplings only). The file used below was produced with ``set direct_nucleon_targets xe, ge, ar``.
Below is an example of how to plot the differential rates:
"""
# sphinx_gallery_thumbnail_path = '_static/thumbnail/plot_direct_detection_thumb.png'
# %%
import matplotlib.pyplot as plt
import numpy as np

def plot_dd_rates(dd_file):
    """
    Plots the direct detection rates of all the targets in dRdE_nucleon.dat.

    Parameters:
    dd_file (str): Path to the dRdE_nucleon.dat file.
    """
    # the header gives the targets: E_R [keV] drde_<target> [events/kg/day/keV] ...
    with open(dd_file) as file:
        targets = [name[len('drde_'):] for name in file.readline().split() if name.startswith('drde_')]
    data = np.loadtxt(dd_file)

    # Plotting
    plt.figure(figsize=(10, 6))
    for i, target in enumerate(targets):
        rates = data[:, i + 1]
        mask = rates > 0  # the rate vanishes above the kinematic endpoint of each target
        plt.plot(data[mask, 0], rates[mask], label=target)
    plt.xlabel('Recoil Energy $E_R$ [keV]')
    plt.ylabel('dR/dE [$\\mathrm{events / kg / day / keV}$]')
    plt.title('DD nucleon Differential Rates')
    plt.yscale('log')  # y-axis in log scale
    plt.legend()
    plt.show()

plot_dd_rates('./plot_data/dRdE_nucleon.dat')

# %%
# Annual modulation of the rates
# ------------------------------
#
# The rates above use the annual-average halo, with the Earth velocity vector of March 9 (Eq. 12 of
# `arXiv:2105.00599 <https://arxiv.org/abs/2105.00599>`_). Since the Earth moves around the Sun, the DM velocity
# distribution seen by the detector changes during the year, and so do the SI and SD rates. To compute this annual
# modulation, set ``direct_modulation`` to ``True`` in the ``maddm_card.dat`` (press 8, or use ``set``) before running:
#
# .. code-block:: text
#
#     MadDM> launch DD_NR_spin0
#     MadDM> direct_nucleon = ON
#     MadDM> set direct_nucleon_targets xe, ge, ar
#     MadDM> set direct_modulation True
#     MadDM> set day_bins 24
#
# The year (365.24 days) is divided in ``day_bins`` bins (default 12) of width :math:`\Delta t = 365.24/N_\mathrm{bins}`
# days, and RAPIDD computes the halo and the recoil spectrum of each target at the bin centers
# :math:`t_i = (i + 1/2)\,\Delta t`, in days since March 22. The Earth velocity has modulus ``vEarth_mod`` (29.8 km/s
# by default) and the time-dependent direction of Eq. 11 of arXiv:2105.00599; ``vMP``, ``vescape``, ``vSun_*`` and
# ``rhoDM`` are those of the card, as for the annual-average rates. Each bin needs its own halo table, so the run is
# slower for many bins. The ratios R and the
# rescaled limits do not change (they always use the annual-average halo).
#
# The run folder then also contains:
#
# * ``dRdt_nucleon.dat``: :math:`t_i` [days since March 22], :math:`\Delta t` [days] and, for each target,
#   ``R_<target>`` :math:`= \Delta t \int \frac{dR}{dE}(t_i)\, dE` [events/kg per time bin]. The integral covers the
#   whole energy grid of ``dRdE_nucleon.dat`` (0.01-40 keV), without threshold or efficiency;
# * ``dRdE_modul_avg_nucleon.dat``: :math:`E_R` [keV] and, for each target, the spectrum averaged over the year
#   ``drde_<target>_avg`` [events/kg/day/keV] (times 365.24 days: the spectrum integrated over the year).
#   The averaged spectrum is close to the one of ``dRdE_nucleon.dat`` (here the total rates agree within 0.3%), except
#   in the tail near the kinematic endpoint, which depends on the maximal DM velocity in the detector frame and is
#   therefore set by the fastest time bins.
#
# The same flag gives the modulation of the DM-electron rates (``direct_electron``, see below), in
# ``dRdt_electron.dat`` (one column per target, silicon included) and ``dRdE_modul_avg_electron.dat``
# (silicon, on its own energy grid: ``dRdE_modul_avg_electron_Si.dat``), with the same format.
#
# The files used below were produced with the commands above (default model parameters, 10 GeV DM).
# The rate of each time bin is fitted with :math:`R(t) = S_0 + S_m \cos[2\pi (t - t_\mathrm{max})/T]`, with
# :math:`T` = 1 year, which gives the modulated fraction :math:`S_m/S_0` and the date of the maximum:

import datetime

import matplotlib.pyplot as plt
import numpy as np

YEAR_DAYS = 365.24
T0_DATE = datetime.date(2018, 3, 22)  # t = 0 of dRdt_*.dat


def plot_dd_modulation(rate_file):
    """
    Plots the relative annual modulation of the rate of each target in dRdt_nucleon.dat
    (or dRdt_electron.dat) and fits it with S0 + Sm cos(2 pi (t - t_max)/year).

    Parameters:
    rate_file (str): Path to the dRdt_*.dat file.
    """
    # header: t [days since 22-03-2018] dt [days] R_<target> [events/kg/dt] ...
    with open(rate_file) as file:
        targets = [name[len('R_'):] for name in file.readline().split() if name.startswith('R_')]
    data = np.loadtxt(rate_file, ndmin=2)
    t, dt = data[:, 0], data[:, 1]

    omega = 2 * np.pi / YEAR_DAYS
    t_fine = np.linspace(0, YEAR_DAYS, 400)
    plt.figure(figsize=(10, 6))
    for i, target in enumerate(targets):
        rate = data[:, i + 2] / dt  # events/kg/day in each time bin
        # linear least squares: S0 + a cos(omega t) + b sin(omega t), with Sm = hypot(a, b)
        basis = np.column_stack([np.ones_like(t), np.cos(omega * t), np.sin(omega * t)])
        S0, a, b = np.linalg.lstsq(basis, rate, rcond=None)[0]
        Sm, t_max = np.hypot(a, b), (np.arctan2(b, a) / omega) % YEAR_DAYS
        date_max = T0_DATE + datetime.timedelta(days=float(t_max))
        print(f'{target}: S0 = {S0:.3e} events/kg/day, Sm/S0 = {100 * Sm / S0:.2f} %, '
              f'maximum on {date_max:%B} {date_max.day}')
        line, = plt.plot(t, 100 * (rate / S0 - 1), 'o', label=target)
        plt.plot(t_fine, 100 * Sm / S0 * np.cos(omega * (t_fine - t_max)), color=line.get_color())

    # first day of each month on the time axis
    months = [datetime.date(2018 + (3 + m) // 12, (3 + m) % 12 + 1, 1) for m in range(12)]
    plt.xticks([(m - T0_DATE).days for m in months], [f'{m:%b}' for m in months])
    plt.axhline(0, color='gray', linewidth=0.8)
    plt.xlabel('Date (time bins of dRdt_nucleon.dat)')
    plt.ylabel('$R(t)/S_0 - 1$ [%]')
    plt.title('Annual modulation of the DM-nucleus rates')
    plt.legend()
    plt.show()

plot_dd_modulation('./plot_data/dRdt_nucleon.dat')

# %%
# The rate peaks at the beginning of June, when the Earth velocity is aligned with the one of the Sun, and the modulated
# fraction is a few percent for this light DM. The spectrum averaged over the year of ``dRdE_modul_avg_nucleon.dat``,
# times 365.24 days, gives the expected number of events of an exposure in kg yr, for instance above an energy threshold:

def events_per_exposure(spectrum_file, threshold_keV=1.0, exposure_kg_yr=1.0e3):
    """
    Number of events above threshold_keV for an exposure in kg yr, from the drde_<target>_avg columns
    of dRdE_modul_avg_nucleon.dat (or dRdE_modul_avg_electron.dat), without efficiency.
    """
    # header: E [keV] drde_<target>_avg [events/kg/day/keV] ...
    with open(spectrum_file) as file:
        names = file.readline().split()[1:]
    targets = [name[len('drde_'):-len('_avg')] for name in names if name.startswith('drde_')]
    data = np.loadtxt(spectrum_file)
    energy = data[:, 0]
    above = energy >= threshold_keV
    for k, target in enumerate(targets):
        spectrum, e = data[above, k + 1] * 365.24, energy[above]  # events/kg/yr/keV
        n_events = exposure_kg_yr * np.sum(np.diff(e) * (spectrum[1:] + spectrum[:-1]) / 2)  # trapezoidal rule
        print(f'{target}: {n_events:.3e} events above {threshold_keV} keV in {exposure_kg_yr:g} kg yr')

events_per_exposure('./plot_data/dRdE_modul_avg_nucleon.dat', threshold_keV=1.0, exposure_kg_yr=1.0e3)

# %%
# ------------------------------------------------------------
# 2. Electronic Recoils with XENONnT (2026) and XENON10 limits
# ------------------------------------------------------------
#
# MadDM also supports **electronic recoil** constraints: the reference DM-electron cross section is compared with the
# **XENONnT (2026)** S2-only upper limit and with the **XENON10** S2-only data. These are particularly relevant for models with sub-GeV DM that interact with electrons.
# With this module you can compute the DM-electron recoil rates and constrain the Lagrangian parameters, or the cross section.
#
# Example with a simplified scalar-mediated DM model
# --------------------------------------------------
#
# First, import the model and define the dark matter particle. Generally, for DMsimp models, you can choose between Xr (real scalar DM), Xc (complex scalar DM)
# and Xd (Dirac spinor DM). Then, generate the direct detection processes with:
#
# .. code-block:: text
#
#     MadDM> import model eDMsimp_s_spin0
#     MadDM> define darkmatter xd
#     MadDM> generate direct
#
# At this point, you can set the parameter values of the model, stored in ``param_card_orig.dat``, by pressing 1, but this can also be done when launching the process.
# Next, create the process folder. In this case, we call it ``DD_ER_spin0``, but you can choose any name you like. Then launch the process:
#
# .. code-block:: text
#
#     MadDM> output DD_ER_spin0
#     MadDM> launch DD_ER_spin0
#
# Select to run the ``direct_electron`` module (but it should be already ON) by entering:
#
# .. code-block:: text
#
#     MadDM> direct_electron = ON
#
# If your model has both DM-nucleon and DM-electron interactions, you can set both ``direct_nucleon`` and ``direct_electron`` modules to ON,
# and you will receive results for both types of interactions considered separately.
#
# You can set the model parameters in the ``param_card.dat`` by pressing 7, or by editing the file directly in the process folder (in this case ``DD_ER_spin0/Cards/param_card.dat``).
#
# You can set the MadDM parameters (such as the halo parameters, the targets and much more) in the ``maddm_card.dat`` by pressing 8,
# or by editing the file directly in the process folder (in this case ``DD_ER_spin0/Cards/maddm_card.dat``).
#
# Note that in the ``direct_electron`` module, if the DM particle has a mass above 10 GeV, it will be ignored by default,
# since above 10 GeV nuclear-recoil experiments are more sensitive than DM-electron searches.
# To change this behavior, set ``direct_electron_mode`` to ``always`` in the ``maddm_card.dat`` file, which you can do by pressing 8 after launching the process.
#
# Once you are all set, you can run the process by pressing Enter. This module will compute the reference cross section :math:`\bar\sigma_e`
# and compare it with the published heavy-mediator limits of XENONnT (2026), DAMIC-M and DarkSide-50 (in their mass range) and with the same
# limits rescaled to the model (*), :math:`\bar\sigma_e/R`, with :math:`R = N_{\rm model}/N_{\rm ref}(\sigma_{\rm lim})` the expected signal of
# the model (its rates with the RAPIDD responses and the halo of the card) over the signal of the reference model of the collaboration
# at the limit, in the signal window of each experiment; it will also compute the DM-electron recoil rates and compare them with the
# XENON10 and XENON1T S2-only data.
# Here we also ask for the silicon rates, with ``set direct_electron_targets xe, ar, si``.
#
# After running the above commands, the output will look like:
#
# .. code-block:: text
#
#     INFO: MadDM Results
#     INFO: Local Galactic halo (SHM): rho = 0.3 GeV/cm^3, vMP = 238 km/s, vescape = 544 km/s
#     INFO:
#     ****** Direct detection (DM-electron):
#     INFO: Cross section [cm^2]        Model (All DM)       Upper limit
#     INFO:   Sigma_e_XENONnT_2026      3.23e-43  ALLOWED       1.54e-41
#     INFO:   Sigma_e_XENONnT_2026 (*)  3.23e-43  ALLOWED       3.07e-41
#     INFO:   Sigma_e_DAMIC-M           3.23e-43  ALLOWED       1.59e-37
#     INFO:   Sigma_e_DAMIC-M (*)       3.23e-43  ALLOWED       2.02e-37
#     INFO:   Sigma_e_DarkSide-50       3.23e-43  ALLOWED       2.73e-39
#     INFO:   Sigma_e_DarkSide-50 (*)   3.23e-43  ALLOWED       2.73e-39
#     INFO:   Sigma_e_XENON10 (**)      3.23e-43  ALLOWED       4.73e-38
#     INFO:   Sigma_e_XENON1T (**)      3.23e-43  ALLOWED       3.04e-40
#     INFO:
#     INFO:   (*)  = rescaled to the model: sigma_e/R_DD_e, R_DD_e = N_model/N_ref(sigma_lim); N_model from the rates of the model with the halo of the card, N_ref from the inputs of the collaboration (responses, halo, efficiency)
#     INFO:   (**) = from the recoil spectrum of the model and the S2-only data
#     INFO:
#     INFO: Neutrino fog (xenon, silicon, argon): reference boundary, NOT an exclusion limit.
#     INFO:   Sigma_fog [cm^2] taken from https://github.com/cajohare/DirectDetectionPlots
#     INFO:     Sigma_e_fog_Xe = 2.88e-42
#     INFO:     Sigma_e_fog_Si = 1.57e-43
#     INFO:     Sigma_e_fog_Ar = 3.70e-42
#     INFO:
#     INFO:   Exp. signal / signal at Sigma_fog       Model (All DM)
#     INFO:   R_fog_e_Xe                              6.68e-02  BELOW THE FOG
#     INFO:   R_fog_e_Si                              1.67e+00  WITHIN REACH
#     INFO:   R_fog_e_Ar                              8.74e-02  BELOW THE FOG
#     INFO:
#     INFO: Recoil spectra: dRdE_electron.dat, dRdne_electron_XENON10.dat, dRdS2_electron_XENON10.dat, dRdS2_electron_XENON1T.dat, dRdE_electron_Si.dat, dRdQ_electron_Si.dat in /Users/yourname/yourprocessfolder/DD_ER_spin0/output/run_01
#     INFO:
#     INFO: Results written in: /Users/yourname/yourprocessfolder/DD_ER_spin0/output/run_01/MadDM_results.txt
#
# where ``Model (All DM)`` refers to the reference DM-electron cross section in case the DM particle contributes to the entire dark matter density of the universe,
# ``ALLOWED`` indicates that the model is consistent with the corresponding upper limit, shown in the last column. The published and rescaled
# limits of XENONnT (2026), DAMIC-M and DarkSide-50 are two conventions for the same data: the rescaled ones compare the expected signal of the model
# (RAPIDD responses, halo of the card) with the signal of the reference model of the collaboration (XENONnT: the ionization form factors of
# Essig et al., with efficiency 1 because the ER signal efficiency has not been reported yet; DAMIC-M: QCDark1; DarkSide-50: the same argon
# responses as RAPIDD, so with the default SHM the two coincide). The ratios ``R_DD_e_<experiment>`` are in ``MadDM_results.txt``. The XENON10 limit is the cross section
# for which the p-value of the most constraining S2 bin falls below 0.1; the p-value itself is written in ``MadDM_results.txt``.
# The XENON1T limit is defined in the same way from the XENON1T S2-only data (one region of interest per DM mass,
# with the published background); both p-values are written in ``MadDM_results.txt``.
# XENON10 and XENON1T are weaker than XENONnT (2026), DAMIC-M and DarkSide-50, but they are the only tests computed from the
# recoil spectrum of the model, valid for any operator; the other limits are published for sigma_e with a heavy mediator.
#
# Results
# -------
#
# The results of each run will be stored inside the process folder you created, whose path is shown in the last line of the output.
# Each time you launch the same process, MadDM creates a new folder ``output/run_XX`` within the process folder.
#
# In this folder, you will find the results, such as the cross section and p-values, in a file named ``MadDM_results.txt``.
#
# The raw output of the Fortran module of MadDM, such as the DM mass and the effective DM-electron couplings, is in the ``maddm.out`` file.
#
# You can also find the differential recoil spectra vs energy in ``dRdE_electron.dat``
# (for each atom of ``direct_electron_targets``, ``xe`` and/or ``ar``, the rate summed over the shells and then the rate of each shell)
# and, for Xenon, the rate vs the number of electrons with the XENON10 ionization model, before the S2 response, in ``dRdne_electron_XENON10.dat``
# (events per kg and day, total and per shell), and the number of events vs scintillation signal in ``dRdS2_electron_XENON10.dat`` and ``dRdS2_electron_XENON1T.dat``.
# The xenon, silicon and argon rates are always computed (they enter the ratios R); ``direct_electron_targets`` selects the files written.
# For silicon (``si``) the rate is in ``dRdE_electron_Si.dat``, versus the deposited energy (0.1 to 50 eV), and in ``dRdQ_electron_Si.dat``,
# per number of electron-hole pairs (Ramanathan-Kurinsky ionization probabilities at 100 K), the quantity measured by skipper-CCD
# experiments such as DAMIC-M and SENSEI.
# The files used below were produced with ``set direct_electron_targets xe, ar, si``.
# Below is an example of how to plot the differential rates and number of events vs scintillation signal for electronic recoils:

# %%
import numpy as np
import matplotlib.pyplot as plt

def plot_dRdE_er(file_path):
    """
    Read and plot the dR/dE spectrum (all shells) of each target in dRdE_electron.dat.

    Parameters:
    file_path (str): Path to the dRdE_electron.dat file.
    """
    # header: k [keV] E [keV] drde_<target> [events/kg/day/keV] ... drde_<target>_<shell> ...
    with open(file_path) as file:
        names = [name for name in file.readline().split() if name.startswith('drde_')]
    targets = [name[len('drde_'):] for name in names if '_' not in name[len('drde_'):]]
    data = np.loadtxt(file_path)

    # Plot (points with rate <= 0 are not shown on the log scale)
    plt.figure(figsize=(8, 5))
    for i, target in enumerate(targets):
        rates = data[:, 2 + i]
        mask = rates > 0
        plt.plot(data[mask, 1], rates[mask], linestyle='-', label='dR/dE ' + target)
    plt.yscale('log')
    plt.xlabel("Recoil Energy (keV)")
    plt.ylabel("dR/dE [events/kg/day/keV]")
    plt.title("Differential Recoil Rate")
    plt.legend()
    plt.show()

plot_dRdE_er('./plot_data/dRdE_electron.dat')

# %%
# Plot the number of events vs scintillation signal for Electronic Recoils
import numpy as np
import matplotlib.pyplot as plt

def plot_dRdS2_er(xenon10_file, xenon1t_file):
    """
    Read and plot the dN/dS2 spectra (second column) from the XENON10 and XENON1T files.
    """
    plt.figure(figsize=(8, 5))
    for path, label, color in ((xenon10_file, 'Xenon10', 'red'), (xenon1t_file, 'Xenon1T', 'blue')):
        s2, rates = np.loadtxt(path, usecols=(0, 1)).T
        mask = rates > 0
        plt.plot(s2[mask], rates[mask], linestyle='-', color=color, label=label)
    plt.yscale('log')
    plt.xlabel("S2")
    plt.ylabel("dN/dS2 [events]")
    plt.xlim(14, 271)
    plt.title("Differential Rate vs S2")
    plt.legend()
    plt.show()

plot_dRdS2_er("./plot_data/dRdS2_electron_XENON10.dat", "./plot_data/dRdS2_electron_XENON1T.dat")

# %%
# Plot the silicon rates: dR/dDelta E and the rate per number of electron-hole pairs
import numpy as np
import matplotlib.pyplot as plt

def plot_silicon(drde_file, drdq_file):
    """
    Read and plot dR/dDelta E (dRdE_electron_Si.dat) and dR/dQ (dRdQ_electron_Si.dat) of silicon.
    """
    E_keV, drde = np.loadtxt(drde_file, unpack=True)
    Q, drdq = np.loadtxt(drdq_file, unpack=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
    mask = drde > 0
    ax1.plot(E_keV[mask] * 1e3, drde[mask])
    ax1.set_yscale('log')
    ax1.set_xlabel("Deposited energy $\\Delta E$ (eV)")
    ax1.set_ylabel("dR/d$\\Delta E$ [events/kg/day/keV]")
    ax1.set_title("Silicon (QCDark2, RPA screening)")
    ax2.step(Q, drdq, where='mid')
    ax2.set_yscale('log')
    ax2.set_xlabel("Electron-hole pairs Q")
    ax2.set_ylabel("dR/dQ [events/kg/day]")
    ax2.set_title("Rate per number of e-h pairs")
    plt.tight_layout()
    plt.show()

plot_silicon('./plot_data/dRdE_electron_Si.dat', './plot_data/dRdQ_electron_Si.dat')

# %%
# Heavy-mediator approximation
# ----------------------------
#
# MadDM computes the direct detection rates in the contact (heavy-mediator) approximation. When a t-channel mediator is lighter
# than about 5 times the typical momentum transfer (about 50 MeV for xenon nuclei, 37 keV for electrons), when there are several
# t-channel mediators, or when an s/u-channel mediator is nearly degenerate with DM plus the SM fermion, MadDM prints a warning,
# e.g. for the model above with ``set MY0 0.0001``:
#
# .. code-block:: text
#
#     WARNING: DM-electron scattering: the t-channel mediator y0 (54) (M = 0.0001 GeV) is lighter than 5 q_ref (q_ref = 3.73e-05 GeV):
#     the rates are overestimated by about (1 + q_ref^2/M^2)^2 = 1.3. MadDM uses the heavy-mediator (contact) approximation: its rates
#     and the comparison with the limits (all heavy-mediator) are unreliable; light mediators are not implemented.
#
# and records the flags ``dd_light_mediator_warning`` (DM-nucleon) and ``dd_e_light_mediator_warning`` (DM-electron) in
# ``MadDM_results.txt`` and in the scan output (0: no warning; see the documentation for the other values).

# %%
#Exiting MadDM
#=============
#
#.. code-block:: text
#
#    MadDM> quit