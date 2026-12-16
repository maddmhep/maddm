.. _indirect-detection:

Indirect detection
==================

MadDM uses the annihilation channels generated for the selected UFO model.
The same launch can also compute relic density and direct detection if the
corresponding processes were generated. See the
:doc:`indirect detection tutorial <tutorial_and_examples/plot_indirect_detection>`
for a complete worked setup.

Run modes and source spectra
----------------------------

In the launch menu, choose ``indirect = sigmav``, ``flux_source``, or
``flux_earth``. The first mode reports partial annihilation rates and
compares supported channels with pure-channel dwarf and antiproton
limits. The comparison tests each theoretical partial rate against its
own limit. A collection of those comparisons does not define a combined
limit on the model's branching mixture. Both rate settings use the
bundled references in ``ExpData``. The antiproton reference is
QUAINT-MED/NFW with the bundled QUAINT secondary. The selected local
density and particle/antiparticle normalization rescale that reference.
``Fermi_dSph_limits.json``, ``AMS02_pbar_limits.json`` and
``MadDM_results.txt`` contain the channel comparisons. The rate mode
does not run the GCE fit or generate continuum source and flux products.

``set fast`` selects inclusive two-body rates. When source spectra are
requested, MadDM interpolates the CosmiXs yields and combines them with
the partial rates. The published yields include the table's treatment of
off-shell weak-boson pairs. ``set precise`` uses MadEvent to calculate the
rates. With source spectra enabled, Pythia 8 or its VINCIA shower can
shower the generated final states, including explicit multibody or cascade
channels. Pythia's source antideuteron calculation uses the Argonne
wave-function prescription by default (``Main:methodDbar = 4``). The VINCIA settings follow the CosmiXs shower and hadronization
setup. The source spectra are particle yields per annihilation before
Galactic transport or solar modulation. Install the source spectra with
``install cosmixs`` and Pythia with ``install pythia8`` in MadDM as needed.
The Python dependency choice is shown on the main interface before Pythia8,
with no answer timeout. Choosing manual setup leaves diagram generation
available and defers the installer. ``install py_requirements`` can be used
explicitly at any time.
Numerical velocity reweighting uses F2PY with the Python environment that
launches MadDM. On Python 3.12 and later, install Meson and Ninja for this
build.

Both flux modes run the requested analyses and save their diagnostics.
``gce_fit`` enables the GCE fit and upper limit, ``pbar_limits`` the AMS-02
antiproton fit, ``dbar_events`` the antideuteron forecasts, and
``dwarf_limits`` the combined dwarf limit. The ``gce_plot``, ``pbar_plot``
and ``dbar_plot`` switches control the corresponding PDFs. Use
``save_output = all`` to retain all available per-point results, tables and
plots. ``spectra`` retains the same products except for the per-run pbar,
Dbar and GCE comparison PDFs. ``off`` keeps ``MadDM_results.txt``, the
available JSON results and the Milky Way velocity files for each point.
All three levels retain every completed run's directory and the scan
summary. With a Pythia shower, ``Main:methodDbar = 10`` and either ``all``
or ``spectra`` also write ``antideuteron_source_comparison.pdf``.

* With ``indirect=flux_source``, the antiproton likelihood and antideuteron
  forecasts use the CosmiXsPPPC interstellar tables. This also applies
  with ``set precise``. The generated shower spectra still provide the
  photon inputs for the precise dwarf and Galactic Center analyses.
* With ``indirect=flux_earth``, MadDM propagates the antiproton and
  antideuteron injection spectra selected by ``indirect_flux_source_method``.
  This means CosmiXs for fast and Pythia8 for precise by default. MadDM
  uses the propagated signals in the antiproton likelihood and the
  antideuteron forecasts. It also writes interstellar and top-of-atmosphere
  fluxes when the fits and forecasts are disabled. The shower spectral
  shape is evaluated at the continuum shower velocity and normalized to
  the Milky Way rates of the covered processes. For tabulated injection,
  each source channel is weighted by its Milky Way rate.

For the rate-only scan plots, the single curve for each experiment
represents the most stringent individual channel constraint on the
total model rate at fixed branching fractions. At each mass it is
:math:`\min_{f:B_f>0} [\langle\sigma v\rangle_{95,f}/B_f]` over
channels with a tabulated bound. The branching fractions use the dwarf
velocity for Fermi-LAT and the Milky Way rate calculation for AMS-02.
The spectrum modes use their fitted likelihood limits when available.

At a fixed speed, the ``madevent`` rate-only calculation uses a parton
survey without refining or writing an unweighted event sample.
For ``mw_velocity_model = halo`` the Galactic calculation uses one
survey per relative-speed node for each numerical process group
(``mw_shm_npts = 16`` by default). This cost is independent of the
configured Pythia sample size.

Dwarf spheroidal galaxies
-------------------------

When a photon source spectrum is available, MadDM constructs a combined
Fermi-LAT likelihood using the released dwarf likelihoods from
`arXiv:2311.04982 <https://arxiv.org/abs/2311.04982>`__. The combined
limit and the two model likelihoods use the same dwarf sample. In
inclusive mode, ``fermi_fast_dwarfs = top10`` (the default) selects the
ten largest nominal J factors. Set ``fermi_fast_dwarfs = all`` for the
full sample. Precise mode uses the full sample. The selected dwarf names
and result are saved to ``Fermi_dSph_limits.json``. The continuum dwarf
velocity (``vave_indirect_cont``, default :math:`2\times10^{-5}c`) and
the dwarf J factors are independent of the Milky Way halo settings.

Propagated antiprotons and antideuterons
----------------------------------------

Choose ``cr_propagation_scheme`` from ``BIG``, ``SLIM``, and ``QUAINT``,
``cr_propagation_set`` from ``MIN``, ``MED``, and ``MAX``, and
``cr_halo_profile`` from ``NFW``, ``Einasto``, and ``Burkert``. Defaults
are QUAINT, MED, and NFW.

For ``flux_earth``, the new ``Cards/propagation_card.dat`` has a section for
each of the nine benchmarks in Table 1 of
`arXiv:2606.10017 <https://arxiv.org/abs/2606.10017>`__. Set the family
and MIN/MED/MAX choice in ``maddm_card.dat``. The stock settings are
saved in ``Cards/propagation_card_default.dat``. For an existing run,
MadDM copies any legacy ``propagation_card.data`` edits into the active
``propagation_card.dat`` when it first creates that card. To use your own parameters,
set ``cr_propagation_scheme=USER`` and edit the ``[USER]`` section. Set
``base`` to a benchmark to inherit its defaults, or supply all required
parameters explicitly. Use ``secondary_scheme`` to pick a reference
interstellar background family for the USER setup. The background file
can also be set independently for antiprotons with
``pbar_secondary_file``. USER parameters act on the DM signal. The
secondary model retains the AMS-02 fit's normalization and rigidity tilt
and receives the same fitted Fisk potential as the signal.

Both nuclei share the semi-analytic Bessel expansion and energy solver
from the supplied reference codes, with species-specific masses, inelastic
rates and pion energy terms. The solver uses the reference scripts'
disk-loss conventions and high-mode integrals are evaluated without
hyperbolic-function overflow. MadDM also retains the reference antideuteron
output smoothing and its weak-reacceleration high-energy cutoff. For
antideuterons the solution uses total kinetic energy. The forecast and Earth flux conversion to energy per
nucleon include the corresponding flux Jacobian. The effective transport
parameters and the source method are recorded in the run diagnostics.

For runs using the pre-propagated tables, on first continuum process generation
(``generate indirect_detection`` or ``add process indirect_detection``),
MadDM downloads the two annihilation archives from
`CosmiXsPPPC <https://github.com/CosmiXsPPPC/CosmicRay-flux>`__
(`arXiv:2606.10017 <https://arxiv.org/abs/2606.10017>`__).
It verifies the decompressed contents against the checksums in
``ExpData/CR_flux_provenance.json`` and caches all 54 tables as
gzip-compressed text in ``ExpData/CR_flux``. The same tables are reused
for subsequent commands and launches. For an existing process directory,
or to retry a failed download, run ``install cosmixs_flux`` at the
main MadDM prompt.

At a fixed mass, MadDM interpolates the table in mass at fixed energy
nodes, forms the sum weighted by model branching fractions :math:`B_f`,
and rescales by :math:`\langle\sigma v\rangle/\langle\sigma v\rangle_{\rm ref}`
and :math:`[\rho_{\rm local}/\rho_{\rm ref}]^2`. The reference rate is
:math:`3\times10^{-26}\,\mathrm{cm^3\,s^{-1}}` and the reference local
density is :math:`0.4\,\mathrm{GeV\,cm^{-3}}`. The native tables
already contain the mass-squared and propagation dependence. The
``pbar_table_convention`` card setting states the reference source
normalization explicitly. For the default self-conjugate convention, a
symmetric particle/antiparticle model has half the flux at fixed total
density and rate. The model fractions include all positive channels;
unsupported channels are reported instead of being dropped and
renormalized. The table does not distinguish polarizations or
extrapolate outside its mass range.

The bundled interstellar secondary spectra are held fixed across
MIN/MED/MAX within each propagation family. Separate BIG, SLIM, and
QUAINT reference files are shipped for each species. For a live antiproton
fit, ``pbar_secondary_file`` can also select an explicit two-column
interstellar spectrum in GeV and flux per GeV, m², s and sr.

AMS-02 antiproton likelihood
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The fit uses the absolute antiproton flux from
`AMS-02 <https://ams02.space/publications/202102>`__ and evaluates the
model at the tabulated rigidity values. It uses the reported vertical
errors as diagonal Gaussian uncertainties. It does not incorporate
experimental covariance or propagate secondary-production cross-section
uncertainties. For examples of their effect, see
`Heisig, Korsmeier and Winkler <https://arxiv.org/abs/2005.04237>`__ and
`Korsmeier, Donato and Di Mauro <https://arxiv.org/abs/1802.03030>`__.

The secondary interstellar flux has a free multiplicative factor in
:math:`[0.8,1.2]` and an interstellar rigidity tilt
:math:`[R_{\rm IS}/R_{\rm pivot}]^{\delta}` with
:math:`-0.1\leq\delta\leq0.1`. The default pivot is 10 GV.
A force-field modulation potential is profiled jointly with these
parameters (default range 0--2 GV). The code applies the same potential to
the dark matter and secondary terms and uses the kinetic-energy to
rigidity Jacobian before comparison with the data. At each fixed
nonnegative signal rate it minimizes the chi-square over the nuisance
parameters. The one-sided 95% upper endpoint uses
:math:`\Delta\chi^2=2.7055` relative to the physical best fit. The
one-sided test statistic is zero below the best fit.

``AMS02_pbar_sigmav_UL95`` is the bound for the model's fixed mixture,
``AMS02_pbar_sigmav_best_fit`` is the data-preferred rate, and
``AMS02_pbar_sigmav_model`` is the rate from the UFO parameters. The
``q_upper_model`` and ``q_upper_model_thermal`` fields test the model
rate and the rate scaled by the square of its relic fraction,
respectively. They are test statistics, not p-values. When no fit can be
evaluated, the result carries an explicit status. The default
QUAINT-MED/NFW BR=1 limit curves in ``ExpData`` may be used in
``sigmav`` mode. Limits require either a valid mass node or two
adjacent valid nodes for interpolation.

Antideuteron forecasts
~~~~~~~~~~~~~~~~~~~~~~

MadDM converts the propagated spectrum to kinetic energy per nucleon
and applies force-field modulation. It uses the corresponding
antiproton model-point fit for the solar potential where available,
otherwise ``dbar_phi`` (default 0.7 GV). Following
`arXiv:2602.15132 <https://arxiv.org/abs/2602.15132>`__, the estimated
dark matter signal count in a window is

.. math::

   N = \frac{2}{\Phi_{\rm sens}\,[T_2-T_1]}
       \int_{T_1}^{T_2}\mathrm{d}T\,\Phi_{\bar d}^{\rm DM}[T].

The factor two reflects the two-event reference sensitivity. These are
sensitivity-based estimates; they do not fold the spectrum with a
detector response. The comparison shows the modulated secondary flux
separately; it is not added to the dark matter count.

.. list-table::
   :header-rows: 1

   * - Window
     - Kinetic energy [GeV/n]
     - Two-event flux sensitivity [m⁻² s⁻¹ sr⁻¹ (GeV/n)⁻¹]
   * - GAPS
     - 0.10--0.30
     - :math:`2\times10^{-6}`
   * - AMS-02 low
     - 0.18--0.70
     - :math:`8\times10^{-7}`
   * - AMS-02 high
     - 2.0--4.2
     - :math:`2\times10^{-7}`

The total AMS-02 count is the sum of its two windows.

Galactic Centre excess
----------------------

The prompt fit uses the standard 40° by 40° region and 0.5--1000 GeV
range of `arXiv:2605.22913 <https://arxiv.org/abs/2605.22913>`__. The
ROI-integrated SED is converted from MeV to GeV and divided by the
solid angle (about 0.478 sr) to obtain an ROI-mean intensity. For an
ROI-integrated model prediction, multiply the mean intensity by this
same solid angle. The geometry follows Eqs. 37--39 of
`arXiv:2508.02775 <https://arxiv.org/abs/2508.02775>`__:

.. math::

   \frac{\mathrm{d}\Phi_\gamma}{\mathrm{d}E} =
   \frac{r_\odot\rho_{\rm local}^2\overline J}{2\pi d_{\rm MD} m_\chi^2}
   \langle\sigma v\rangle
   \sum_f B_f\frac{\mathrm{d}N_{\gamma,f}}{\mathrm{d}E}.

The denominator uses :math:`d_{\rm MD}=4` for self-conjugate dark matter
and :math:`d_{\rm MD}=8` for symmetric particle/antiparticle dark matter.
``gce_jbar`` is a dimensionless ROI average and defaults to 120;
``gce_rsun_kpc`` defaults to 8.122 kpc. The charged-particle halo
selector does not change the GCE geometry automatically.

The fit varies a single nonnegative rate at fixed mass and branching
shape. For detected bins, the widths from the lower and upper
systematic envelopes are used as asymmetric diagonal errors.
Statistical errors are plotted separately. Upper-limit bins are shown
and checked in the output, but are not fit as Gaussian detections.
MadDM reports the best-fit rate, asymmetric
:math:`\Delta\chi^2=1` errors, and chi-square. The prompt calculation
does not include inverse-Compton or bremsstrahlung emission. The fast flux fit uses CosmiXs prompt yields weighted by Milky Way
rates. With Pythia or VINCIA, the fit uses the continuum shower photon
spectrum and the corresponding Milky Way rates.

Implementation and checks
-------------------------

``maddm_run_interface.py`` dispatches the run modes. The
``indirect/`` package contains the dwarf profiling, propagated-flux
selection, antiproton likelihood, antideuteron forecasts and GCE fit.
Run the offline regression suite from the MadDM source directory:

.. code-block:: bash

   python -m unittest discover -s tests -v
   python tests/tools/run_benchmarks.py --output /tmp/maddm-benchmarks

The suite uses small reference files in ``tests/fixtures/``.
Propagation checks that require the full tables are skipped if the cache
is empty. Run ``install cosmixs_flux`` first to include these checks and
to run the benchmark script.
Optional integration checks require a generated MadGraph run or a
locally built Pythia or RAPIDD library. See the test skip messages and
``python tests/tools/run_shower_regressions.py --help`` for the inputs.

.. _old-process-directories:

Process directories created by older versions
---------------------------------------------

If an old process directory lacks the current Galactic rate driver, repeat
the model and process generation commands in the updated MadDM installation
and use ``output new_process``. Copy your input cards from the old
directory's ``Cards/`` directory before launching the new process. Current
exports include the required Fortran sources, makefiles and shower code;
launch does not rewrite those files in old process directories.
