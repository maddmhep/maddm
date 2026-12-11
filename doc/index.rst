==============================
Welcome to MadDM documentation
==============================

MadDM is a numerical tool designed to compute dark matter relic abundance, dark matter nucleus scattering rates, and dark matter indirect detection predictions in a generic model. Based on the existing MadGraph architecture, MadDM is easily integrable into any MadGraph collider study. The tool features a simple Python interface, maintaining the user-friendliness characteristic of MadGraph without sacrificing functionality.

Install MadDM
=============

**MadDM** is a plugin for ``MG5_aMC@NLO`` and for ``MadGraph7`` (**MadGraph**).

Requirements
------------

- One of the following MadGraph versions:

  - `MG5_aMC@NLO <https://launchpad.net/mg5amcnlo/+download>`__ v3.8.x, with Python 3.10 or higher;
  - `MadGraph7 <https://github.com/MadGraphTeam/MadGraph7/releases>`__ v0.2.x, with Python 3.12 or higher.

- Python packages: `numpy <https://numpy.org/>`__ 2.0 or later, `scipy <https://scipy.org/>`__ 1.13 or later and `matplotlib <https://matplotlib.org/>`__ 3.8.4 or later.
  Numerical calculations require them; model import, definitions, diagram generation and process export do not.
  Use ``install py_requirements`` at the MadDM prompt to install them, together with Meson and Ninja, in the Python environment running MadGraph.
  MadDM uses Conda only for a Conda-managed interpreter, otherwise pip through the running Python; neither is needed if you install the packages yourself.
  pip cannot install packages in a Python managed by the operating system (for example the system Python of Debian or Ubuntu): create and activate a virtual environment (``python3 -m venv ~/maddm-env``, ``source ~/maddm-env/bin/activate``) and start MadGraph from it.
  For indirect detection, the installation choice is shown before the Pythia 8 setup, without an answer timeout; other numerical launches are checked at the main prompt, and missing packages give an actionable message.
- A Fortran compiler and ``make`` for the generated processes, and ``unzip``, which MadGraph uses to import models from the FeynRules database (for example ``import model DMsimp_s_spin1``).
- Optional: `PyMultiNest <https://johannesbuchner.github.io/PyMultiNest/>`__ with the MultiNest library for nested-sampling scans.

Further tools are installed on demand (see `Third-party packages`_ below):

- Pythia 8 needs a C++ compiler, ``make`` and ``rsync``. MadDM builds ``zlib`` 1.3.2 from a verified archive in ``HEPTools/zlib`` and links Pythia 8 against it; ``install zlib`` builds it alone.
- `RAPIDD <https://github.com/cheekyparticle/RAPIDD_for_DM>`__, used for nuclear and electron recoils, needs CMake 3.13+, a C/C++ toolchain and GNU GSL (and Git, only to check it out in a clone made without ``--recursive``).
  When CMake is missing or older, MadDM offers to install it with pip in a virtual environment under ``HEPTools``.
  MadDM uses an existing GSL that CMake can find, or builds GSL under ``HEPTools`` when it is missing.
  On macOS, build RAPIDD and GSL for the same architecture as the Python running MadDM.
- ``sigmav_method = reshuffling`` builds a Python extension with NumPy F2PY: it needs the development headers of the Python running MadDM (``Python.h``; ``python3-dev`` on Debian/Ubuntu, ``python3-devel`` on Fedora) and, with Python 3.12 or later, Meson and the Ninja build executable.
  MadDM reuses executables on ``PATH``; they are part of the first numerical indirect-detection dependency check and of ``install py_requirements``.
  MadDM warns when indirect detection is generated if ``Python.h`` is missing.

First-time downloads require internet access.

Installation
------------

1. Download and unpack MadGraph. For MG5_aMC@NLO, take a v3.8.x tarball from the `download page <https://launchpad.net/mg5amcnlo/+download>`__; for MadGraph7, take a v0.2.x tarball from the `releases page <https://github.com/MadGraphTeam/MadGraph7/releases>`__. For example:

   .. code-block:: bash

     tar xzf MG5_aMC_v3.8.1.tar.gz
     cd MG5_aMC_v3_8_1

2. Start MadGraph, with ``./bin/mg5_aMC`` for MG5_aMC@NLO or ``./bin/madgraph`` for MadGraph7.

3. Install MadDM from the MadGraph prompt and then quit MadGraph:

   .. code-block:: text

     MG5_aMC>install maddm
     MG5_aMC>quit

   For a manual installation, for example to use the development branch, move any previous MadDM copy **outside** the MadGraph ``PLUGIN/`` directory and clone MadDM there instead:

   .. code-block:: bash

     git clone -b dev https://github.com/maddmhep/maddm.git PLUGIN/maddm

4. Start MadDM from the MadGraph root directory:

   .. code-block:: bash

     ./bin/mg5_aMC --mode=maddm     # MG5_aMC@NLO
     ./bin/madgraph --mode=maddm    # MadGraph7

5. You are now set, have fun! MadDM offers to install the remaining dependencies when a process first needs them (see below).

When updating MadDM, export old processes again under a new directory name and reuse their input cards (see :ref:`old-process-directories`).

Third-party packages
--------------------

The following packages can be installed with the ``install`` command at the MadDM prompt. Be sure to cite them as indicated during the install phase if you use them.

- ``install pythia8`` installs `Pythia 8 <https://pythia.org/>`__ with the MadGraph installer, together with `LHAPDF <https://www.lhapdf.org/index.html>`__, ``zlib`` and the MadGraph--Pythia interface (``mg5amc_py8_interface``).
- ``install cosmixs`` installs the tabulated `CosmiXs <https://github.com/ajueid/CosmiXs>`__ source spectra; select them with ``indirect_flux_source_method = CosmiXs`` in the run card.
  On the first indirect generation, MadDM offers to install both Pythia 8 and the CosmiXs source spectra.
- ``install RAPIDD`` compiles RAPIDD, which is shipped with MadDM in ``vendor/RAPIDD_for_DM`` (in a git clone without ``--recursive`` it first checks out the submodule). MadDM also offers to do it automatically the first time you generate ``direct_detection``.
- ``install cosmixs_flux`` downloads the `CosmiXsPPPC <https://github.com/CosmiXsPPPC/CosmicRay-flux>`__ propagated fluxes.
  The first ``generate indirect_detection`` or ``add process indirect_detection`` downloads them automatically; use the command to prepare an existing process directory or to retry a failed download.
  The secondary fluxes are included with MadDM.
- ``install neutrino_fog`` downloads the xenon `neutrino-fog tables <https://github.com/cajohare/NeutrinoFog>`__ (DM--nucleon) and the heavy-mediator DM--electron neutrino-fog tables of xenon, silicon and argon (`arXiv:2312.04303 <https://arxiv.org/abs/2312.04303>`__, from `DirectDetectionPlots <https://github.com/cajohare/DirectDetectionPlots>`__); ``generate`` downloads them with the DM--nucleon and DM--electron diagrams, ``launch`` never does.
  They are downloaded automatically when the direct-detection diagrams are generated (``generate`` or ``add direct_detection``).
- ``install py_requirements`` installs or upgrades ``numpy``, ``scipy``, ``matplotlib`` (to the minimum versions above), Meson and Ninja; ``install reweight_tools`` installs only Meson and Ninja, also in an isolated pip environment under ``HEPTools``.

Launching an analysis does not install any of these dependencies.

Running relic density, direct and indirect detection together
-------------------------------------------------------------

After importing your model and defining its dark matter candidate, generate the processes for all the calculations you want in the same output:

.. code-block:: text

  generate relic_density
  add direct_detection
  add indirect_detection
  output dm_combined
  launch dm_combined

At the launch menu, ``1`` toggles relic density, ``2`` and ``3`` toggle direct detection for DM--nucleon (``direct_nucleon``) and DM--electron (``direct_electron``) scattering, and ``4`` cycles through the continuum indirect modes.
You can also enter ``relic = ON``, ``direct_nucleon = ON``, ``direct_electron = ON`` and ``indirect = sigmav`` for rates, or ``indirect = flux_earth`` for the propagated CosmiXsPPPC antiproton and antideuteron predictions.
The direct detection recoil rates are always computed (see the direct detection module below).
For a gamma-ray line analysis, also run ``add indirect_spectral_features`` before ``output``.

If the menu shows **No processes generated**, add the missing process at the main MadDM prompt and export a new output directory.
Use ``add`` to keep the processes already in memory; ``generate`` starts a new set.
Installing RAPIDD enables the nucleon recoil calculation but does not generate relic or indirect matrix elements.
Existing cards can be reused: the obsolete ``indirect_flux_earth_method`` setting is ignored when they are read.

See the :doc:`tutorials and examples <tutorial_and_examples/index>` for complete worked setups.

Overview
========

MadDM can calculate the dark matter relic abundance in models that include a multi-component dark sector, resonance annihilation channels, and co-annihilations.

Direct Detection Module
-----------------------

The direct detection module of MadDM computes spin-independent and spin-dependent cross-sections, as well as differential recoil rates, for both dark matter--nucleon and dark matter--electron scattering.
It then evaluates the statistical significance of the selected model against the most recent experimental data.

For dark matter--nucleon scattering, MadDM compares the model with the LZ 2024, PICO-60, XENONnT (2025) and XENONnT (2026) upper limits and, with ``xlzd_limits = 200ty`` or ``1000ty`` in the ``maddm_card``, with the projected XLZD sensitivity.
RAPIDD calculates the differential recoil rates for xenon, argon, germanium and fluorine targets.

The published limits are given for reference models: an isoscalar spin-independent coupling (:math:`f_p = f_n`), and spin-dependent couplings to neutrons only or to protons only.
A model couples in general to both nucleons, and a xenon detector sees the coherent sum of the proton and neutron amplitudes.
Comparing :math:`\sigma_p` and :math:`\sigma_n` separately with the limits ignores this interference and goes wrong in both directions:

- with destructive interference the signal can vanish while both cross sections are above the limits (spin independent: :math:`f_n/f_p \simeq -Z/(A-Z) \simeq -0.7` in xenon; spin dependent: e.g. an axial coupling to the :math:`u` quark only, for which the naive SD-neutron comparison is about 3 times too aggressive);
- the SI limit is isoscalar: for a coupling to protons only the xenon signal scales as :math:`Z^2\sigma_p` while the limit refers to :math:`A^2\sigma`, so the naive comparison is too aggressive by :math:`(A/Z)^2 \simeq 5.9`;
- in xenon the two-body currents make the SD response to a proton coupling much larger than the one-body estimate.

MadDM therefore keeps on the model side the cross sections **of the model as defined by its couplings**, :math:`\sigma_{\rm SI}^p`, :math:`\sigma_{\rm SI}^n`, :math:`\sigma_{\rm SD}^p` and :math:`\sigma_{\rm SD}^n` (``SigmaN_SI_p``, ``SigmaN_SI_n``, ``SigmaN_SD_p``, ``SigmaN_SD_n``, always all four), and compares the model with every published limit, and with the neutrino fogs, through a **ratio of expected event numbers**

.. math::

   R = \frac{N_{\rm model}}{N_{\rm ref}(\sigma)} = \frac{N_{\rm model}}{\sigma\,N_{\rm ref}/\sigma},

with :math:`\sigma` the published limit :math:`\sigma_{\rm lim}` (or the fog :math:`\sigma_{\rm fog}`) at the DM mass.

- :math:`N_{\rm ref}/\sigma` is the expected signal of the **reference model** of the limit per unit cross section, built with the inputs of the collaboration (or of the fog paper): reference signal model, nuclear, atomic or crystal responses, halo and efficiency or signal window. It depends only on the DM mass and on these fixed inputs, so it is precomputed in tables shipped with RAPIDD (``vendor/RAPIDD_for_DM/lib/reference_counts/<reference>.dat``, with every input in the header; ``rapidd.references``, which also keeps the generator). The table below lists the references and their approximations.
- :math:`N_{\rm model}` is the expected signal of the **model**: its rates (all its couplings) with the halo of the ``maddm_card``, integrated with the same efficiency or window. For DM--nucleon scattering the rates use the chiral EFT structure factors of `Hoferichter et al. 2019 <https://arxiv.org/abs/1812.05617>`__ (SI) and `Hoferichter et al. 2020 <https://arxiv.org/abs/2007.08529>`__ (SD), with protons and neutrons, all the isotopes and the two-body currents; for DM--electron scattering the RAPIDD responses (Catena et al. 2019 for xenon and argon, QCDark2 for silicon).

:math:`R` is the expected signal of the model over the signal at the limit: **the model is excluded if** :math:`R > 1`, one verdict per experiment. The limit rescaled to the model on any of its cross sections :math:`\sigma_X` (at fixed coupling ratios) is :math:`\sigma_X/R`, shown next to each cross section; the published limits are also saved. The limits and the fogs are rescaled by :math:`0.3/\rho_{\rm DM}` and :math:`N_{\rm model}` is taken at 0.3 GeV/cm\ :sup:`3`, so ``rhoDM`` cancels.
The comparison uses the total number of events: it is exact when the recoil spectrum of the model has the shape of the reference one, which holds to a good approximation for standard SI and SD couplings (and heavy-mediator DM--electron couplings); for momentum- or velocity-dependent interactions and light mediators it is an approximation, still much better than comparing :math:`\sigma_p` and :math:`\sigma_n` separately with the limits.
For pure SI couplings :math:`\sigma_p/R` is the isospin-violating rescaling :math:`\sigma_p^{\rm lim} = \sigma_{\rm lim}^{\rm iso} A^2/(Z + (A-Z) f_n/f_p)^2` (isotope-averaged; e.g. 0.28 for :math:`f_n/f_p = 2.5`, and a very weak limit near the cancellation :math:`f_n/f_p \simeq -0.7`), with in addition the form factors, the efficiency, the SD signal and the two-body currents; for an isoscalar model it is the published limit up to the few-per-cent difference between the chiral and Helm form factors.

.. list-table:: References of the limits and of the fogs (``rapidd.references``)
   :header-rows: 1

   * - Reference
     - Reference signal model and responses
     - Halo (:math:`\rho = 0.3` GeV/cm\ :sup:`3`)
     - Efficiency / window
   * - LZ 2024 (xenon; also for the XLZD projection)
     - SI: isoscalar :math:`\mathcal O_1`, Helm; SD-n, SD-p: axial coupling to one nucleon, Hoferichter et al. 2020 with two-body currents
     - SHM of `arXiv:2105.00599 <https://arxiv.org/abs/2105.00599>`__
     - LZ 2024 NR efficiency (XLZD: not published, the LZ one is used)
   * - PICO-60 (:math:`^{19}`\ F)
     - SD-p: :math:`\mathcal O_4` on protons, one-body :math:`\Sigma' + \Sigma''` responses of `Fitzpatrick et al. 2012 <https://arxiv.org/abs/1203.3542>`__
     - SHM of PICO-60 (:math:`v_0 = 220`, :math:`v_{\rm esc} = 544`, :math:`v_E = 232` km/s)
     - step at the 3.29 keV Seitz threshold (the nucleation efficiency is published only as a figure: approximation)
   * - XENONnT (2025) (xenon, `arXiv:2409.17868 <https://arxiv.org/abs/2409.17868>`__)
     - SI: isoscalar :math:`\mathcal O_1`, Helm; SD-n: axial coupling to neutrons, `Klos et al. 2013 <https://arxiv.org/abs/1304.7684>`__ with two-body currents (the central value of the band tabulated by wimprates v0.5.0, the "median" of the paper)
     - SHM of arXiv:2105.00599
     - NR efficiency from the monoenergetic templates of the data release at the median YBe yields, [0.51, 5] keV
   * - XENONnT (2026) S2-only (xenon, `arXiv:2601.11296 <https://arxiv.org/abs/2601.11296>`__)
     - SI: isoscalar :math:`\mathcal O_1`, Helm; SD-n: as LZ 2024 (Hoferichter et al. 2020 with two-body currents)
     - SHM of arXiv:2105.00599
     - NR efficiency from the response matrices of the data release (nominal charge yield), [0.5, 5] keV
   * - XENONnT (2026) S2-only, DM--electron (xenon)
     - heavy mediator; ionization form factors of Essig et al. (`arXiv:1703.00910 <https://arxiv.org/abs/1703.00910>`__, the wimprates v0.5.0 tables), 5 outer shells
     - SHM of arXiv:2105.00599
     - :math:`E_e` plus the de-excitation photon in [0.04, 0.7] keV, **efficiency 1**: the ER signal efficiency has not been reported yet by the collaboration; it will be updated when it is
   * - DAMIC-M 2025 (silicon)
     - heavy mediator; QCDark1 form factor with the analytic MTF screening (`arXiv:2306.14944 <https://arxiv.org/abs/2306.14944>`__) and its quadrature
     - SHM of arXiv:2105.00599
     - :math:`\sum_{Q=2}^{4}\epsilon_Q R_Q`, :math:`\epsilon_Q = 0.38, 0.65, 0.79`, Ramanathan--Kurinsky 100 K yield
   * - DarkSide-50 (argon)
     - heavy mediator; the argon :math:`W_1` of Catena et al. (`arXiv:1802.06998 <https://arxiv.org/abs/1802.06998>`__, as the collaboration)
     - SHM of arXiv:2105.00599
     - 4--170 electrons with the DarkSide-50 ionization response (`arXiv:2107.08087 <https://arxiv.org/abs/2107.08087>`__)
   * - Xenon neutrino fog (`O'Hare 2021 <https://arxiv.org/abs/2109.03116>`__)
     - as LZ 2024 (a coarse reference: not O'Hare's Gaussian SD form factor)
     - the halo of the NeutrinoFog code (:math:`\sigma_v = 167`, :math:`v_{\rm esc} = 533`, :math:`v_{\rm lab} = 245.6` km/s)
     - efficiency 1 on [:math:`10^{-4}`, 200] keV
   * - DM--electron neutrino fogs (`Carew et al. 2023 <https://arxiv.org/abs/2312.04303>`__; Xe, Si, Ar)
     - heavy mediator; the responses of the limit of the same target (a coarse reference: not the AMPSCI and DarkELF responses of the paper)
     - SHM of arXiv:2105.00599
     - efficiency 1 over the whole ionization signal (silicon: :math:`Q \ge 1`)

**DM--nucleon.**

- **LZ 2024**: LZ publishes SI, SD-n and SD-p limits from the same data; :math:`R_{\rm LZ}` uses the limit whose reference model is closest to the signal of the model (SI if the SI part of the signal dominates, otherwise SD-p or SD-n according to the larger of the proton-only and neutron-only SD signals), shown in the report (``DD_LZ_limit``); if that limit has no value at the DM mass the next one is used.
- **PICO-60**: on fluorine the one-body signal of the PICO-60 reference model is 1.31 times the chiral EFT one (the two-body currents reduce the proton response), so for a proton-only model in the PICO-60 halo :math:`R_{\rm PICO} = \sigma_{\rm SD}^p/(1.31\,\sigma_{\rm lim})`. :math:`R_{\rm PICO}` rescales all four cross sections, so a model with only SI couplings also gets a PICO-60 verdict from its SI signal on fluorine.
- **XENONnT (2025)** and **XENONnT (2026)**: SI and SD-n limits of the light-DM searches of XENONnT (3--12 GeV and, S2-only, 3--8 GeV), the power-constrained curves of the papers; no SD-p limit is published, so an SD-p-dominated model uses the SD-n one (an SD event count, closer in shape than the SI one). They are low-threshold analyses: **no limit outside the published mass range** (no extrapolation). The ratios integrate the NR efficiency of the data releases in [0.5, 5] keV instead of the binned likelihoods of the analyses (4D for 2025, cS2 for 2026, with the :math:`^8`\ B CE\ :math:`\nu`\ NS background); the yields are the nominal ones (the yield gives a 34% signal-efficiency uncertainty at 6 GeV in 2025). The collaboration computed its spectra with wimprates v0.5.0, whose halo normalization and Earth velocity give an SI :math:`N_{\rm ref}` 10% (3 GeV) to 3% (12 GeV) below the RAPIDD one; the XENONnT (2026) SD-n limit is the SI one times :math:`1.557\times10^5`, while the HMS spectrum gives a ratio 8--11% lower at 3--8 GeV. For spectra much harder or softer than the SI and SD ones in [0.5, 5] keV (e.g. the :math:`q^2`- and :math:`q^4`-dependent operators) the ratio is an estimate.
- **XLZD** (``xlzd_limits = 200ty`` or ``1000ty``): projected sensitivity with the LZ inputs; EXCLUDED means within the XLZD reach.
- **Xenon neutrino fog** (reference, not a limit): ``R_fog_Xe`` :math:`= N_{\rm model}/N_{\rm ref}(\sigma_{\rm fog})` with the reference model of :math:`R_{\rm LZ}`; below the fog if < 1.

Special values: :math:`R = -1` and rescaled limits -1 (``no limit``) when no limit is available (DM mass outside the limit table, no reference table or no reference signal, e.g. below threshold, or no DM-quark process); :math:`R = 0` when the model has no signal in the window of the experiment (ALLOWED; rescaled limits -2, ``no sensitivity``); a zero cross section has no rescaled limit (-2, ``n/a``).
With a thermal fraction :math:`\xi < 1` the rescaled limits do not change; :math:`\xi` acts on the model side: the Thermal verdict uses :math:`\xi R` and the table gets a Thermal column :math:`\xi\sigma_X`.

The scan output contains the four cross sections of the model, ``R_DD_LZ``, ``R_DD_PICO``, ``R_DD_XENONnT_2025``, ``R_DD_XENONnT_2026`` (and ``R_DD_XLZD``) with the code of the limit of each ratio (``DD_<E>_limit_code``: 1 SI, 2 SD-n, 3 SD-p, -1 none; PICO-60 always SD-p), the fraction of the LZ signal from the SI couplings ``DD_LZ_SI_fraction``, ``R_fog_Xe``, the published limits ``lim_sigmaN_<X>_<E>`` (those of each experiment) and the fog ``SigmaN_fog_<SI|SD_p|SD_n>``; the limit on each cross section is :math:`\sigma_X/R_E`. The header of the scan file explains these columns.
The direct-detection likelihood of the nested-sampling scans uses the same ratios: with ``half_gauss`` for any of ``directSI``, ``directSD_p``, ``directSD_n`` in the ``multinest_card``, one term per point is added (once), :math:`-\frac12(\log_{10}R_{\rm max}/w)^2` if :math:`R_{\rm max} = \max(R_{\rm LZ}, R_{\rm PICO}, R_{\rm XENONnT\,2025}, R_{\rm XENONnT\,2026}) > 1`, with :math:`w` the smallest width of the enabled observables (XLZD never enters); ``gaussian`` uses the ratio to a measured cross section, :math:`-\frac12((R_{\rm meas} - 1)/(\delta/\sigma_{\rm meas}))^2` with :math:`R_{\rm meas} = N_{\rm model}^{\rm LZ}/N_{\rm ref}^{\rm LZ}(\sigma_{\rm meas})` (``R_DD_meas_<SI|SD_p|SD_n>``) and the values of ``set dd_si_limits <value> <width>`` / ``set dd_sd_limits <p|n> <value> <width>``. With ``direct_electron`` on, ``directE`` adds the DM-electron term in the same form, :math:`-\frac12(\log_{10}R_e/w)^2` if :math:`R_e = \bar\sigma_e/\sigma_e^{\rm lim} > 1`, with :math:`\sigma_e^{\rm lim}` the strongest limit at the DM mass among XENONnT (2026), DAMIC-M and DarkSide-50 rescaled to the model, XENON10 and XENON1T.
User-loaded limit tables (``set dd_si_limits <file>``, ``set dd_sd_limits <p|n> <file>``) were removed: the ratios need the target, efficiency and reference model of each limit.
The ratios always use the chiral EFT; the ``maddm_card`` parameter ``dd_nuclear_responses`` (``chiral_eft``, default, or ``nreft``: one-body NREFT responses, :math:`\mathcal O_1` and :math:`\mathcal O_4` only) selects only the nuclear responses of the saved recoil spectra (with ``nreft``: DMFormFactor with the shell-model density matrices of `arXiv:2208.07945 <https://arxiv.org/abs/2208.07945>`__ for xenon and fluorine, the fits of `arXiv:1203.3542 <https://arxiv.org/abs/1203.3542>`__ for germanium and argon).

**DM--electron.** The module evaluates the differential recoil spectrum in xenon, argon and silicon and compares the reference cross section :math:`\bar\sigma_e` with the published heavy-mediator limits of XENONnT (2026) S2-only (`arXiv:2601.11296 <https://arxiv.org/abs/2601.11296>`__, 40 MeV -- 10 GeV; ``lim_sigma_e_XENONnT_2026``), DAMIC-M (`arXiv:2503.14617 <https://arxiv.org/abs/2503.14617>`__, silicon CCDs, 0.75 MeV -- 1 GeV, the strongest up to about 26 MeV; ``lim_sigma_e_DAMICM``) and DarkSide-50 (`arXiv:2207.11968 <https://arxiv.org/abs/2207.11968>`__, liquid argon, 14 MeV -- 1 GeV, the strongest between about 26 and 40 MeV; ``lim_sigma_e_DS50``), always shown (NO LIMIT outside their mass range), and with the same limits rescaled to the model, marked (*): :math:`\bar\sigma_e/R_{\rm DD,e}` with :math:`R_{\rm DD,e} = N_{\rm model}/N_{\rm ref}(\sigma_{\rm lim})` (``R_DD_e_<XENONnT_2026|DAMICM|DS50>``, ``lim_sigma_e_<E>_rescaled``). :math:`N_{\rm model}` uses the rates of the model (all its DM-electron couplings, the RAPIDD responses, the halo of the card), :math:`N_{\rm ref}` the responses of the collaboration: for a heavy-mediator model in the default halo the XENONnT ratio differs from :math:`\bar\sigma_e/\sigma_{\rm lim}` by the ratio of the RAPIDD and Essig et al. responses (about 0.5), and the DAMIC-M one by the ratio of the QCDark2 and QCDark1 responses (0.7--0.8).
The DM-electron rates of xenon, silicon and argon are always computed; ``direct_electron_targets`` selects the spectra written. Silicon supports only the couplings whose DM response involves the first crystal response (the contact SI and SD couplings generated by MadDM are supported); for other couplings it is skipped with a warning and the DAMIC-M ratio is -1.
The silicon rate uses the first crystal response of `arXiv:2105.02233 <https://arxiv.org/abs/2105.02233>`__ obtained from the RPA dielectric function with local field effects of QCDark2 (`arXiv:2603.12326 <https://arxiv.org/abs/2603.12326>`__), with the screening :math:`1/|\epsilon|^2` applied to the couplings to the electron density (the SI coupling of MadDM) and not to the spin couplings (SD), which use the independent-particle response without local field effects, as in Catena and Spaldin (`arXiv:2402.06817 <https://arxiv.org/abs/2402.06817>`__); the deposited energy :math:`\Delta E` up to 50 eV and :math:`q \le 25\,\alpha m_e`. The rate per number of electron-hole pairs uses the ionization probabilities of `Ramanathan and Kurinsky (2020) <https://arxiv.org/abs/2004.10709>`__ at 100 K.
The cross section is also tested against the XENON10 S2-only data as reanalysed in `arXiv:1703.00910 <https://arxiv.org/abs/1703.00910>`__ (7 S2 bins, 15 kg day, no background subtraction): MadDM reports the p-value of the most constraining bin, :math:`P(n \le n_{\rm obs}\,|\,s)`, the equivalent 90% CL upper limit on :math:`\bar\sigma_e`, ``Sigma_e_XENON10`` (excluded when the p-value is below 0.1; ``lim_sigma_e_XENON10`` and ``pvalue_Xenon10`` in the scan output), and ``R_DD_e_XENON10`` :math:`= \max_{\rm bins} s/\mu_{\rm up} = N_{\rm model}/N_{90}`.
It is also tested against the XENON1T S2-only data (`arXiv:1907.11485 <https://arxiv.org/abs/1907.11485>`__, data release): the p-value :math:`P(n \le n_{\rm obs}\,|\,s + b)` in the region of interest of the DM mass, with the published background, the equivalent 90% CL upper limit ``Sigma_e_XENON1T`` and ``R_DD_e_XENON1T`` :math:`= s/s_{\rm up}` (-1 outside the 10 MeV -- 10 GeV masses of the release).
The p-values refer to all DM at the local density of the card; for a thermal relic below the Planck value (:math:`0 < \xi < 1`) ``MadDM_results.txt`` also gives them for the signal rescaled by :math:`\xi` (``Model (Thermal)``).
XENON10 and XENON1T are not the strongest constraints, but they are computed from the full recoil spectrum of the model, so they apply to any operator (also velocity-dependent and spin couplings, light mediators); the ratios of the other limits use the total number of events in their window.

As references (not exclusion limits), MadDM reports the DM--electron neutrino fog of Carew, Caddell, Maity and O'Hare (`arXiv:2312.04303 <https://arxiv.org/abs/2312.04303>`__): the :math:`n = 2` edge of the fog for a heavy mediator in xenon, silicon and argon, ``Sigma_e_fog_Xe``, ``Sigma_e_fog_Si``, ``Sigma_e_fog_Ar`` (interpolated in the DM mass without extrapolation, -1 outside the tables, rescaled to ``rhoDM``), with the ratios ``R_fog_e_<target>`` :math:`= N_{\rm model}/N_{\rm ref}(\sigma_{\rm fog})` (below the fog if < 1), and the xenon neutrino fog of `O'Hare (2021) <https://arxiv.org/abs/2109.03116>`__ for DM--nucleon scattering.

The recoil rates are always computed. ``direct_nucleon_targets`` (one or more of ``xe``, ``ge``, ``ar``, ``f``) and ``direct_electron_targets`` (one or more of ``xe``, ``ar``, ``si``), both ``xe`` by default, select the recoil spectra written in the run folder; ``direct_modulation = True`` also computes the annual modulation of the DM--nucleon and DM--electron rates, in ``day_bins`` time bins of the year (see the :doc:`direct detection tutorial <tutorial_and_examples/plot_direct_detection>`).
See :ref:`plotting` for the output files.
With ``direct_nucleon``, ``DD_limits.pdf`` shows the four cross sections of the run against the limits of LZ, PICO-60, XENONnT (2025), XENONnT (2026) and the XLZD projection and the xenon neutrino fog rescaled to the model, :math:`\sigma_X/R`, as functions of the DM mass with the couplings of the point held fixed (see :ref:`plotting`).
Above the highest tabulated mass, the DM--nucleon limits are extrapolated linearly in the DM mass up to :math:`10^{15}` GeV, except the XENONnT (2025) and (2026) ones (no limit above 12 and 8 GeV).

.. _heavy-mediator-check:

**Heavy-mediator approximation.**
MadDM projects the full model on contact operators with all the external particles at rest, :math:`q = 0`: a t-channel mediator of mass :math:`M` is replaced by :math:`g g'/M^2` instead of :math:`g g'/(M^2 + q^2)`, so for light mediators the rates and the cross sections compared with the (heavy-mediator) limits are overestimated by :math:`(1 + q^2/M^2)^2`.
Light-mediator rates are not implemented; MadDM finds the particles exchanged in the direct detection diagrams of the full Lagrangian when the processes are generated, reads their masses from the ``param_card`` at each point and warns when

- a t-channel mediator is lighter than :math:`5\,q_{\rm ref}` (rate overestimated by more than about 8%); :math:`q_{\rm ref} = \min(2\mu_{\chi T} v_{\max}, \sqrt{2 m_T E_R})` with :math:`E_R = 10` keV for nuclei (about 50 MeV for xenon), :math:`q_{\rm ref} = \min(2 m_\chi v_{\max}, 10\,\alpha m_e)` (37 keV) for electrons, :math:`v_{\max} = v_{\rm esc} + v_{\rm lab}`. A massless t-channel mediator (e.g. a photon) makes the projection diverge: the direct detection results of that channel are set to -1;
- there are several t-channel mediators (e.g. a new mediator and the Z or the Higgs): they are not combined, and the user should check that all of them are much heavier than :math:`q`;
- an s- or u-channel mediator (a DM--quark or DM--electron--mediator vertex, e.g. coloured mediators) is nearly degenerate with dark matter plus the fermion, :math:`|M - m_\chi - m_f|` below 1 GeV for quarks (hadronic scale) or 1 MeV for electrons: close to the resonance the contact treatment breaks down. These mediators do not depend on :math:`q` and are otherwise fine.

Each warning is printed once per session; the flags ``dd_light_mediator_warning`` (DM--nucleon) and ``dd_e_light_mediator_warning`` (DM--electron) record them for each point in ``MadDM_results.txt`` and in the scan output (0: no warning; sum of 1: light or massless t-channel mediator, 2: several t-channel mediators, 4: near-degenerate s/u-channel mediator).

The upper limits on the cross sections (LZ 2024 SI, SD-neutron and SD-proton, PICO-60 SD-proton, XENONnT (2025) and (2026) SI and SD-neutron, XENONnT (2026) DM-electron), the XLZD projections and the neutrino fog assume a local dark matter density of :math:`0.3\,\mathrm{GeV\,cm^{-3}}`: they are rescaled by ``0.3/rhoDM``, with ``rhoDM`` the density of the ``maddm_card`` (see :ref:`galactic-halo`).

Indirect Detection Module
-------------------------

The indirect detection module of MadDM computes the velocity-averaged cross-section for dark matter particles annihilating into multiple final state particles. It further provides the energy spectra of photons, neutrinos, and cosmic rays generated by these final states after decaying, showering, and hadronization. The module automatically computes the flux of prompt neutrinos and gamma rays at detection.

In ``flux_earth`` mode, it computes antiproton and antideuteron fluxes with the CosmiXsPPPC propagated annihilation tables and bundled secondary spectra. Positron Earth fluxes are pending the corresponding inputs. A built-in interface with the **nested sampling** PyMultiNest algorithm enables efficient sampling of the model parameter space. The code also allows testing the model against the Fermi-LAT dwarf spheroidal galaxy likelihood.

MadDM is also able to compute loop-induced processes relevant to indirect detection phenomenology. Specifically, MadDM can automatically compute the annihilation of dark matter into final states like gamma-gamma, gamma-Z, gamma-H, gluon-gluon, and others. In generic dark matter models, these final states are loop-induced processes, where the tree-level amplitude is zero.

For the gamma-ray line final state, MadDM performs an analysis of the signal against Fermi-LAT gamma-ray line data to assess whether the model parameter space is allowed by current exclusion limits at 95% CL.

See :ref:`indirect-detection` for the details.

References
==========

1. **M. Backovic**, **K. Kong**, and **M. McCaskey** (2014), *MadDM v.1.0: Computation of Dark Matter Relic Abundance Using MadGraph5*.
   `arXiv:1308.4955 <https://arxiv.org/abs/1308.4955>`_.
   DOI: `10.1016/j.dark.2014.04.001 <https://doi.org/10.1016/j.dark.2014.04.001>`_.
   *Physics of the Dark Universe*, **5-6**, 18–28.

2. **M. Backović**, **A. Martini**, **O. Mattelaer**, **K. Kong**, and **G. Mohlabeng** (2015), *Direct Detection of Dark Matter with MadDM v.2.0*.
   `arXiv:1505.04190 <https://arxiv.org/abs/1505.04190>`_.
   DOI: `10.1016/j.dark.2015.09.001 <https://doi.org/10.1016/j.dark.2015.09.001>`_.
   *Phys. Dark Univ.*, **9-10**, 37–50.

3. **F. Ambrogi**, **C. Arina**, **M. Backovic**, **J. Heisig**, **F. Maltoni**, **L. Mantani**, **O. Mattelaer**, and **G. Mohlabeng** (2019), *MadDM v.3.0: a Comprehensive Tool for Dark Matter Studies*.
   `arXiv:1804.00044 <https://arxiv.org/abs/1804.00044>`_.
   DOI: `10.1016/j.dark.2018.11.009 <https://doi.org/10.1016/j.dark.2018.11.009>`_.
   *Phys. Dark Univ.*, **24**, 100249.

4. **C. Arina**, **J. Heisig**, **F. Maltoni**, **D. Massaro**, and **O. Mattelaer** (2023), *Indirect dark-matter detection with MadDM v3.2 – Lines and Loops*.
   `arXiv:2107.04598 <https://arxiv.org/abs/2107.04598>`_.
   DOI: `10.1140/epjc/s10052-023-11377-2 <https://doi.org/10.1140/epjc/s10052-023-11377-2>`_.
   *Eur. Phys. J. C*, **83** (3), 241.

Citation
========

If you are using this tool or the results obtained with it in a published work, please cite one or more of the previous references.
A ``CITATION.bib`` file is available in the root of the `MadDM repository <https://github.com/maddmhep/maddm>`__.

If you use MadDM, please cite also the works of other authors that it uses: for direct detection, RAPIDD (`arXiv:1802.03174 <https://arxiv.org/abs/1802.03174>`__) and the formalisms, nuclear, atomic and crystal responses and experimental results listed in the Citation sections of the `MadDM README <https://github.com/maddmhep/maddm#citation>`__ and of the RAPIDD README (``vendor/RAPIDD_for_DM/README.md``).

.. toctree::
   :hidden:

   tutorial_and_examples/index
   indirect_detection
   galactic_halo
   plotting
   contribute
