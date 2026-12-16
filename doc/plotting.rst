.. _plotting:

Run outputs and scan plots
==========================

MadDM keeps a directory for every completed point, including in scans.
``save_output = off`` keeps ``MadDM_results.txt``, the applicable JSON
results, and Milky Way velocity files. ``all`` keeps all available
outputs. ``spectra`` also keeps the tables, recoil and relic-density
plots, source spectra and their plots, and event samples. The three
per-run pbar, Dbar and GCE comparison PDFs are produced with ``all``.
Both ``all`` and ``spectra`` include a ``README.md`` listing the files.
The numerical scan results are the same in all three modes.

With ``all`` or ``spectra``, direct detection runs write the
recoil spectra, one column per target selected in the ``maddm_card``:
``dRdE_nucleon.dat`` (nuclear recoils, ``direct_nucleon_targets``) and
``dRdE_electron.dat`` (electron recoils, ``direct_electron_targets``;
the rate summed over the shells for each target, then the rate of each
shell). With xenon among the electron targets, the run also writes the
rate versus the number of electrons of the XENON10 analysis, before the
S2 response (``dRdne_electron_XENON10.dat``), and the XENON10 and
XENON1T S2 spectra (``dRdS2_electron_XENON10.dat``,
``dRdS2_electron_XENON1T.dat``). With silicon among the electron targets
(``si``), the run writes ``dRdE_electron_Si.dat`` (rate versus the
deposited energy, 0.1 to 50 eV, on its own grid) and
``dRdQ_electron_Si.dat`` (rate per number of electron-hole pairs,
1 to 10). With ``direct_modulation = True``, the run
also writes the annual modulation: the rate of each target in each
time bin of the year (``dRdt_nucleon.dat``,
``dRdt_electron.dat``) and the spectra averaged over the year
(``dRdE_modul_avg_nucleon.dat``, ``dRdE_modul_avg_electron.dat``). The run ``README.md`` lists the files
that were produced.

With Matplotlib installed, MadDM plots available source yields and
direct-detection rates (``dRdE_nucleon.pdf`` and ``dRdE_electron.pdf``,
one curve per target). With ``direct_nucleon``, ``DD_limits.pdf``
shows the four cross sections of the run (SI and SD, proton and
neutron, one panel each) against the limits of LZ, PICO-60, XENONnT (2025),
XENONnT (2026) and the XLZD projection (``xlzd_limits = 200ty`` or ``1000ty``, off by default)
rescaled to the model (:math:`\sigma_X/R`, :math:`R = N_{\rm model}/N_{\rm ref}(\sigma_{\rm lim})`,
on a mass grid up to 10 times the DM mass, with the couplings of the
point held fixed) and the xenon neutrino fog rescaled in the same way,
all at ``rhoDM``; the published limits are drawn in grey. The values are
saved in ``DD_limits.json`` (``rescaled_limits``, ``rescaled_fog``;
``limits`` and ``fog`` hold the published limits and the fog). Files
written before the ratios of event counts are not plotted. The neutrino-fog
tables (O'Hare, arXiv:2109.03116) are downloaded when the direct-detection
diagrams are generated, or with ``install neutrino_fog``; ``launch`` never
downloads them. The antiproton comparison shows the secondary,
dark matter and total flux at the upper limit and a separate dark
matter curve at the model rate. The signed residual is
(model minus data) divided by model. The antideuteron comparison
shows the propagated flux, sensitivity windows and signal counts.
The GCE figure shows the systematic band, statistical errors on
detected points, and the best-fit and coupling-predicted curves.

To regenerate the propagated antinucleus and GCE figures or to plot a
single antiproton flux table:

.. code-block:: bash

   python plotting/plot_run_products.py path/to/output/run_01
   python plotting/plot_ams02_pbar_fluxes.py path/to/AMS02_pbar_fluxes.dat -o pbar.pdf

Two standalone scripts are also copied to the parent ``output/``
directory of a MadDM run, beside any scan table. Existing copies are
kept so users can retain local edits:

.. code-block:: bash

   python plot_sigmav_limits.py scan_run_01.txt --outdir figures
   python plot_coupling_mass.py --help

``plot_sigmav_limits.py`` plots available dwarf and antiproton limits,
the GCE best fit, theoretical rates and branching fractions, nuclear
and electron-recoil cross sections and bounds, relic density, freeze-out
rates, and antideuteron counts. For nuclear recoils it plots the ratios
``R_DD_LZ``, ``R_DD_PICO``, ``R_DD_XENONnT_2025``, ``R_DD_XENONnT_2026``, ``R_DD_XLZD`` and ``R_fog_Xe`` against the
exclusion threshold :math:`R=1`, the four cross sections of the
model, and the cross sections against the limits rescaled to the model,
:math:`\sigma_X/R` (``dd_comparison``); scan tables written before the
ratios get no DM-nucleon plots. The GCE scan figures include the
best-fit annihilation cross section by mass, the mass profile of the
fit statistic, and the best-fit photon spectrum. The spectrum figure
requires the best-fit point's ``GCE_spectrum.dat``, retained with
``all`` or ``spectra``. These two modes also retain the source spectra
needed to calculate multiplicities. Missing observables are omitted.

``plot_coupling_mass.py`` combines available direct-detection,
indirect-detection and relic-density information on a mass versus
coupling plot (nuclear recoils: the coupling at which each ratio
``R_DD_LZ``, ``R_DD_PICO``, ``R_DD_XENONnT_2025``, ``R_DD_XENONnT_2026``, ``R_DD_XLZD``, ``R_fog_Xe`` reaches 1;
XLZD and the fog are not in the envelope,
:math:`g_{\rm lim}=g_{\rm scan}R^{-1/p}`). For each observable :math:`O\propto g^p`, it projects
the limit from the scan point using
:math:`g_{\rm lim}=g_{\rm scan}[O_{\rm lim}/O_{\rm scan}]^{1/p}`.
The default direct- and indirect-detection powers are both four and
can be changed with ``--dd-nucleon-power``, ``--dd-electron-power``
(defaults to the DM-nucleon one), ``--id-power`` and ``--relic-power``
(defaults to the indirect-detection one). The relic-density line uses a reference annihilation
rate of :math:`3\times10^{-26}\,\mathrm{cm^3\,s^{-1}}` by default.
The projection assumes smooth power-law scaling at fixed mass. It can
fail at resonances and thresholds, for significant coannihilation,
or if changing the coupling changes the branching ratios. The
relic-density line does not rerun the Boltzmann calculation.

For several scanned masses or couplings, select the x axis explicitly:

.. code-block:: bash

   python plot_sigmav_limits.py scan.txt --mass-column 'mass#9000005'
   python plot_coupling_mass.py scan.txt --mass-column 'mass#9000005' --coupling-column 'DMINPUTS#1'

Both scripts also accept ``--x-column`` for a different scanned input,
``--select COLUMN=VALUE`` (repeatable) to select rows, and
``--group-by COLUMN [COLUMN ...]`` for separate parameter slices.
If several masses are present, the last one is the reported default;
choose the physical dark-matter mass explicitly when it differs.
Repeated x values are split by the other scanned input parameters.
If repeated rows remain within a slice, they are shown as points.
The plots use base-ten logarithmic axes and vector PDF output.
Uncomputed or out-of-range negative sentinels, zeros and NaNs are not
plotted as positive constraints. The electron legend distinguishes the
published XENONnT (2026), DAMIC-M and DarkSide-50 limits, the same limits rescaled to the
model (":math:`\bar\sigma_e/R_{\rm DD,e}`", with :math:`R_{\rm DD,e} = N_{\rm model}/N_{\rm ref}(\sigma_{\rm lim})`:
the rates of the model with the halo of the card over the signal of the reference model of each
collaboration), XENON10 and XENON1T.
The published and rescaled conventions of XENONnT (2026), DAMIC-M and DarkSide-50 do not
both enter the coupling envelope: the rescaled ones are used by default, the published
ones with ``--electron-limit-column lim_sigma_e_XENONnT_2026``. At the masses where the
selected convention has no limit (-1, e.g. no silicon rate of the model) the other one is used.
Scans written before the DM-electron limits were named after their experiment
(``lim_sigma_e``, ``lim_sigma_e_rescaled``, ``lim_sigma_e_Xenon10``, ``lim_sigma_e_Xenon1T``), or with the XENONnT
limit without the year of the paper (``lim_sigma_e_XENONnT``, ``lim_sigma_e_XENONnT_rescaled``, ``R_DD_e_XENONnT``),
are still read.
A relic-only scan without a freeze-out rate uses the approximate inverse
abundance scaling instead, marked in the coupling metadata.

Every curve in the scan summaries has a distinct color, supplemented by
markers and dash patterns. The freeze-out diagnostic is labeled as the
reported annihilation rate evaluated at ``x_f``. It is not a
cross section inferred by imposing the measured relic density; the relic
abundance is computed by integrating the Boltzmann equation.

A scan can contain linked external model inputs, for example:

.. code-block:: text

   BLOCK MASS
         54 2*mxr # my0
    5000001 scan1:[1,3,4,5,7,8,10,100] # mxr

The first parameter is recalculated at every point. ``mxr/2``, ``mxr**2``
and chains of relations are also supported. Prefer the exact UFO name in
``ident_card.dat`` or use the explicit ``mass_5000001`` alias if a comment
name is ambiguous. Names come from ``Cards/ident_card.dat`` or the first
name in the parameter comment and follow MadGraph's case-insensitive card
convention. Arithmetic uses Python precedence and true division:
``+``, ``-``, ``*``, ``/``, ``//``, ``%``, ``**``, parentheses, the
constants ``pi`` and ``e`` and the functions ``sqrt``, ``exp``, ``log``,
``log10``, ``sin``, ``cos``, ``tan``, ``abs``, ``min`` and ``max``.
Relations are evaluated at every scan point, before widths and matrix
elements, in dependency order. Unknown or ambiguous names, cycles and
nonfinite results are rejected. Only external parameters present in the
card can be linked; the relations are scan inputs, not changes to the
UFO's internal parameter definitions. Use at least one ``scan:`` or
``scanN:`` entry. Standard ``scanN`` groups retain MadGraph semantics:
same-number lists advance together; different groups form a Cartesian product.
Linked entries do not add independent scan dimensions. Their evaluated values
are written to the summary. A one-element scan is supported.
