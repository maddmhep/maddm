"""Optional figures and a file guide for an individual MadDM run."""
import hashlib
import logging
from pathlib import Path
import shutil


logger = logging.getLogger('madgraph.plugin.maddm')
PLOTTERS = ('plot_sigmav_limits.py', 'plot_coupling_mass.py', 'maddm_plot_style.py')

# Known distributed copies can be refreshed without replacing user scripts.
_PREVIOUS_PLOTTERS = {
    'plot_sigmav_limits.py': {
        'acd662fe86c1cf585b8d7a869930dab21fe80bf98b732c6af82b0978c13e7978',
        '7bc0ab3b1dd9d68a441e4cd0d8910595f7435af2d907397ce701c90c53ea4847',
        '4d56bce406c80624f5cdb1e1a9040a3abb31d029eb694261715b9738c3f4a178',
        '86a104ea31c71a0776f089330e35de8bfcd8b79aa65c8f37fedfdf82cac4b479',
        '1e49050132498eabf2f5d03bb43f8e2a492a880c7d29b438d7094c69676269a9',
        'a4709c9af54f0d6f349e625639e2381a3b28e9fa29af96aa97bf2d64f06325d8',
    },
    'plot_coupling_mass.py': {
        'dda4e278ff65d21e2685d21cbfa037ab0b1ec1a5a9ad41a5f8cd580e6df79283',
        '42e206ccef32713c2650b4aa49bcb8b04160b2d8bdb3fd7fab6c13c44345a24a',
        '994daa1d093a2404c153600bff38ddb18ea9e182dd96cfd0b79b3b6a0930f43b',
        'ea6a7b735781d363ee44468fd1a59ef2a788f7d3b5580c154697443fd206dee1',
    },
    'maddm_plot_style.py': {
        '9e130caf5be6096b70318735fbdabdc1eff2fdf69f7ef8640851bf371a650e5f',
        '30327937e2cde189381acabf64df17d6b0ab33b342a4191e9364bcbd0456a92d',
        'd3c2f91a1d4155bc3e5be81c72990eab012262573f87c092b78c4c8bc04591aa',
        '3991db7a884bfcb4723c9f52f708dbeb14b3a0149574a89bd2b21101b35c42e7',
    },
}


FILE_GUIDE = (
    ('Relic_density.*', 'Relic abundance and freeze-out observables, with the abundance of this point against the reference value.'),
    ('DD_electron_limits.json', 'DM-electron cross section, published and rescaled limits, and event-ratio diagnostics.'),
    ('Gamma_line_limits.json', 'Gamma-ray line search results and single-channel cross section limits.'),
    ('MadDM_results.txt', 'Main results: relic abundance, rates, cross sections and limits for the enabled analyses.'),
    ('maddm_card.dat', 'Settings used for this run. `rhoDM` is the local DM density in GeV/cm³, shared by direct detection and the Milky Way signals.'),
    ('maddm.out', 'Raw output from the MadDM calculation, useful for troubleshooting.'),
    ('dRdE_nucleon.dat', 'Differential nuclear recoil rates versus recoil energy in keV, one column per target of direct_nucleon_targets (xenon, germanium, argon, fluorine). Rates are in events per kg, day and keV.'),
    ('dRdE_nucleon.pdf', 'Nuclear recoil spectra of the selected targets on a linear energy axis and a logarithmic rate axis.'),
    ('DD_limits.json', 'DM-nucleon cross sections of this run (predictions: sigma_SI_p, sigma_SI_n, sigma_SD_p, sigma_SD_n) and, versus DM mass at rhoDM: rescaled_limits, the limits of LZ, PICO-60, XENONnT (2025), XENONnT (2026) and the XLZD projection (if xlzd_limits is set) rescaled to the model (sigma / R, R = N_model/N_ref(sigma_lim), couplings held fixed); rescaled_fog, the xenon neutrino fog rescaled in the same way; limits and fog, the published limits and the fog.'),
    ('DD_limits.pdf', 'The four DM-nucleon cross sections of this run, one panel each, against the limits rescaled to the model (LZ, PICO-60, XENONnT (2025) and (2026), XLZD projection) and the rescaled neutrino fog of DD_limits.json; the published limits in grey.'),
    ('dRdE_electron.dat', 'Differential electron recoil rates from RAPIDD versus electron momentum and energy in keV: for each target of direct_electron_targets (xenon, argon) the rate summed over the shells, then the rate of each shell. Rates are in events per kg, day and keV.'),
    ('dRdE_electron.pdf', 'Total electron recoil spectra of the selected targets on a linear energy axis and a logarithmic rate axis.'),
    ('dRdE_electron_Si.dat', 'Differential DM-electron scattering rate in silicon from RAPIDD (direct_electron_targets with si) versus the deposited energy Delta E in keV (0.1 to 50 eV): QCDark2 crystal response with RPA screening. Rate in events per kg, day and keV.'),
    ('dRdQ_electron_Si.dat', 'DM-electron scattering rate in silicon per number Q = 1 ... 10 of electron-hole pairs (Ramanathan-Kurinsky ionization probabilities at 100 K), in events per kg and day.'),
    ('dRdne_electron_XENON10.dat', 'RAPIDD xenon electron recoil rate versus the number of electrons n_e = 1 ... 90, with the ionization model of the XENON10 analysis before the S2 response (arXiv:1703.00910): the rate summed over the shells, then the rate of each shell, in events per kg and day.'),
    ('dRdS2_electron_XENON*.dat', 'RAPIDD xenon electron recoil signal in XENON10 or XENON1T as a function of S2 (XENON10: also the contribution of each shell).'),
    ('<profile>.dat', 'Halo velocity table used by RAPIDD for halo_velocity_profile (e.g. SHM.dat, Lisanti.dat), written unless the SHM has the default vMP, vescape and vSun_*.'),
    ('dRdt_*.dat', 'Annual modulation (direct_modulation = True): RAPIDD nuclear or electron recoil rate of each target in each time bin of the year (dRdt_electron.dat: one column per target, silicon included, each integrated over its own energy grid).'),
    ('dRdE_modul_avg_*.dat', 'Annual modulation (direct_modulation = True): RAPIDD differential nuclear or electron recoil rate of each target, averaged over the year (events per kg, day and keV).'),
    ('Halo_velocity.json', 'Local density and velocity distribution settings for the Galactic annihilation rates.'),
    ('MW_relative_speed.dat', 'Relative speeds and quadrature weights for the Milky Way annihilation average.'),
    ('*_spectrum_*.dat', 'Source yields per annihilation: log10(x), dN/dlog10(x), and uncertainties when available, with x = kinetic energy / DM mass.'),
    ('antideuteron_source_comparison.pdf', 'Antideuteron yields per GeV/n for the five coalescence models in Pythia comparison mode.'),
    ('source_spectra.pdf', 'Source yields for photons, available neutrino flavors, antiprotons, positrons and antideuterons. These are production spectra, before propagation or solar modulation.'),
    ('*_dphide_*.dat', 'Target-integrated differential photon or neutrino flux at Earth; see the file header for units.'),
    ('propagation_card.dat', 'Galactic propagation settings used for this run.'),
    ('*_flux_earth.dat', 'Local interstellar and top-of-atmosphere antiproton or antideuteron fluxes. The filename identifies the injection method.'),
    ('CosmiXsPPPC_flux_earth.json', 'Propagation inputs, settings and status for charged fluxes at Earth.'),
    ('Fermi_dSph_limits.json', 'Fermi-LAT dwarf limits by channel in rate-only runs, or a combined likelihood and its target list in spectrum runs.'),
    ('AMS02_pbar_limits.json', 'Antiproton constraint, fit status and diagnostics. A rate-only run can report precomputed limits by channel.'),
    ('AMS02_pbar_channel_limits.dat', 'Model partial rates and their precomputed AMS-02 antiproton bounds.'),
    ('AMS02_pbar_*', 'Antiproton flux comparisons and supporting data, when a flux fit is available.'),
    ('AMS02_dbar_events.*', 'Antideuteron event forecasts and calculation status for the AMS-02 and GAPS energy windows.'),
    ('AMS02_dbar_*', 'Antideuteron flux tables and sensitivity figure, when available.'),
    ('GCE_fit.*', 'Galactic Center Excess fit summary, diagnostics or figure. In JSON, `geometry.rho_sun_GeVcm3` is the density used in the fit.'),
    ('GCE_*spectrum.dat', 'Prompt gamma-ray spectra and the binned data used to fit or check the Galactic Center Excess.'),
    ('Output_Indirect_*', 'Link to retained MadEvent files for the corresponding indirect process group.'),
)


def copy_scan_plotters(output_directory):
    """Put the plotters and their style next to scan tables, preserving local edits."""
    source = Path(__file__).resolve().parent / 'plotting'
    for name in PLOTTERS:
        target = Path(output_directory) / name
        try:
            with (source / name).open('rb') as inp, target.open('xb') as out:
                shutil.copyfileobj(inp, out)
        except FileExistsError:
            if target.is_file() and not target.is_symlink():
                digest = hashlib.sha256(target.read_bytes()).hexdigest()
                if digest in _PREVIOUS_PLOTTERS.get(name, ()):
                    shutil.copyfile(source / name, target)


def keep_summary_files(directory):
    """Remove generated working files while preserving the run directory."""
    for path in Path(directory).iterdir():
        if path.name in ('MadDM_results.txt', 'MW_relative_speed.dat') or (
                path.suffix == '.json' and path.is_file()):
            continue
        if not path.is_symlink() and path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()


def write_run_readme(directory):
    from fnmatch import fnmatchcase

    directory = Path(directory)
    names = {path.name for path in directory.iterdir()} - {'README.md'}
    rows = []
    for pattern, meaning in FILE_GUIDE:
        matches = sorted(name for name in names if fnmatchcase(name, pattern))
        if matches:
            names.difference_update(matches)
            rows.append('| %s | %s |' % (', '.join('`%s`' % name for name in matches), meaning))
    if names:
        rows.append('| %s | Other data or diagnostics from enabled modules. |' %
                    ', '.join('`%s`' % name for name in sorted(names)))
    header = (
        '# MadDM run: %s\n\n'
        'Start with `MadDM_results.txt` for the physics summary and the status of each analysis. '
        '“All DM” assumes the model particle supplies the full dark matter density; '
        '“Thermal” uses the abundance fraction reported by the run. '
        'The files below are the products present for this run.\n\n'
        'A `sigmav` run does not produce source spectra. Flux modes save spectra supplied '
        'by the selected backend when enabled by the output settings. The log-scale figures '
        'show only positive rates or yields; a species with no positive data is omitted.\n\n'
        'For scan plots, use `plot_sigmav_limits.py` and `plot_coupling_mass.py` in the '
        'parent `output` directory. Use `save_output = spectra` or `all` in a flux scan '
        'to retain the source spectra for multiplicity plots.\n\n'
        '| File | Contents |\n| --- | --- |\n' % directory.name
    )
    (directory / 'README.md').write_text(header + '\n'.join(rows) + '\n', encoding='utf-8')


def write_run_products(directory, *, recoil, source_method=None, dbar_mass=None):
    directory = Path(directory)
    if not directory.is_dir():
        return
    plots = []
    if (directory / 'Relic_density.json').is_file():
        plots.append(('Relic_density.pdf', 'relic_density_plot', (directory / 'Relic_density.json',)))
    if recoil and (directory / 'dRdE_nucleon.dat').is_file():
        plots.append(('dRdE_nucleon.pdf', 'recoil_rates_plot', (directory / 'dRdE_nucleon.dat',)))
    if recoil and (directory / 'DD_limits.json').is_file():
        plots.append(('DD_limits.pdf', 'dd_limits_plot', (directory / 'DD_limits.json',)))
    if recoil and (directory / 'dRdE_electron.dat').is_file():
        plots.append(('dRdE_electron.pdf', 'electron_recoil_rates_plot', (directory / 'dRdE_electron.dat',)))
    if source_method and any(directory.glob('*_spectrum_' + source_method + '.dat')):
        plots.append(('source_spectra.pdf', 'source_spectra_plot', (directory, source_method)))
        if dbar_mass is not None:
            plots.append(('antideuteron_source_comparison.pdf', 'dbar_source_comparison',
                          (directory, source_method, dbar_mass)))
    for name, plotter, args in plots:
        try:
            try:
                from .plotting import signal_plots
            except ImportError:  # run_products imported as a top-level module (tests)
                from plotting import signal_plots
            target = directory / name
            target.unlink(missing_ok=True)
            getattr(signal_plots, plotter)(*args, target)
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            logger.warning('Could not write %s: %s', name, error)
    write_run_readme(directory)
