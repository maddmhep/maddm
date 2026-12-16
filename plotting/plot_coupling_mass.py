#!/usr/bin/env python3
"""Rescale MadDM bounds to the coupling–mass plane for a one-coupling model.

Example: python plot_coupling_mass.py scan_run_03.txt --coupling 0.1 --dd-nucleon-power 4 --id-power 4
Use the actual coupling of the scan as --coupling. Omit it for g/g_ref.
Standalone script. Requires NumPy and Matplotlib.
With multiple mass columns, the last one is selected by default and reported.
Use --mass-column 'mass#9000005' to choose explicitly.
The CSV retains all scanned masses. Missing analyses are skipped.
Electron cross sections use --dd-electron-power (defaults to --dd-nucleon-power).
The DM-nucleon envelope uses R_DD of LZ, PICO-60, XENONnT (2025) and XENONnT (2026); XLZD and the fog are references.
The envelope uses the XENONnT (2026), DAMIC-M and DarkSide-50 limits rescaled to the model, sigma_e / R_DD_e with
R_DD_e = N_model/N_ref(sigma_lim) (the published ones where no rescaled limit exists, -1); the published ones are shown as
alternatives.
Use --electron-limit-column lim_sigma_e_XENONnT_2026 to put the published ones in the envelope.
Use --mass-column 'mass#9000005' (or --x-column) to choose the axis.
Use --select 'BLOCK#1=0.1' to fix parameters; repeat for additional selections.
Repeated x values are split by the other scanned inputs automatically.
Use --group-by COLUMN [COLUMN ...] to choose slices explicitly.
Only available analyses are plotted; nonpositive/sentinel values are omitted on log axes.
"""
import argparse
import csv
import json
import math
import re
from pathlib import Path

import numpy as np

DELTA95 = 2.705543454095404

if __package__:
    from .maddm_plot_style import FIGSIZE, LINEWIDTH, MARKERSIZE, CURVE_COLORS, CURVE_LINESTYLES, curve_style, plot_style, style_axes, compact_legend
else:
    try:
        from maddm_plot_style import FIGSIZE, LINEWIDTH, MARKERSIZE, CURVE_COLORS, CURVE_LINESTYLES, curve_style, plot_style, style_axes, compact_legend
    except ModuleNotFoundError:
        from plotting.maddm_plot_style import FIGSIZE, LINEWIDTH, MARKERSIZE, CURVE_COLORS, CURVE_LINESTYLES, curve_style, plot_style, style_axes, compact_legend


def read_scan(path):
    """Read numbered headers, retaining run identifiers and status fields."""
    header, rows, mode = {}, [], None
    for number, line in enumerate(Path(path).read_text().splitlines(), 1):
        line = line.strip()
        match = re.match(r'^#\s*\[(\d+)\]\s*:\s*(.+?)\s*$', line)
        if match:
            i, name = int(match[1]) - 1, match[2]
            if i in header or name in header.values():
                raise ValueError(f'Duplicate header at line {number}')
            header[i] = name
        elif line.startswith('# indirect_mode = '):
            mode = line.split('=', 1)[1].strip()
        elif line and not line.startswith('#'):
            rows.append((number, line.replace(r'\t', '\t').split()))
    if not header or not rows:
        raise ValueError('Expected numbered MadDM headers and data rows')
    if sorted(header) != list(range(len(header))):
        raise ValueError('Header indices must start at 1 and be consecutive')
    for n, row in rows:
        if len(row) != len(header):
            raise ValueError(f'Line {n}: expected {len(header)} columns, found {len(row)}')
    columns = {}
    for i in sorted(header):
        raw = [row[i] for _, row in rows]
        try:
            columns[header[i]] = np.array([float(v.replace('D', 'e').replace('d', 'e')) for v in raw])
        except ValueError:
            columns[header[i]] = np.array(raw)
    if mode:
        columns['indirect_mode'] = np.full(len(rows), mode)
    return columns


def numeric(columns, key):
    if key not in columns:
        return None
    try:
        return np.asarray(columns[key], float)
    except (ValueError, TypeError):
        return None


def positive(a):
    a = np.array(a, float, copy=True)
    a[(~np.isfinite(a)) | (a <= 0)] = np.nan
    return a


def choose(columns, candidates):
    for key in candidates:
        value = numeric(columns, key)
        if value is not None and np.any(np.isfinite(positive(value))):
            return key
    return None


def save_figure(plt, fig, path, show=False):
    fig.savefig(path, dpi=600)
    if show:
        plt.show()
    plt.close(fig)
    print('Saved', path)


def run_folder(root, run):
    if root is None or run is None:
        return None
    run = str(run)
    if run in ('', '.', '..') or Path(run).name != run:
        return None
    path = Path(root) / run
    return path if path.is_dir() else None


def gce_errors(cols, n):
    sym = numeric(cols, 'GCE_sigmav_error')
    sides = []
    for key in ('GCE_sigmav_error_minus', 'GCE_sigmav_error_plus'):
        a = numeric(cols, key)
        out = np.full(n, np.nan) if a is None else np.where(np.isfinite(a) & (a >= 0), a, np.nan)
        if sym is not None:
            out = np.where(np.isfinite(out), out, np.where(sym >= 0, sym, np.nan))
        sides.append(out)
    return tuple(sides)


def gce_upper_from_bins(path, best, model_rate, ndof=None, expected_chi2=None):
    """Invert the saved split-normal objective in the fitted bins only."""
    a = np.loadtxt(path, ndmin=2)
    if a.shape[1] < 10:
        raise ValueError('GCE_spectrum.dat needs at least ten columns')
    a = a[a[:, 9] > 0]
    if ndof is not None and np.isfinite(ndof) and len(a) != ndof + 1:
        raise ValueError('GCE bin count does not match scan ndof')
    y, low, high = a[:, 3:6].T
    if np.isfinite(best) and best > 0 and np.any(a[:, 8] > 0):
        scale, template = best, a[:, 8]
    elif np.isfinite(model_rate) and model_rate > 0:
        scale, template = model_rate, a[:, 7]
    else:
        raise ValueError('No positive normalization for the GCE template')
    lo, hi = y-low, high-y
    if (not np.all(np.isfinite([template, y, lo, hi])) or np.any(lo <= 0) or
            np.any(hi <= 0) or np.any(template < 0) or not np.any(template > 0)):
        raise ValueError('Invalid GCE template or uncertainties')
    def chi(k):
        diff = template*k-y
        return np.sum((diff/np.where(diff >= 0, hi, lo))**2)
    def derivative(k):
        diff = template*k-y
        return np.sum(template*diff/np.where(diff >= 0, hi, lo)**2)
    def bisect(fun, left, right):
        for _ in range(80):
            mid = (left+right)/2
            if fun(mid) < 0:
                left = mid
            else:
                right = mid
        return (left+right)/2
    mask = template > 0
    right = max(1., 2*float(np.max(y[mask]/template[mask])))
    optimum = 0. if derivative(0) >= 0 else bisect(derivative, 0., right)
    minimum = chi(optimum)
    # MadDM's text scan rounds to about three significant figures.
    if np.isfinite(best) and best >= 0 and not np.isclose(optimum*scale, best, rtol=.025, atol=0):
        raise ValueError('GCE bin template does not reproduce the scan best fit')
    if expected_chi2 is not None and np.isfinite(expected_chi2) and not np.isclose(minimum, expected_chi2, rtol=.025, atol=.015):
        raise ValueError('GCE bin template does not reproduce the scan chi-square')
    while chi(right)-minimum < DELTA95:
        right *= 2
    return scale*bisect(lambda k: chi(k)-minimum-DELTA95, optimum, right)


def gce_limits(cols, n, runs_dir=None, best_column=None, upper_column=None):
    """Prefer a scan upper limit, then saved GCE bins, then the scan's +1 sigma error."""
    best_key = (best_column if best_column else
                next((k for k in ('GCE_sigmav_best', 'GCE_sigmav_best_fit') if numeric(cols, k) is not None), None))
    best = numeric(cols, best_key)
    if best is None:
        best = np.full(n, np.nan)
    minus, plus = gce_errors(cols, n)
    upper = np.full(n, np.nan)
    method = np.full(n, '', dtype='U24')
    raw = numeric(cols, choose(cols, [upper_column] if upper_column else
                               ['GCE_sigmav_UL95', 'GCE_sigmav_ul95', 'GCE_sigmav_upper95']))
    if raw is not None:
        valid = np.isfinite(positive(raw))
        upper[valid], method[valid] = raw[valid], 'scan_UL95'
    status = cols.get('GCE_status')
    valid_fit = np.isfinite(best) & (best >= 0)
    if status is not None:
        valid_fit &= (np.char.lower(np.asarray(status, str)) == 'ok')
    best = np.where(valid_fit, best, np.nan)
    models = numeric(cols, 'GCE_model_sigmav')
    models = np.full(n, np.nan) if models is None else models
    ndof, chi2 = numeric(cols, 'GCE_ndof'), numeric(cols, 'GCE_chi2')
    notes = []
    for i, run in enumerate(cols.get('run', [None]*n)):
        if method[i] or not valid_fit[i]:
            continue
        folder = run_folder(runs_dir, run)
        if folder is not None and (folder/'GCE_spectrum.dat').is_file():
            try:
                upper[i] = gce_upper_from_bins(folder/'GCE_spectrum.dat', best[i], models[i],
                                              None if ndof is None else ndof[i],
                                              None if chi2 is None else chi2[i])
                method[i] = 'saved_GCE_bins'
            except (OSError, ValueError) as error:
                notes.append(f'{run}: {error}')
        if not method[i] and best[i] > 0 and np.isfinite(plus[i]) and plus[i] > 0:
            upper[i] = best[i] + math.sqrt(DELTA95)*plus[i]
            method[i] = 'quadratic_approx'
    return best_key, best, minus, plus, upper, method, notes


def parameter_columns(columns):
    """MadDM writes scanned inputs before xsi and calculated observables."""
    result = []
    for key in columns:
        low = key.lower()
        if low in ('xsi', 'omegah2', 'omegah^2', 'omega', 'x_f', 'sigmav(xf)') or low.startswith(
                ('sigma', 'lim_', 'taacs', 'err_', 'tot_', 'fermi_', 'ams02_', 'gce_', 'gaps_', 'pvalue', 'like_')):
            break
        if low != 'run' and numeric(columns, key) is not None:
            result.append(key)
    return result


def sort_scan(columns, mass_column=None):
    """Use a reported default, with an explicit override for any scan axis."""
    if mass_column is None:
        options = [k for k in columns if k.lower().startswith('mass#')]
        if not options:
            options = [k for k in columns if k.lower() in ('mdm', 'mass', 'mchi')]
        if not options:
            options = parameter_columns(columns)
        if not options:
            raise ValueError('No scan parameter found. Specify --x-column COLUMN.')
        mass_column = options[-1]
        if len(options) > 1:
            print('Available axes: '+', '.join(options)+'. Using '+mass_column+
                  '; override with --mass-column or --x-column.')
    mass = numeric(columns, mass_column)
    if mass is None:
        raise ValueError('Missing numeric x column: '+mass_column)
    good = np.flatnonzero(np.isfinite(mass) & (mass > 0))
    if not len(good):
        raise ValueError('No positive finite x values in '+mass_column)
    order = good[np.argsort(mass[good], kind='stable')]
    return mass_column, mass[order], {k: np.asarray(v)[order] for k,v in columns.items()}


def mass_label(column, columns=None):
    if column.lower().startswith('mass#'):
        if columns is not None and sum(key.lower().startswith('mass#') for key in columns) > 1:
            return 'Mass [GeV] ('+column+')'
    elif column.lower() not in ('mass', 'mdm', 'mchi'):
        return column
    return r'DM mass $m_\chi$ [GeV]'


def scan_slices(columns, axis=None, select=None, group_by=None):
    """Keep unrelated parameter slices separate instead of connecting a grid."""
    mask = np.ones(len(next(iter(columns.values()))), dtype=bool)
    for expression in select or ():
        key, sep, value = expression.partition('=')
        if not sep or key not in columns:
            raise ValueError('--select requires an existing COLUMN=VALUE: '+expression)
        values = numeric(columns, key)
        if values is None:
            mask &= np.asarray(columns[key], str) == value
        else:
            try:
                target = float(value)
            except ValueError:
                raise ValueError('Expected a numeric selection for '+key)
            mask &= np.isclose(values, target, rtol=1e-7, atol=0.)
    if not mask.any():
        raise ValueError('No rows match --select.')
    axis, x, cols = sort_scan({k: np.asarray(v)[mask] for k,v in columns.items()}, axis)
    if group_by is None:
        group_by = []
        if len(np.unique(x)) < len(x):
            for key in parameter_columns(cols):
                if key != axis and any(len(np.unique(cols[key][x == m])) > 1 for m in np.unique(x)):
                    group_by.append(key)
    for key in group_by:
        if key not in cols or key == axis:
            raise ValueError('--group-by must name existing parameters other than the x axis: '+key)
    groups = {}
    for i in range(len(x)):
        signature = tuple(str(cols[key][i]) for key in group_by)
        groups.setdefault(signature, []).append(i)
    result = []
    for number, (signature, indices) in enumerate(groups.items(), 1):
        context = ', '.join(k+'='+v for k,v in zip(group_by, signature))
        suffix = ('_slice%02d_' % number)+re.sub(r'[^a-zA-Z0-9_.-]+', '_', context)[:120] if len(groups)>1 else ''
        result.append((suffix, context, {k: np.asarray(v)[indices] for k,v in cols.items()}))
    return axis, result


# DM-nucleon ratios of the scans of MadDM (model signal / signal at the limit, excluded if > 1): (column, label, in
# the envelope). The coupling at the limit is g_ref R^(-1/power); the XLZD projection and the neutrino fog are
# references only.
DD_RATIOS = (('R_DD_LZ', 'LZ (2024)', True), ('R_DD_PICO', 'PICO-60 (2019); SD proton', True),
             ('R_DD_XENONnT_2025', 'XENONnT (2025)', True), ('R_DD_XENONnT_2026', 'XENONnT (2026)', True),
             ('R_DD_XLZD', 'XLZD (projected)', False), ('R_fog_Xe', 'Xe neutrino fog', False))


def dd_ratio_channels(cols):
    """DD_RATIOS present in the scan; the scans written before the ratios have no DM-nucleon entries"""
    return [c for c in DD_RATIOS if c[0] in cols]


# (published, rescaled) columns of the same DM-electron limit (MadDM ExpConstraints.DME_RESCALED_PAIRS)
ELECTRON_PAIRS = (('lim_sigma_e_XENONnT_2026', 'lim_sigma_e_XENONnT_2026_rescaled'),
                  ('lim_sigma_e_DAMICM', 'lim_sigma_e_DAMICM_rescaled'),
                  ('lim_sigma_e_DS50', 'lim_sigma_e_DS50_rescaled'))
# DM-electron columns of the scans written before they were named after the experiment (and the XENONnT ones before
# the year of the paper was added)
ELECTRON_LEGACY_COLUMNS = {'lim_sigma_e': 'lim_sigma_e_XENONnT_2026', 'lim_sigma_e_rescaled': 'lim_sigma_e_XENONnT_2026_rescaled',
                           'lim_sigma_e_XENONnT': 'lim_sigma_e_XENONnT_2026',
                           'lim_sigma_e_XENONnT_rescaled': 'lim_sigma_e_XENONnT_2026_rescaled',
                           'R_DD_e_XENONnT': 'R_DD_e_XENONnT_2026',
                           'lim_sigma_e_Xenon10': 'lim_sigma_e_XENON10', 'lim_sigma_e_Xenon1T': 'lim_sigma_e_XENON1T'}


def rename_legacy_columns(cols):
    """columns with the DM-electron limits under their current names (older scans)"""
    return {ELECTRON_LEGACY_COLUMNS.get(k, k) if ELECTRON_LEGACY_COLUMNS.get(k) not in cols else k: v
            for k, v in cols.items()}


def electron_label(key):
    return {'lim_sigma_e_XENONnT_2026': 'XENONnT (2026); published convention',
            'lim_sigma_e_XENONnT_2026_rescaled': 'XENONnT (2026); rescaled to the model',
            'lim_sigma_e_XENON10': 'XENON10; S2-only',
            'lim_sigma_e_XENON1T': 'XENON1T; S2-only',
            'lim_sigma_e_DAMICM': 'DAMIC-M; Si, QCDark',
            'lim_sigma_e_DAMICM_rescaled': 'DAMIC-M; rescaled to the model',
            'lim_sigma_e_DS50': 'DarkSide-50; Ar',
            'lim_sigma_e_DS50_rescaled': 'DarkSide-50; rescaled to the model'}.get(key, key.replace('lim_sigma_e_', '').replace('_', ' '))


def rescale(reference, prediction, target, power):
    """Solve target = prediction (g/g_ref)^power; skip zero/unavailable response."""
    if prediction is None or target is None:
        return np.full(len(reference), np.nan)
    with np.errstate(divide='ignore', invalid='ignore', over='ignore', under='ignore'):
        return positive(reference * np.exp((np.log(positive(target))-np.log(positive(prediction)))/power))


def _generate(input_path, *, outdir=None, mass_column=None, coupling=None, coupling_column=None,
             dd_nucleon_power=4., id_power=4., relic_power=None, relic_target=3e-26, relic_rate_column='sigmav(xf)',
             fermi_rate_column=None, pbar_rate_column=None, gce_rate_column=None, runs_dir=None,
             gce_upper_column=None, no_gce_in_envelope=False, dd_electron_power=None,
             electron_limit_column=None, xlabel=None, show=False, columns=None, stem=None, context=''):
    input_path = Path(input_path)
    mass_column, x, cols = sort_scan(rename_legacy_columns(read_scan(input_path) if columns is None else columns),
                                     mass_column)
    electron_limit_column = ELECTRON_LEGACY_COLUMNS.get(electron_limit_column, electron_limit_column)
    repeated = len(np.unique(x)) != len(x)
    if coupling is not None and coupling_column is not None:
        raise ValueError('Use either --coupling or --coupling-column.')
    if coupling_column:
        ref = numeric(cols, coupling_column)
        if ref is None:
            raise ValueError('Missing numeric benchmark coupling column: '+coupling_column)
    else:
        ref = np.full(len(x), 1. if coupling is None else coupling)
    if np.any(~np.isfinite(ref) | (ref <= 0)):
        raise ValueError('Benchmark couplings must be positive and finite.')
    normalized = coupling is None and coupling_column is None
    relic_power = id_power if relic_power is None else relic_power
    dd_electron_power = dd_nucleon_power if dd_electron_power is None else dd_electron_power
    if any(not np.isfinite(p) or p <= 0 for p in (dd_nucleon_power, dd_electron_power, id_power, relic_power, relic_target)):
        raise ValueError('Powers and thermal target must be positive and finite.')
    runs_dir = Path(runs_dir) if runs_dir is not None else input_path.parent
    root = Path(outdir) if outdir is not None else input_path.parent
    root.mkdir(parents=True,exist_ok=True)

    curves, upper_keys, dd_lines = {}, [], []
    references = {}
    targets = {}
    def add(key, rate_key, target, power, is_upper=False):
        y = rescale(ref, numeric(cols, rate_key), target, power)
        curves[key] = y
        references[key] = rate_key
        if is_upper and np.isfinite(y).any():
            upper_keys.append(key)
        return y
    # coupling at which each experiment reaches its limit: from the ratios R_DD_* (R = 1 at the limit, R scales as
    # g^power); the scans written before the ratios have no DM-nucleon entries
    ratios = dd_ratio_channels(cols)
    for column, label, in_envelope in ratios:
        key = column[len('R_DD_'):] if column.startswith('R_DD_') else column
        add(key, column, 1., dd_nucleon_power, in_envelope)
        targets[key] = column
        dd_lines.append((key, label, None, CURVE_LINESTYLES[len(dd_lines)%len(CURVE_LINESTYLES)]))

    electron_limits = [key for key in cols if key.startswith('lim_sigma_e_')]
    if electron_limit_column is not None and numeric(cols, electron_limit_column) is None:
        raise ValueError('Missing numeric electron limit column: ' + electron_limit_column)
    primary_electron = electron_limit_column or choose(cols, ['lim_sigma_e_XENONnT_2026_rescaled', 'lim_sigma_e_XENONnT_2026'])
    if electron_limit_column and electron_limit_column not in electron_limits:
        electron_limits.append(electron_limit_column)
    # The published and rescaled limits of XENONnT (2026), DAMIC-M and DarkSide-50 are two conventions for the same experiment: only
    # one of each pair enters the exclusion envelope: the rescaled ones (default), the published ones if the selected
    # XENONnT column is the published one (the other member of a pair if one is missing).
    use_rescaled = bool(primary_electron) and primary_electron.endswith('_rescaled')
    envelope_choice = {}
    for published, rescaled in ELECTRON_PAIRS:
        present = [k for k in (published, rescaled) if k in electron_limits]
        if present:
            preferred = rescaled if use_rescaled else published
            for k in present:
                envelope_choice[k] = k == (preferred if preferred in present else present[0])
    if primary_electron in envelope_choice:
        for published, rescaled in ELECTRON_PAIRS:
            if primary_electron in (published, rescaled):
                for k in (published, rescaled):
                    if k in envelope_choice:
                        envelope_choice[k] = k == primary_electron
    for index, limit_key in enumerate(electron_limits):
        key = 'electron_' + limit_key[len('lim_sigma_e_'):]
        include = envelope_choice.get(limit_key, True)
        add(key, 'sigma_e', numeric(cols, limit_key), dd_electron_power, include)
        targets[key] = limit_key
        dd_lines.append((key, electron_label(limit_key), None,
                         CURVE_LINESTYLES[(index+int(limit_key.endswith('_rescaled'))) % len(CURVE_LINESTYLES)]))
    # where the selected member of a pair has no limit (e.g. DAMIC-M rescaled below 2 MeV) the other one enters the
    # envelope at that mass (stored as electron_<experiment>_fallback); not where it is -2, no sensitivity of the
    # experiment in the halo of the card
    for published, rescaled in ELECTRON_PAIRS:
        chosen = [k for k in (published, rescaled) if envelope_choice.get(k)]
        if len(chosen) == 1 and all(k in envelope_choice for k in (published, rescaled)):
            other = rescaled if chosen[0] == published else published
            key = 'electron_' + other[len('lim_sigma_e_'):] + '_fallback'
            raw = numeric(cols, chosen[0])
            blocked = np.isfinite(curves['electron_' + chosen[0][len('lim_sigma_e_'):]])
            if raw is not None:
                blocked |= raw == -2
            curves[key] = np.where(blocked, np.nan, curves['electron_' + other[len('lim_sigma_e_'):]])
            references[key], targets[key] = 'sigma_e', other
            if np.isfinite(curves[key]).any():
                upper_keys.append(key)
    fermi_rate = fermi_rate_column or choose(cols, ['Fermi_model_sigmav','tot_SM_xsec','tot_Xsec','taacsID'])
    pbar_rate = pbar_rate_column or choose(cols, ['AMS02_pbar_sigmav_model','AMS02_pbar_model_sigmav'])
    gce_rate = gce_rate_column or choose(cols, ['GCE_model_sigmav'])
    pbar_limit = choose(cols, ['AMS02_pbar_sigmav_UL95','AMS02_pbar_sigmav'])
    add('dwarfs', fermi_rate, numeric(cols, 'Fermi_sigmav'), id_power, True)
    add('pbar', pbar_rate, numeric(cols, pbar_limit), id_power, True)
    if __package__:
        from .plot_sigmav_limits import strongest_channel_limits
    else:
        try:
            from plot_sigmav_limits import strongest_channel_limits
        except ImportError:
            from plotting.plot_sigmav_limits import strongest_channel_limits
    for experiment in ('dwarfs', 'pbar'):
        if np.isfinite(curves[experiment]).any():
            continue
        rate, upper = strongest_channel_limits(cols, experiment, runs_dir=runs_dir)
        if upper is not None:
            rate_key = experiment+'_model_total_rate'
            cols[rate_key] = rate
            targets[experiment] = 'Strongest individual bound at fixed branching fractions'
            add(experiment, rate_key, upper, id_power, True)
    rate_only = (np.all(cols.get('indirect_mode', ['']) == 'sigmav')
                 or ('indirect_mode' not in cols and any(k.startswith('AMS02_pbar_limit#') for k in cols)
                     and pbar_limit is None))
    gce_columns = {} if rate_only else cols
    _, best, minus, plus, upper, methods, notes = gce_limits(
        gce_columns,len(x),runs_dir,upper_column=gce_upper_column)
    add('gce_best', gce_rate, best, id_power)
    add('gce_lo68', gce_rate, best-minus, id_power)
    add('gce_hi68', gce_rate, best+plus, id_power)
    add('gce_ul95', gce_rate, upper, id_power, not no_gce_in_envelope)
    if choose(cols, [relic_rate_column]):
        add('relic_target', relic_rate_column, relic_target, relic_power)
        relic_method = 'freezeout_rate'
    else:
        omega = choose(cols, ['Omegah^2','Omegah2','omegah2','Omega','omega'])
        abundance = numeric(cols, omega)
        inverse = None if abundance is None else 1./positive(abundance)
        cols['inverse_relic_abundance'] = inverse if inverse is not None else np.full(len(x), np.nan)
        add('relic_target', 'inverse_relic_abundance', 1./.12, relic_power)
        relic_method = 'inverse_abundance_approximation'


    envelope = np.full(len(x),np.nan)
    sections = [np.arange(len(x))]
    if upper_keys:
        stack = np.array([curves[k] for k in upper_keys])
        available = np.any(np.isfinite(stack),axis=0)
        envelope[available] = np.nanmin(stack[:,available],axis=0)
        # A limit that ends at the edge of its tabulated coverage must not
        # be interpolated towards the bound from a different experiment.
        owner = np.argmin(np.where(np.isfinite(stack),stack,np.inf),axis=0)
        left, right = np.arange(len(x)-1), np.arange(1,len(x))
        gap = (owner[left] != owner[right]) & (~np.isfinite(stack[owner[left],right]) |
                                              ~np.isfinite(stack[owner[right],left]))
        sections = np.split(np.arange(len(x)), np.flatnonzero(gap)+1)
    usable = any(np.isfinite(y).any() for y in curves.values())
    if not usable:
        print('No usable coupling constraints'+(' for '+context if context else '')+
              '; writing the table and metadata without a PDF.')
    curves['upper_envelope'] = envelope
    prefix = root/((stem or input_path.stem)+'_coupling_mass')
    table = Path(str(prefix)+'.csv')
    mass_columns = [key for key in cols if key != mass_column and key.lower().startswith('mass#')]
    input_parameters = [key for key in parameter_columns(cols) if key != mass_column]
    with table.open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['run',mass_column,*input_parameters,'benchmark_coupling',*curves,'gce_ul95_method'])
        for i,m in enumerate(x):
            writer.writerow([cols.get('run',['']*len(x))[i],m,*[cols[key][i] for key in input_parameters],
                             '' if normalized else ref[i],
                             *[y[i] if np.isfinite(y[i]) else '' for y in curves.values()],methods[i]])

    if usable:
        plt = plot_style(show)
        fig, ax = plt.subplots(figsize=FIGSIZE,constrained_layout=True)
        plotted_styles = []
        def draw(key,label,color,ls='-',lw=LINEWIDTH):
            y = curves[key]
            if np.isfinite(y).any():
                marker = 'o' if np.isfinite(y).sum() == 1 else None
                if color is None:
                    used = {style['color'] for style in plotted_styles}
                    color = next((hue for hue in CURVE_COLORS if hue not in used),
                                 curve_style(len(plotted_styles))[0])
                plotted_styles.append(dict(curve=key,color=color,marker=marker,linestyle=ls))
                ax.plot(x,y,marker=marker,ms=MARKERSIZE,lw=lw,label=label,color=color,ls=ls)
        draw('dwarfs','Fermi-LAT dwarfs','#0077BB','-')
        draw('pbar','AMS-02 antiprotons','#882255','--')
        draw('gce_best','GCE best fit','#007F69','-.')
        valid = np.isfinite(curves['gce_lo68']) & np.isfinite(curves['gce_hi68'])
        if valid.any() and not repeated:
            band_color = next((style['color'] for style in plotted_styles if style['curve']=='gce_best'), '#C45A00')
            ax.fill_between(x,curves['gce_lo68'],curves['gce_hi68'],where=valid,alpha=.14,color=band_color,
                            label=r'GCE fixed-mass $\Delta\chi^2=1$')
        if np.isfinite(curves['gce_ul95']).any():
            approximate = methods=='quadratic_approx'
            curves['gce_exact_plot'] = np.where(~approximate,curves['gce_ul95'],np.nan)
            curves['gce_approx_plot'] = np.where(approximate,curves['gce_ul95'],np.nan)
            draw('gce_exact_plot','GCE upper limit','#C45A00',':')
            draw('gce_approx_plot','GCE upper limit (approx.)','#6F54A3',(0,(6,2,1,2)))
            del curves['gce_exact_plot'],curves['gce_approx_plot']
        draw('relic_target',r'Reference from $\langle\sigma v\rangle(x_f)$','#65574e','--',LINEWIDTH)
        for key, label, color, linestyle in dd_lines:
            draw(key, label, color, linestyle)
        if np.isfinite(envelope).any() and not repeated:
            if not rate_only or set(upper_keys)-{'dwarfs', 'pbar'}:
                first = True
                for segment in sections:
                    if np.isfinite(envelope[segment]).any():
                        ax.plot(x[segment], envelope[segment], '-', lw=LINEWIDTH, color='#181b20',
                                label='Strongest upper bound' if first else None)
                        first = False
            style_axes(ax,mass_label(mass_column, cols),'')
            ax.autoscale_view()
            ymin,ymax = ax.get_ylim()
            for segment in sections:
                ax.fill_between(x[segment],envelope[segment],ymax,where=np.isfinite(envelope[segment]),
                                color='#445264',alpha=.08,zorder=0)
            ax.set_ylim(ymin,ymax)
        axis_label = xlabel or mass_label(mass_column, cols)
        if np.isfinite(curves['relic_target']).any():
            axis_label += '\nFreeze-out target approximate near resonances and thresholds.'
        style_axes(ax,axis_label,r'Coupling ratio $g/g_{\rm ref}$' if normalized else r'Coupling $g$')
        if any(key.startswith(('SigmaN_fog_', 'R_fog')) for key in curves if np.isfinite(curves[key]).any()):
            fig.supxlabel('NeutrinoFog: github.com/cajohare/NeutrinoFog; O\'Hare (2021), arXiv:2109.03116\n'
                          'Xe reference boundary; not an exclusion', fontsize=7)
        compact_legend(ax, context or None, fontsize=11)
        save_figure(plt,fig,Path(str(prefix)+'.pdf'),show)
    meta = {'reference_coupling':coupling,'coupling_column':coupling_column,'axis_is_g_over_gref':normalized,
            'mass_column':mass_column,'other_mass_columns':mass_columns, 'input_parameters':input_parameters,
            'plot_created':usable, 'plot_styles':plotted_styles if usable else [],
            'slice':context,'relic_target_method':relic_method, 'repeated_x_scatter':repeated,
            'powers':{'direct':dd_nucleon_power,'electron':dd_electron_power,'indirect':id_power,'freezeout':relic_power},
            'rate_columns':references,'limit_columns':targets,
            'electron_limit_column':primary_electron,
            'direct_reference_sources': {'XENONnT_2025': 'RAPIDD lib/experiments/XENONnT: arXiv:2409.17868 Fig. 3, SI and SD-n, 3 - 12 GeV', 'XENONnT_2026': 'RAPIDD lib/experiments/XENONnT: arXiv:2601.11296 Fig. 4, SI and SD-n, 3 - 8 GeV', 'XLZD': 'RAPIDD lib/experiments/XLZD: SI arXiv:2410.17137, SD arXiv:2203.02309; projected median 90% CL, rescaled to rhoDM', 'neutrino_fog': 'https://github.com/cajohare/NeutrinoFog; arXiv:2109.03116; xenon, rescaled to rhoDM; reference, not exclusion'},
            'envelope_inputs':upper_keys,'relic_target_cm3_s':relic_target,
            'GCE_upper_limit_methods':{k:int(np.sum(methods==k)) for k in sorted(set(methods)-{''})},
            'notes':notes+['Envelope = strongest available individual constraint, no joint likelihood.',
                           'Full DM density assumed; spectra, branching fractions and halo settings fixed at each mass.',
                           'Thermal target is an approximate freeze-out criterion, unreliable near thresholds, resonances or with coannihilation.']}
    Path(str(prefix)+'.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
    return curves,meta


def generate(input_path, *, select=None, group_by=None, **kwargs):
    input_path = Path(input_path)
    axis, slices = scan_slices(read_scan(input_path), kwargs.get('mass_column'), select, group_by)
    kwargs['mass_column'] = axis
    results = {}
    for suffix, context, cols in slices:
        results[context or 'all'] = _generate(input_path, columns=cols, stem=input_path.stem+suffix,
                                              context=context, **kwargs)
    if len(slices) == 1:
        return next(iter(results.values()))
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('--outdir',type=Path)
    p.add_argument('--mass-column','--x-column',dest='mass_column')
    p.add_argument('--xlabel', help='Override the mass-axis label')
    p.add_argument('--dd-electron-power', type=float,
                   help='DM-electron cross-section scaling exponent (default: --dd-nucleon-power)')
    p.add_argument('--electron-limit-column', help='Electron convention included in the envelope (default: lim_sigma_e_XENONnT_2026_rescaled, '
                   'the limits rescaled to the model, sigma_e/R_DD_e; lim_sigma_e_XENONnT_2026 for the published ones)')
    group = p.add_mutually_exclusive_group()
    group.add_argument('--coupling','--g-ref',type=float,help='Benchmark coupling used to produce the scan')
    group.add_argument('--coupling-column',help='Use a per-mass benchmark coupling column instead')
    p.add_argument('--dd-nucleon-power', type=float, default=4.,
                   help='DM-nucleon signal scaling exponent, R_DD ~ g^n (default: 4)')
    for name in ('id','relic'):
        p.add_argument('--'+name+'-power',type=float,default=None if name=='relic' else 4.)
    p.add_argument('--relic-target',type=float,default=3e-26,help='Thermal target [cm^3/s]')
    p.add_argument('--relic-rate-column',default='sigmav(xf)')
    for name in ('fermi','pbar','gce'):
        p.add_argument('--'+name+'-rate-column')
    p.add_argument('--gce-upper-column')
    p.add_argument('--runs-dir',type=Path)
    p.add_argument('--no-gce-in-envelope',action='store_true',help='Show GCE separately from the exclusion envelope')
    p.add_argument('--select', action='append', help='Fix COLUMN=VALUE; repeat as needed')
    p.add_argument('--group-by', nargs='+', help='Separate curves by these scanned parameters')
    p.add_argument('--show',action='store_true')
    try:
        args = vars(p.parse_args())
        generate(args.pop('input'),**args)
    except (ValueError,OSError,ImportError) as error:
        p.error(str(error))


if __name__ == '__main__':
    main()
