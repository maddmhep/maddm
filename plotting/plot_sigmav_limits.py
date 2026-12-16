#!/usr/bin/env python3
"""Plot MadDM scan results and integrate available per-run source spectra.

Example: python plot_sigmav_limits.py scan_run_03.txt --outdir figures
If run folders are elsewhere, add --runs-dir /path/to/output.
Requires NumPy and Matplotlib.
Use --mass-column 'mass#9000005' (or --x-column) to choose the axis.
Use --select 'BLOCK#1=0.1' to fix parameters; repeat for additional selections.
Repeated x values are split by the other scanned inputs automatically.
Use --group-by COLUMN [COLUMN ...] to choose slices explicitly.
Only available analyses are plotted; nonpositive/sentinel values are omitted on log axes.
"""
import argparse
import ast
import csv
import json
import math
from pathlib import Path
import re

import numpy as np


SPECIES = {
    'gammas': r'$\gamma$',
    'neutrinos_e': r'$\nu_e$',
    'neutrinos_mu': r'$\nu_\mu$',
    'neutrinos_tau': r'$\nu_\tau$',
    'neutrinos_total': r'$\nu$ (all flavors)',
    'positrons': r'$e^+$',
    'antiprotons': r'$\bar p$',
    'antideuterons': r'$\overline{\mathrm{D}}$',
}
NU = ('neutrinos_e', 'neutrinos_mu', 'neutrinos_tau')
SOURCE_SPECIES = [s for s in SPECIES if s != 'neutrinos_total']
# 95% one-sided normal quantile squared (profile-likelihood convention).
DELTA95 = 2.705543454095404


if __package__:
    from .maddm_plot_style import FIGSIZE, LINEWIDTH, MARKERSIZE, CURVE_COLORS, CURVE_LINESTYLES, curve_style, plot_style, style_axes, compact_legend, inside_legend, scan_legend
else:
    try:
        from maddm_plot_style import FIGSIZE, LINEWIDTH, MARKERSIZE, CURVE_COLORS, CURVE_LINESTYLES, curve_style, plot_style, style_axes, compact_legend, inside_legend, scan_legend
    except ModuleNotFoundError:
        from plotting.maddm_plot_style import FIGSIZE, LINEWIDTH, MARKERSIZE, CURVE_COLORS, CURVE_LINESTYLES, curve_style, plot_style, style_axes, compact_legend, inside_legend, scan_legend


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


# DM-nucleon ratios of the scans of MadDM (model signal / signal at the limit, excluded if > 1): (column, label)
DD_RATIOS = (('R_DD_LZ', 'LZ (2024)'), ('R_DD_PICO', 'PICO-60 (2019); SD proton'),
             ('R_DD_XENONnT_2025', 'XENONnT (2025)'), ('R_DD_XENONnT_2026', 'XENONnT (2026)'),
             ('R_DD_XLZD', 'XLZD (projected)'), ('R_fog_Xe', 'Xe neutrino fog (reference)'))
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


# DM-nucleon cross sections of the model and the ratios of their rescaled limits sigma_X / R: (ratio column,
# experiment key, label, line style)
DD_RESCALED = (('R_DD_LZ', 'LZ', 'LZ (2024)', '--'), ('R_DD_PICO', 'PICO', 'PICO-60 (2019)', '--'),
               ('R_DD_XENONnT_2025', 'XENONnT_2025', 'XENONnT (2025)', '-.'),
               ('R_DD_XENONnT_2026', 'XENONnT_2026', 'XENONnT (2026)', '-.'),
               ('R_DD_XLZD', 'XLZD', 'XLZD (projected)', ':'), ('R_fog_Xe', 'fog', 'Xe neutrino fog', ':'))
DD_MODEL = (('SI_p', 'SI proton'), ('SI_n', 'SI neutron'), ('SD_p', 'SD proton'), ('SD_n', 'SD neutron'))


def dd_rescaled_columns(cols):
    """Adds to cols the limits rescaled to the model, lim_sigmaN_<X>_resc_<E> = sigmaN_<X> / R_E (E: LZ, PICO,
    XENONnT_2025, XENONnT_2026, XLZD and the xenon fog with R_fog_Xe; NaN where sigma_X <= 0 or R <= 0), and returns
    [(column, label, props)]: for each cross section X with some sigma_X > 0, the model column followed by its
    rescaled limits (ls '--' for LZ and PICO-60, '-.' for XENONnT, ':' for XLZD and the fog). Scans without R_DD_*
    columns give []."""
    ratios = [r for r in DD_RESCALED if r[0] in cols]
    if not ratios:
        return []
    entries = []
    for X, what in DD_MODEL:
        if 'sigmaN_' + X not in cols:
            continue
        sigma = np.asarray(cols['sigmaN_' + X], float)
        model = np.any(np.isfinite(sigma) & (sigma > 0))
        if model:
            entries.append(('sigmaN_' + X, 'Model; ' + what, {'ls': '-'}))
        for column, exp, label, ls in ratios:
            R = np.asarray(cols[column], float)
            ok = np.isfinite(sigma) & (sigma > 0) & np.isfinite(R) & (R > 0)
            key = 'lim_sigmaN_%s_resc_%s' % (X, exp)
            cols[key] = np.where(ok, sigma / np.where(ok, R, 1.), np.nan)
            if model:
                entries.append((key, '%s rescaled; %s' % (label, what), {'ls': ls}))
    return entries


def electron_label(key):
    return {'lim_sigma_e_XENONnT_2026': 'XENONnT (2026); published convention',
            'lim_sigma_e_XENONnT_2026_rescaled': 'XENONnT (2026); rescaled to the model',
            'lim_sigma_e_XENON10': 'XENON10; S2-only',
            'lim_sigma_e_XENON1T': 'XENON1T; S2-only',
            'lim_sigma_e_DAMICM': 'DAMIC-M; Si, QCDark',
            'lim_sigma_e_DAMICM_rescaled': 'DAMIC-M; rescaled to the model',
            'lim_sigma_e_DS50': 'DarkSide-50; Ar',
            'lim_sigma_e_DS50_rescaled': 'DarkSide-50; rescaled to the model'}.get(key, key.replace('lim_sigma_e_', '').replace('_', ' '))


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


def add_gce_run_results(cols, runs_dir):
    """Recover missing fit observables from the JSON of the corresponding run."""
    fields = {
        'GCE_sigmav_best': ('sigmav_best_cm3s', 'GCE_sigmav_best_fit'),
        'GCE_sigmav_error_minus': ('error_minus_cm3s', 'GCE_sigmav_error'),
        'GCE_sigmav_error_plus': ('error_plus_cm3s', 'GCE_sigmav_error'),
        'GCE_sigmav_UL95': ('sigmav95_cm3s', 'GCE_sigmav_ul95', 'GCE_sigmav_upper95'),
        'GCE_chi2': ('chi2',),
        'GCE_ndof': ('ndof',),
        'GCE_model_sigmav': ('model_sigmav_cm3s',),
    }
    runs = cols.get('run', [])
    if not len(runs) or runs_dir is None:
        return
    missing = {}
    for key, (_, *aliases) in fields.items():
        values = numeric(cols, key)
        if values is None:
            values = next((numeric(cols, alias) for alias in aliases if numeric(cols, alias) is not None),
                          np.full(len(runs), np.nan))
        missing[key] = ~np.isfinite(values) | (values < 0)
    for i in np.flatnonzero(np.any(list(missing.values()), axis=0)):
        folder = run_folder(runs_dir, runs[i])
        if folder is None:
            continue
        try:
            fit = json.loads((folder/'GCE_fit.json').read_text())
        except (OSError, ValueError):
            continue
        if not isinstance(fit, dict) or fit.get('status') != 'ok':
            continue
        for key, (field, *aliases) in fields.items():
            value = fit.get(field)
            if not missing[key][i] or not isinstance(value, (int, float)) or not np.isfinite(value):
                continue
            if numeric(cols, key) is None:
                existing = next((numeric(cols, alias) for alias in aliases if numeric(cols, alias) is not None),
                                np.full(len(runs), np.nan))
                cols[key] = existing.copy()
            cols[key][i] = value


def gce_profile(cols, mass, best):
    """Select comparable fits and keep the minimum chi-square at each mass."""
    chi = numeric(cols, 'GCE_chi2')
    if chi is None:
        return None
    valid = np.isfinite(best) & np.isfinite(chi) & (chi >= 0) & (best >= 0)
    ndof = numeric(cols, 'GCE_ndof')
    if ndof is not None and np.any(valid & np.isfinite(ndof) & (ndof > 0)):
        groups = [valid & (ndof == n) for n in np.unique(ndof[valid & (ndof > 0) & np.isfinite(ndof)])]
        compatible = max(groups, key=lambda group: (len(np.unique(mass[group])), int(group.sum())))
    else:
        compatible = valid
    if not np.any(compatible):
        return None
    j = int(np.argmin(np.where(compatible, chi, np.inf)))
    # A mass with no compatible fit is a gap; never interpolate across it.
    grid = np.unique(mass)
    indices = np.full(len(grid), -1, dtype=int)
    for i, m in enumerate(grid):
        idx = np.flatnonzero((mass == m) & compatible)
        if len(idx):
            indices[i] = idx[np.argmin(chi[idx])]
    values = np.where(indices >= 0, chi[indices], np.nan)
    center = int(np.searchsorted(grid, mass[j]))
    target = chi[j] + 1

    def crossing(direction):
        i = center
        while 0 <= i+direction < len(grid):
            k = i + direction
            if not np.isfinite(values[k]):
                return None
            if values[k] >= target:
                t = (target-values[i])/(values[k]-values[i])
                return float(np.exp((1-t)*np.log(grid[i])+t*np.log(grid[k])))
            i = k
        return None

    return j, grid, indices, values, crossing(-1), crossing(1), int(np.sum(valid & ~compatible))


def spectrum_integral(path, min_x=None):
    """Integrate histogram densities over the tabulated log10(x) bins."""
    a = np.loadtxt(path, ndmin=2, usecols=(0, 1))
    t, y = a.T
    if len(t) < 2 or not np.all(np.isfinite(a)) or np.any(np.diff(t) <= 0) or np.any(y < 0):
        raise ValueError('Expected an ordered log10(x) grid with nonnegative yields')
    edges = np.r_[t[0]-(t[1]-t[0])/2, (t[1:]+t[:-1])/2, t[-1]+(t[-1]-t[-2])/2]
    left = edges[0] if min_x is None else max(edges[0], np.log10(min_x))
    if left >= edges[-1]:
        return None, (float(edges[0]), float(edges[-1]))
    widths = np.maximum(0., edges[1:]-np.maximum(edges[:-1], left))
    return float(np.dot(y, widths)), (float(left), float(edges[-1]))


def multiplicities(cols, mass, runs_dir, output, method=None, min_x=None):
    if min_x is not None and (not np.isfinite(min_x) or not 0 < min_x < 1):
        raise ValueError('--min-x must be between 0 and 1')
    results = {s: np.full(len(mass), np.nan) for s in SPECIES}
    rows, notes, methods = [], [], set()
    matched_folders = 0
    for i, run in enumerate(cols.get('run', [None]*len(mass))):
        folder = run_folder(runs_dir, run)
        if folder is None:
            continue
        matched_folders += 1
        candidates = {}
        for s in SOURCE_SPECIES:
            prefix = s+'_spectrum_'
            for path in folder.glob(prefix+'*.dat'):
                key = path.stem[len(prefix):]
                candidates.setdefault(key, {})[s] = path
        if method:
            use = next((k for k in sorted(candidates) if k.lower() == method.lower()), None)
        else:
            priority = {'pythia8': 0, 'vincia': 1, 'cosmixs': 2, 'pppc4dmid': 3}
            use = min(candidates, key=lambda k: (-len(candidates[k]), priority.get(k.lower(), 99), k), default=None)
        if not use:
            continue
        methods.add(use)
        bounds = {}
        for s, path in candidates[use].items():
            try:
                value, span = spectrum_integral(path, min_x)
            except (OSError, ValueError) as error:
                notes.append(f'{run}/{path.name}: {error}')
                continue
            if value is None:
                continue
            results[s][i], bounds[s] = value, span
            rows.append((run, mass[i], use, s, value, *span))
        # Report a total only if all three flavors cover the same range.
        if all(s in bounds for s in NU) and np.allclose([bounds[s] for s in NU], bounds[NU[0]], atol=1e-7, rtol=0):
            total = sum(results[s][i] for s in NU)
            results['neutrinos_total'][i] = total
            rows.append((run, mass[i], use, 'neutrinos_total', total, *bounds[NU[0]]))
    if rows:
        with output.open('w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['run', 'mass_GeV', 'method', 'species', 'N_per_annihilation', 'log10_x_min', 'log10_x_max'])
            writer.writerows(rows)
    if len(methods) > 1:
        notes.append('Multiple spectrum backends used; select --spectrum-method for a uniform comparison.')
    return results, {'matched_run_folders': matched_folders, 'integrals': len(rows), 'methods': sorted(methods),
                     'min_x': min_x, 'notes': notes, 'table': output.name if rows else None}


def channels(columns, explicit=None):
    if explicit:
        return [k for k in explicit if numeric(columns, k) is not None]
    keys = [k for k in columns if k.startswith('taacsID#')]
    if keys:
        return keys
    return [k for k in columns if 'lim_'+k in columns and
            not k.startswith(('lim_', 'AMS02_', 'GCE_', 'sigmaN_', 'sigmaP_', 'sigma_'))]



PARTICLE_LABELS = {
    1: 'd', 2: 'u', 3: 's', 4: 'c', 5: 'b', 6: 't',
    11: r'e^-', -11: r'e^+', 13: r'\mu^-', -13: r'\mu^+',
    15: r'\tau^-', -15: r'\tau^+',
    12: r'\nu_e', 14: r'\nu_\mu', 16: r'\nu_\tau',
    21: 'g', 22: r'\gamma', 23: 'Z', 24: r'W^+', -24: r'W^-', 25: 'h',
}
for pdg in (1, 2, 3, 4, 5, 6, 12, 14, 16):
    PARTICLE_LABELS[-pdg] = r'\bar{' + PARTICLE_LABELS[pdg] + '}'

# The process suffixes also identify standard channels in copied scan files
# where the process metadata is unavailable.
SUFFIX_STATES = {
    'ddx': (1, -1), 'uux': (2, -2), 'ssx': (3, -3), 'ccx': (4, -4),
    'bbx': (5, -5), 'ttx': (6, -6), 'emep': (-11, 11),
    'mummup': (-13, 13), 'tamtap': (-15, 15), 'wpwm': (24, -24),
    'vevex': (12, -12), 'vmvmx': (14, -14), 'vtvtx': (16, -16),
    'gg': (21, 21), 'aa': (22, 22), 'az': (22, 23), 'ah': (22, 25),
    'zz': (23, 23), 'hh': (25, 25), 'hz': (25, 23), 'zh': (23, 25),
}


def process_map(runs_dir):
    if runs_dir is not None:
        try:
            path = Path(runs_dir).parent/'matrix_elements/proc_characteristics'
            row = next(line for line in path.read_text().splitlines()
                       if line.partition('=')[0].strip() == 'processes_names_map')
            return ast.literal_eval(row.partition('=')[2].strip())
        except (OSError, StopIteration, SyntaxError, ValueError):
            pass
    return {}


def channel_label(column, processes):
    name = column.split('#', 1)[-1]
    suffix = name.rsplit('_', 1)[-1]
    final = processes.get(name, '').partition('>')[2] or suffix
    if re.fullmatch(r'-?\d+(?:[.\s]+-?\d+)+', final.strip()):
        states = tuple(map(int, re.findall(r'-?\d+', final)))
    else:
        states = SUFFIX_STATES.get(suffix.lower(), ())
    if states and all(pdg in PARTICLE_LABELS for pdg in states):
        if states in ((11, -11), (13, -13), (15, -15), (-24, 24)):
            states = states[::-1]
        return '$' + ' '.join(PARTICLE_LABELS[pdg] for pdg in states) + '$'
    return name


def dwarf_limit_curves(columns, explicit=None, channel_columns=None, runs_dir=None):
    """Use the combined result when available, or plot the separate channel bounds."""
    combined = choose(columns, [explicit or 'Fermi_sigmav'])
    if combined or explicit:
        return [(combined, 'Fermi-LAT dwarfs', {'color':'#E69F00'})] if combined else []

    channel_keys = channels(columns, channel_columns)
    processes = process_map(runs_dir)
    if any(key.startswith('line_') and '_peak_' in key for key in columns):
        # Per-channel line and dwarf limits share the scan column prefix.
        channel_keys = [key for key in channel_keys if key.split('#', 1)[-1] in processes and
                        '22' not in re.findall(r'-?\d+', processes[key.split('#', 1)[-1]].partition('>')[2])]

    return [('lim_'+key, 'Fermi-LAT dwarfs: '+channel_label(key, processes), {})
            for key in channel_keys if choose(columns, ['lim_'+key])]


def channel_envelope(columns, rate_columns, limit_columns, total=None):
    """Strongest individual constraint on the total rate at fixed branching fractions."""
    if not rate_columns:
        return None, None
    rates = np.asarray([numeric(columns, key) for key in rate_columns])
    if total is None:
        complete = np.all(np.isfinite(rates) & (rates >= 0), axis=0)
        total = np.where(complete, rates.sum(axis=0), np.nan)
    envelope = np.full(total.shape, np.inf)
    for partial, limit_key in zip(rates, limit_columns):
        limit = numeric(columns, limit_key)
        if limit is None:
            continue
        valid = np.isfinite(partial) & (partial > 0) & np.isfinite(limit) & (limit > 0)
        ratio = np.full(total.shape, np.inf)
        np.divide(limit, partial, out=ratio, where=valid)
        np.minimum(envelope, ratio, out=envelope)
    total = positive(total)
    return total, positive(total*np.where(np.isfinite(envelope), envelope, np.nan))


def strongest_channel_limits(columns, experiment, *, channel_columns=None, runs_dir=None):
    """Return the matching model total and the envelope for a rate-only scan."""
    if experiment == 'dwarfs':
        limit_columns = [key for key, _, _ in dwarf_limit_curves(
            columns, channel_columns=channel_columns, runs_dir=runs_dir) if key.startswith('lim_')]
        rate_columns = [key[4:] for key in limit_columns]
        total = numeric(columns, choose(columns, ['tot_Xsec', 'taacsID', 'tot_SM_xsec']))
        if total is None and not any(k.startswith('line_') and '_peak_' in k for k in columns):
            rate_columns = [key for key in channels(columns, channel_columns) if numeric(columns, key) is not None]
            limit_columns = ['lim_'+key for key in rate_columns]
    elif experiment == 'pbar':
        rate_columns = [key for key in columns if key.startswith('AMS02_pbar_model#')
                        and numeric(columns, key) is not None]
        limit_columns = [key.replace('_model#', '_limit#', 1) for key in rate_columns]
        total = None  # The MW partial rates must supply the MW branching fractions.
    else:
        raise ValueError('Unknown experiment '+experiment)
    pairs = [(r, l) for r, l in zip(rate_columns, limit_columns) if numeric(columns, r) is not None]
    return channel_envelope(columns, [r for r, _ in pairs], [l for _, l in pairs], total)


def _generate(columns, outdir, stem='scan', mass_column=None, fermi_column=None, pbar_column=None,
             gce_column=None, gce_upper_column=None, total_column=None, channel_columns=None,
             thermal=False, show=False, runs_dir=None, spectrum_method=None, min_x=None,
              xlabel=None, context='', dm_mass_column=None):
    plt = plot_style(show)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    mass_column, x, cols = sort_scan(rename_legacy_columns(columns), mass_column)
    repeated = len(np.unique(x)) < len(x)
    manifest = {'x_column': mass_column, 'points': len(x), 'repeated_x_scatter': False, 'repeated_x_values': repeated, 'plots': {}, 'skipped': []}
    manifest['incomplete_indirect_columns'] = [key for key in cols
        if key.endswith('_omitted_sigmav') and np.any(np.asarray(cols[key], float) > 0)]
    xlabel = xlabel or mass_label(mass_column, cols)

    def plot(kind, curves, ylabel, title, band=None):
        entries = []
        for key, label, props in curves:
            y = numeric(cols, key)
            if y is not None and np.any(np.isfinite(positive(y))):
                entries.append((key, positive(y), label, props))
        if not entries:
            manifest['skipped'].append(kind)
            return
        fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
        styles = []
        for index, (key, y, label, props) in enumerate(entries):
            color, marker = curve_style(index)
            fmt = dict(color=color, marker=None, lw=LINEWIDTH,
                       ls=CURVE_LINESTYLES[index % len(CURVE_LINESTYLES)])
            fmt.update(props)
            if np.count_nonzero(np.isfinite(y)) == 1:
                fmt.update(marker='o', markersize=MARKERSIZE)
            line, = ax.plot(x, y, label=label, **fmt)
            styles.append(dict(column=key, color=fmt['color'], marker=fmt['marker'], linestyle=fmt['ls']))
            if band is not None and key == band[0] and not repeated:
                lo, hi = band[1:]
                ax.fill_between(x, positive(y-lo), positive(y+hi), color=line.get_color(), alpha=.17,
                                label=r'GCE fixed-mass $\Delta\chi^2=1$')
        style_axes(ax, xlabel, ylabel)
        if kind in ('dd_comparison', 'dd_ratios') and any(key.startswith(('SigmaN_fog_', 'R_fog')) for key, *_ in entries):
            fig.supxlabel('NeutrinoFog: github.com/cajohare/NeutrinoFog; O\'Hare (2021), arXiv:2109.03116\n'
                          'Xe reference boundary; not an exclusion', fontsize=7)
        if kind == 'dd_comparison':
            compact_legend(ax, context or None)
        else:
            scan_legend(fig, ax, context or None, fontsize=14 if kind == 'branching_ratios' else 18)
        path = outdir/(stem+'_'+kind+'.pdf')
        save_figure(plt, fig, path, show)
        manifest['plots'][kind] = {'file': path.name, 'columns': [k for k, *_ in entries], 'styles':styles}

    f = choose(cols, [fermi_column or 'Fermi_sigmav'])
    p = choose(cols, [pbar_column] if pbar_column else ['AMS02_pbar_sigmav_UL95', 'AMS02_pbar_sigmav'])
    rate_only_tables = {}
    if f is None and not fermi_column:
        _, limit = strongest_channel_limits(cols, 'dwarfs', channel_columns=channel_columns,
                                            runs_dir=runs_dir)
        if limit is not None:
            f = 'Fermi_strongest_channel'
            cols[f] = limit
            rate_only_tables['dwarfs'] = f
    if p is None and not pbar_column:
        _, limit = strongest_channel_limits(cols, 'pbar')
        if limit is not None:
            p = 'AMS02_pbar_strongest_channel'
            cols[p] = limit
            rate_only_tables['pbar'] = p
    if rate_only_tables:
        manifest['rate_only_bounds'] = {
            'columns': rate_only_tables,
            'method': 'Minimum of the tabulated channel limits divided by the corresponding model branching fraction',
        }
    rate_only = (np.all(cols.get('indirect_mode', ['']) == 'sigmav')
                 or ('indirect_mode' not in cols and any(k.startswith('AMS02_pbar_limit#') for k in cols)
                     and 'pbar' in rate_only_tables))
    if rate_only:
        for key in list(cols):
            if key.startswith(('GCE_', 'GAPS_dbar_', 'AMS02_dbar_', 'flux_')):
                del cols[key]
    else:
        add_gce_run_results(cols, runs_dir)
    g, best, minus, plus, upper, method, notes = gce_limits(cols, len(x), runs_dir, gce_column, gce_upper_column)
    cols['GCE_fit_curve'] = best
    cols['GCE_UL_exact'] = np.where((method != '') & (method != 'quadratic_approx'), upper, np.nan)
    cols['GCE_UL_approx'] = np.where(method == 'quadratic_approx', upper, np.nan)
    plot('sigmav_limits', [
          (f, 'Fermi-LAT dwarfs', {'color':'#0077BB', 'ls':'-'}),
          (p, 'AMS-02 antiprotons', {'color':'#882255', 'ls':'--'}),
          ('GCE_fit_curve', 'GCE best fit', {'color':'#007F69','ls':'-.'}),
          ('GCE_UL_exact', 'GCE upper limit', {'color':'#C45A00','ls':':'}),
          ('GCE_UL_approx', 'GCE approximate upper limit', {'color':'#6F54A3','ls':(0,(6,2,1,2))})],
         r'$\langle\sigma v\rangle$ [cm$^3$ s$^{-1}$]', 'Annihilation limits',
         ('GCE_fit_curve', minus, plus))
    manifest['GCE_upper_limit'] = {'methods': {m:int(np.sum(method == m)) for m in sorted(set(method)-{''})},
                                   'delta_chi2': DELTA95, 'notes': notes}
    mass_axis = mass_column.lower().startswith('mass#') or mass_column.lower() in ('mdm','mass','mchi')
    profile = gce_profile(cols, x, best) if mass_axis else None
    if profile is not None:
        j, grid, indices, chi, lower, higher, incompatible = profile
        run = str(cols.get('run', ['']*len(x))[j])
        ndof = numeric(cols, 'GCE_ndof')
        profile_info = {'run': run, 'mass_column':mass_column, 'mass_best_scan':float(x[j]), 'mass_interval_delta_chi2_1':[lower,higher],
                        'sigmav_best_cm3_s':float(best[j]),
                        'sigmav_error_minus_cm3_s':float(minus[j]) if np.isfinite(minus[j]) else None,
                        'sigmav_error_plus_cm3_s':float(plus[j]) if np.isfinite(plus[j]) else None,
                        'chi2':float(numeric(cols,'GCE_chi2')[j]),
                        'ndof_at_fixed_mass':int(ndof[j]) if ndof is not None and np.isfinite(ndof[j]) and ndof[j] > 0 else None,
                        'incompatible_ndof_points':incompatible,
                        'mass_interval_method':'nearest crossings; piecewise linear interpolation in log mass'}
        manifest['GCE_best_fit'] = profile_info
        if incompatible:
            notes.append(f'GCE mass profile: omitted {incompatible} points with different or unavailable degrees of freedom.')
        fit_series = [np.where(indices >= 0, values[indices], np.nan) for values in (best, minus, plus)]
        manifest['plots'].update(plot_gce_profile(plt, outdir, stem, grid, *fit_series, chi,
                                                 profile_info, xlabel, show))
        folder = run_folder(runs_dir, run)
        if folder is not None and (folder/'GCE_spectrum.dat').is_file():
            try:
                manifest['plots']['gce_best_fit_sed'] = plot_gce_sed(plt, folder, outdir, stem, profile_info, show)
            except (OSError, ValueError) as error:
                notes.append(f'{run}: best-fit SED not plotted: {error}')
        else:
            notes.append(f'{run}: best-fit SED requires the saved GCE_spectrum.dat.')
            manifest['skipped'].append('gce_best_fit_sed')
    else:
        manifest['skipped'].extend(('gce_best_fit', 'gce_mass_profile', 'gce_best_fit_sed'))

    # scans with the ratios R_DD_*: the ratios against the exclusion threshold R = 1, and the cross sections of the
    # model; older scans: the cross sections against the published limits
    ratios = [(key, label, {'ls': ':' if key in ('R_DD_XLZD', 'R_fog_Xe') else '-'})
              for key, label in DD_RATIOS if key in cols]
    if ratios:
        cols['dd_exclusion_threshold'] = np.ones(len(x))
        plot('dd_ratios', ratios + [('dd_exclusion_threshold', 'Exclusion threshold (R = 1)',
                                     {'color': '#181b20', 'ls': '--'})],
             'Signal of the model / signal at the limit', 'Nuclear recoil: ratios to the limits (excluded if > 1)')
        plot('dd_cross_sections', [('sigmaN_' + X, label, {}) for X, label in
                                   (('SI_p', 'SI proton'), ('SI_n', 'SI neutron'), ('SD_p', 'SD proton'),
                                    ('SD_n', 'SD neutron'))],
             r'Nucleon cross section [cm$^2$]', 'Nuclear recoil: cross sections of the model')
    manifest['direct_reference_sources'] = {
        'XENONnT_2025': 'RAPIDD lib/experiments/XENONnT: arXiv:2409.17868 Fig. 3, SI and SD-n, 3 - 12 GeV',
        'XENONnT_2026': 'RAPIDD lib/experiments/XENONnT: arXiv:2601.11296 Fig. 4, SI and SD-n, 3 - 8 GeV',
        'XLZD': 'RAPIDD lib/experiments/XLZD: SI arXiv:2410.17137, SD arXiv:2203.02309; projected median 90% CL, rescaled to rhoDM',
        'neutrino_fog': 'https://github.com/cajohare/NeutrinoFog; arXiv:2109.03116; xenon, rescaled to rhoDM; NOT an exclusion'}
    # the model cross sections against the limits rescaled to the model, sigma_X / R (scans with R_DD_* only)
    plot('dd_comparison', dd_rescaled_columns(cols), r'Nucleon cross section [cm$^2$]',
         'Nuclear recoil: cross sections of the model and the limits rescaled to the model ($\\sigma/R$)')
    electrons = [(key, electron_label(key), {'ls':['--','-.',':'][i%3]})
                 for i,key in enumerate(k for k in cols if k.startswith('lim_sigma_e_'))]
    plot('electron_recoil', [('sigma_e', 'Prediction; DM–electron scattering', {'color':'#181b20'})]+electrons,
         r'Electron cross section [cm$^2$]', 'Electron recoil: prediction and experimental limits')
    omega = choose(cols, ['Omegah^2', 'Omegah2', 'omegah2', 'Omega', 'omega'])
    if omega:
        cols['observed_relic_density'] = np.full(len(x), .12)
    plot('relic_density', [(omega, r'Predicted $\Omega h^2$', {}),
                          ('observed_relic_density', r'Reference $\Omega h^2=0.12$', {'ls':'--','color':'#65574e'})],
         r'$\Omega h^2$', 'Relic density')
    plot('freezeout_rate', [('sigmav(xf)', r'Reported $\langle\sigma v\rangle$ at $x_f$', {})],
         r'$\langle\sigma v\rangle[x_f]$ [cm$^3$ s$^{-1}$]',
         r'Annihilation rate evaluated at reported $x_f$')
    events = [('GAPS_dbar_events','GAPS (0.1–0.3 GeV/n)'), ('AMS02_dbar_events_low','AMS-02 low (0.18–0.70 GeV/n)'),
              ('AMS02_dbar_events_high','AMS-02 high (2.0–4.2 GeV/n)'), ('AMS02_dbar_events_total','AMS-02 total')]
    for suffix in ('', '_thermal') if thermal else ('',):
        key = 'AMS02_dbar_events_total'+suffix
        low, high = (numeric(cols, 'AMS02_dbar_events_'+w+suffix) for w in ('low','high'))
        if low is not None and high is not None:
            existing = numeric(cols, key)
            existing = np.full(len(x), np.nan) if existing is None else existing
            cols[key] = np.where((existing >= 0) & np.isfinite(existing), existing,
                                 np.where((low >= 0)&(high >= 0), low+high, np.nan))
    event_curves = [(k,l,{}) for k,l in events]
    if thermal:
        event_curves += [(k+'_thermal',l+'; thermal',{'ls':':'}) for k,l in events]
    plot('dbar_events', event_curves, 'Expected signal events', 'Antideuteron signal forecasts')
    total = choose(cols, [total_column] if total_column else ['tot_Xsec','taacsID','tot_SM_xsec'])
    mw = choose(cols, ['AMS02_pbar_sigmav_model','AMS02_pbar_model_sigmav','AMS02_dbar_model_sigmav','GCE_model_sigmav'])
    plot('sigmav_total', [(total,'Theory total (continuum scan)',{}),(mw,'Theory total (Milky Way)',{'ls':'--'})],
         r'$\langle\sigma v\rangle_{\mathrm{tot}}$ [cm$^3$ s$^{-1}$]', 'Theoretical total annihilation rate')
    brcurves = []
    if total:
        processes = process_map(runs_dir)
        denominator = positive(numeric(cols, total))
        for k in channels(cols, channel_columns):
            values = numeric(cols, k)
            if values is None:
                continue
            cols['BR#'+k] = np.where(values >= 0, values/denominator, np.nan)
            brcurves.append(('BR#'+k, channel_label(k, processes), {}))
    plot('branching_ratios', brcurves, r'$\langle\sigma v\rangle_i/\langle\sigma v\rangle_{\rm tot}$', 'Channel branching fractions')
    manifest['branching_denominator'] = total

    if dm_mass_column is None:
        mass_options = [key for key in cols if key.lower().startswith('mass#') or
                        key.lower() in ('mdm','mass','mchi')]
        dm_mass_column = mass_column if mass_axis else (mass_options[-1] if mass_options else None)
    if rate_only:
        manifest['indirect_mode'] = 'sigmav'
        (outdir/(stem+'_plot_manifest.json')).write_text(json.dumps(manifest, indent=2, allow_nan=False)+'\n')
        return manifest
    spectrum_mass = numeric(cols, dm_mass_column) if dm_mass_column else np.full(len(x), np.nan)
    if dm_mass_column and spectrum_mass is None:
        raise ValueError('Missing DM mass column: '+dm_mass_column)
    manifest['source_mass_column'] = dm_mass_column
    mult, info = multiplicities(cols, spectrum_mass, runs_dir, outdir/(stem+'_source_multiplicities.csv'), spectrum_method, min_x)
    cols.update({'N#'+s: v for s,v in mult.items()})
    main_species = ['gammas','neutrinos_total','positrons','antiprotons','antideuterons']
    if any(np.any(np.isfinite(mult[s]) & ~np.isfinite(mult['neutrinos_total'])) for s in NU):
        for s in NU:
            cols['N#'+s] = np.where(np.isfinite(mult['neutrinos_total']), np.nan, mult[s])
        main_species += list(NU)
    plot('source_multiplicities', [('N#'+s,SPECIES[s],{}) for s in main_species],
         'Particles per annihilation', 'Integrated source multiplicities')
    manifest['source_multiplicities'] = info
    (outdir/(stem+'_plot_manifest.json')).write_text(json.dumps(manifest, indent=2, allow_nan=False)+'\n')
    if not info['matched_run_folders']:
        print('Source multiplicities: no matching run folders; supply --runs-dir if they are elsewhere.')
    for kind in manifest['skipped']:
        print('Skipped', kind, '(no usable data)')
    return manifest


def generate(columns, outdir, stem='scan', select=None, group_by=None, **kwargs):
    axis, slices = scan_slices(columns, kwargs.get('mass_column'), select, group_by)
    kwargs['mass_column'] = axis
    manifests = {}
    for suffix, context, cols in slices:
        manifests[context or 'all'] = _generate(cols, outdir, stem+suffix, context=context, **kwargs)
    if len(slices) == 1:
        return next(iter(manifests.values()))
    manifest = {'x_column':axis, 'slices':manifests, 'selections':select or []}
    (Path(outdir)/(stem+'_plot_manifest.json')).write_text(json.dumps(manifest, indent=2, allow_nan=False)+'\n')
    return manifest


def fit_text(info, with_chi=False):
    m, lo, hi = info['mass_best_scan'], *info['mass_interval_delta_chi2_1']
    name = r'$m_\chi$'
    if lo is not None and hi is not None:
        mass = name + r' $=%.3g^{+%.3g}_{-%.3g}$ GeV' % (m, hi-m, m-lo)
    else:
        mass = name + r' $=%.3g$ GeV' % m + '\n'
        mass += ('interval not bracketed' if lo is None and hi is None else
                 ('lower crossing %.3g GeV' % lo if hi is None else 'upper crossing %.3g GeV' % hi))
    r, a, b = (info['sigmav_best_cm3_s'], info['sigmav_error_minus_cm3_s'], info['sigmav_error_plus_cm3_s'])
    if r > 0 and a is not None and b is not None:
        exponent = math.floor(math.log10(r))
        q = 10.**exponent
        rate = r'$\langle\sigma v\rangle=(%.3g^{+%.3g}_{-%.3g})\times10^{%d}$ cm$^3$ s$^{-1}$' % (r/q,b/q,a/q,exponent)
    else:
        rate = r'$\langle\sigma v\rangle=%.3g$ cm$^3$ s$^{-1}$' % r
    result = mass+'\n'+rate
    if with_chi:
        result += '\n'+r'$\chi^2_{\min}=%.3g$' % info['chi2']
    return result


def plot_gce_profile(plt, outdir, stem, grid, best, minus, plus, chi, info, xlabel, show):
    """Publish the rate and the fit statistic as separate scan figures."""
    lower, upper = info['mass_interval_delta_chi2_1']
    brackets = [edge for edge in (lower, upper) if edge is not None]
    center = info['mass_best_scan']
    outputs = {}
    for name in ('gce_best_fit', 'gce_mass_profile'):
        fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
        if name == 'gce_best_fit':
            ax.plot(grid, positive(best), color='#C45A00', label='Best fit at each mass',
                    marker='o', ms=MARKERSIZE, lw=LINEWIDTH)
            ax.fill_between(grid, positive(best-minus), positive(best+plus),
                            color='#C45A00', alpha=.16, label=r'Fixed-mass $\Delta\chi^2=1$')
            ylabel = r'Best-fit $\langle\sigma v\rangle$ [cm$^3$ s$^{-1}$]'
        else:
            # Interpolate chi-square in log mass, matching the interval calculation.
            dense = np.unique(np.r_[np.geomspace(grid[0], grid[-1], max(200, 25*len(grid))), grid, brackets])
            ax.plot(dense, positive(np.interp(np.log(dense), np.log(grid), chi)),
                    color='#0077BB', label=r'Profile $\chi^2$')
            ax.plot(grid, positive(chi), ls='none', marker='o', ms=MARKERSIZE, color='#0077BB')
            ax.axhline(info['chi2']+1, color='#882255', ls='--', label=r'$\chi^2_{\rm min}+1$')
            ylabel = r'Profile $\chi^2$'
        ax.axvline(center, color='.18', ls=':', label='Best scan mass')
        for edge in brackets:
            ax.axvline(edge, color='.52', ls='--')
        if len(brackets) == 2:
            ax.axvspan(lower, upper, color='.55', alpha=.10, zorder=0)
        style_axes(ax, xlabel, ylabel)
        annotation = fit_text(info, with_chi=name == 'gce_mass_profile')
        inside_legend(ax, ncol=1, title=annotation, fontsize=14, min_fontsize=10, inside_only=True)
        path = outdir/(stem+'_'+name+'.pdf')
        save_figure(plt, fig, path, show)
        outputs[name] = {'file':path.name}
    return outputs


def plot_gce_sed(plt, folder, outdir, stem, info, show):
    a = np.loadtxt(folder/'GCE_spectrum.dat', ndmin=2)
    if a.shape[1] < 10:
        raise ValueError('GCE_spectrum.dat needs at least ten columns')
    y = a[:,3]
    used = (a[:,9]>0) & (y>0)
    fig, ax = plt.subplots(figsize=FIGSIZE,constrained_layout=True)
    ax.fill_between(a[:,0],positive(a[:,4]),positive(a[:,5]),color='#999999',alpha=.2,label='Systematic band')
    err = a[used,10] if a.shape[1] > 10 and np.all(a[used,10] >= 0) else None
    ax.errorbar(a[used,0],y[used],yerr=err,fmt='o',ms=MARKERSIZE,color='#444444',label='Fitted data')
    censored = (a[:,9]<=0) & (a[:,6]>0)
    if np.any(censored):
        ax.scatter(a[censored,0],a[censored,6],marker='v',s=MARKERSIZE**2,facecolors='none',edgecolors='#555555',label='Published upper limits')
    if (folder/'GCE_prompt_spectrum.dat').is_file():
        e, f = np.loadtxt(folder/'GCE_prompt_spectrum.dat', usecols=(0,2), ndmin=2).T
    else:
        e, f = a[:,0], a[:,8]
    ax.plot(e,positive(f),color='#C45A00',lw=LINEWIDTH,label='Best-fit prompt DM')
    style_axes(ax,r'Photon energy [GeV]',r'$E^2 d\Phi/dE$ [GeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]')
    inside_legend(ax, ncol=2, title=fit_text(info, True), fontsize=14, min_fontsize=10, inside_only=True)
    path = outdir/(stem+'_gce_best_fit_sed.pdf')
    save_figure(plt,fig,path,show)
    return {'file':path.name}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--outdir', type=Path)
    parser.add_argument('--mass-column','--x-column',dest='mass_column')
    for name in ('fermi','pbar','gce','gce-upper','total'):
        parser.add_argument('--'+name+'-column')
    parser.add_argument('--channel-columns',nargs='+',help='Override auto-detected partial-rate columns')
    parser.add_argument('--thermal',action='store_true',help='Also show relic-rescaled event forecasts')
    parser.add_argument('--runs-dir',type=Path,help='Directory containing the per-point run folders (default: scan directory)')
    parser.add_argument('--spectrum-method',help='Restrict source integration to this spectrum backend')
    parser.add_argument('--min-x',type=float,help='Lower integration cut on kinetic energy / DM mass')
    parser.add_argument('--select', action='append', help='Fix COLUMN=VALUE; repeat as needed')
    parser.add_argument('--group-by', nargs='+', help='Separate curves by these scanned parameters')
    parser.add_argument('--xlabel', help='Override the x-axis label')
    parser.add_argument('--dm-mass-column', help='Physical DM mass column for source-spectrum metadata')
    parser.add_argument('--show',action='store_true')
    args = parser.parse_args()
    kwargs = {k:v for k,v in vars(args).items() if k not in ('input','outdir')}
    kwargs['runs_dir'] = args.runs_dir or args.input.parent
    try:
        generate(read_scan(args.input),args.outdir or args.input.parent,args.input.stem,**kwargs)
    except (ValueError,OSError,ImportError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
