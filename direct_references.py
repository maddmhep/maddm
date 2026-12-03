"""Neutrino-fog references for the DM-nucleon cross sections (xenon) and for sigma_e (DM-electron, below).

The tables of C. A. J. O'Hare (github.com/cajohare/NeutrinoFog, arXiv:2109.03116) are downloaded
by `generate`/`add direct_detection` (or `install neutrino_fog`), never by `launch`.
They are interpolated in log mass/log cross section, without extrapolation, and rescaled by
FOG_RHO/rhoDM like the experimental limits: the fog is the cross section at which the DM signal
reaches a given rate in a xenon detector, and the DM rate scales as rhoDM * sigma
(standard halo model, rho_0 = 0.3 GeV/cm^3 in WIMPFuncs.dRdE of NeutrinoFog).
The fog is a reference boundary, not an exclusion limit.
"""
import bisect
import functools
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FOG_SOURCE = ('https://github.com/cajohare/NeutrinoFog; C. A. J. O\'Hare, '
              'Phys. Rev. Lett. 127, 251802 (2021), arXiv:2109.03116')
FOG_KEYS = ('neutrino_fog_SI', 'neutrino_fog_SD_p', 'neutrino_fog_SD_n')
FOG_FILES = dict(zip(FOG_KEYS, ('Xe_SI.txt', 'Xe_SDp.txt', 'Xe_SDn.txt')))
FOG_RHO = 0.3  # local DM density [GeV/cm^3] of the published tables


def fog_path(key, root=ROOT):
    return Path(root)/'NeutrinoFog'/'data'/'floors'/FOG_FILES[key]


@functools.lru_cache(maxsize=32)
def _table(path, mtime_ns):
    rows = []
    for line in Path(path).read_text().splitlines():
        line = line.split('#', 1)[0].strip()
        if not line:
            continue
        row = tuple(map(float, line.split()))
        if len(row) != 2 or any(not math.isfinite(x) or x <= 0 for x in row):
            raise ValueError('Invalid reference table: %s' % path)
        rows.append(row)
    if len(rows) < 2 or any(b[0] <= a[0] for a, b in zip(rows, rows[1:])):
        raise ValueError('Reference masses must be strictly increasing: %s' % path)
    return tuple(math.log10(r[0]) for r in rows), tuple(math.log10(r[1]) for r in rows)


def table(path):
    """(log10 masses, log10 cross sections) of a two-column table."""
    path = Path(path)
    return _table(str(path.resolve()), path.stat().st_mtime_ns)


def interpolate(path, mass):
    x, y = table(path)
    mass = float(mass)
    if not math.isfinite(mass) or mass <= 0:
        return -1.
    v = math.log10(mass)
    if v < x[0] or v > x[-1]:
        return -1.
    i = max(0, min(bisect.bisect_right(x, v)-1, len(x)-2))
    return 10.**(y[i]+(y[i+1]-y[i])*(v-x[i])/(x[i+1]-x[i]))


def rho_factor(rhoDM):
    rhoDM = float(rhoDM)
    if not math.isfinite(rhoDM) or rhoDM <= 0:
        raise ValueError('rhoDM must be positive, got %s' % rhoDM)
    return FOG_RHO/rhoDM


def evaluate(mass, rhoDM=FOG_RHO, root=ROOT):
    """Neutrino fog at the DM mass [cm^2], rescaled to rhoDM; -1 if unavailable or outside the tables."""
    values, warnings = {}, []
    factor = rho_factor(rhoDM)
    folder = fog_path(FOG_KEYS[0], root).parent
    if not folder.is_dir():
        values.update(dict.fromkeys(FOG_KEYS, -1.))
        values['DD_reference_warnings'] = ['Neutrino fog unavailable: %s is missing. Run `install neutrino_fog` '
                                           'at the MadDM prompt.' % folder]
        return values
    for key in FOG_KEYS:
        path = fog_path(key, root)
        if not path.is_file():
            values[key] = -1.
            warnings.append('%s unavailable: %s is missing. Run `install neutrino_fog` at the MadDM prompt.'
                            % (key, path))
            continue
        try:
            value = interpolate(path, mass)
        except (OSError, ValueError) as error:
            values[key] = -1.
            warnings.append('%s unavailable: %s' % (key, error))
            continue
        if value == -1.:
            warnings.append('DM mass %s GeV outside the %s table; no extrapolation.' % (mass, key))
        values[key] = value*factor if value > 0 else -1.
    values['DD_reference_warnings'] = warnings
    return values


def curves(rhoDM=FOG_RHO, root=ROOT):
    """{key: (masses, cross sections rescaled to rhoDM)} of the available fog tables."""
    factor = rho_factor(rhoDM)
    result = {}
    for key in FOG_KEYS:
        path = fog_path(key, root)
        try:
            x, y = table(path)
        except (OSError, ValueError):
            continue
        result[key] = ([10.**v for v in x], [10.**v*factor for v in y])
    return result


def report(values, rhoDM=FOG_RHO):
    """Lines describing the fog at the current point (screen and MadDM_results.txt)."""
    if not any(k in values for k in FOG_KEYS):
        return []
    lines = ['Neutrino fog (xenon): reference boundary, NOT an exclusion limit. ' + FOG_SOURCE]
    lines += ['%s = %.10e # cm^2; -1 means unavailable' % (k, values[k]) for k in FOG_KEYS if k in values]
    if 'R_fog_Xe' in values:
        lines.append('R_fog_Xe = %.3g # signal of the model / signal at the fog on the curve of R_DD_LZ: below the '
                     'fog if < 1; -1 means unavailable' % values['R_fog_Xe'])
    lines += ['WARNING: '+s for s in values.get('DD_reference_warnings', [])]
    return lines


# DM-electron scattering: the n = 2 edge of the neutrino fog of B. Carew, A. R. Caddell, T. N. Maity and
# C. A. J. O'Hare (arXiv:2312.04303), heavy mediator (F_DM = 1, the convention of sigma_e in MadDM), standard halo
# model with rho_0 = 0.3 GeV/cm^3. The tables (DM mass in MeV, sigma_e in cm^2) are those of
# github.com/cajohare/DirectDetectionPlots (data/fog/Electron/HeavyMediator), downloaded with the DM-electron
# diagrams (`generate`/`add direct_detection`) or by `install neutrino_fog`, never by `launch`. Targets: the
# DM-electron targets of RAPIDD (xenon, silicon, argon). Only rhoDM is rescaled (FOG_RHO/rhoDM); the halo
# velocity distribution of the tables is the SHM. A reference boundary, not an exclusion limit.
E_FOG_SOURCE = ('https://github.com/cajohare/DirectDetectionPlots (data/fog/Electron/HeavyMediator); B. Carew, '
                'A. R. Caddell, T. N. Maity, C. A. J. O\'Hare, Phys. Rev. D 109, 083016 (2024), arXiv:2312.04303')
E_FOG_DIR = 'NeutrinoFogElectron'
E_FOG_TARGETS = ('Xe', 'Si', 'Ar')
E_FOG_KEYS = tuple('neutrino_fog_e_' + t for t in E_FOG_TARGETS)
E_FOG_RATIO_KEYS = tuple('R_fog_e_' + t for t in E_FOG_TARGETS)
E_FOG_WARNINGS = 'DMe_reference_warnings'


def e_fog_path(target, root=ROOT):
    return Path(root)/E_FOG_DIR/'HeavyMediator'/('nufog_n2_%s.txt' % target)


def evaluate_electron(mass, sigma_e=-1., rhoDM=FOG_RHO, root=ROOT):
    """DM-electron neutrino fog at the DM mass [GeV] for each target [cm^2], rescaled to rhoDM, and
    R_fog_e_<target> = sigma_e / fog (below the fog if < 1); -1 if unavailable, outside the tables (no
    extrapolation) or without a prediction (sigma_e < 0)."""
    values, warnings = {}, []
    factor = rho_factor(rhoDM)
    folder = e_fog_path(E_FOG_TARGETS[0], root).parent
    hint = 'Run `install neutrino_fog` at the MadDM prompt.'
    if not folder.is_dir():
        values.update(dict.fromkeys(E_FOG_KEYS + E_FOG_RATIO_KEYS, -1.))
        values[E_FOG_WARNINGS] = ['DM-electron neutrino fog unavailable: %s is missing. %s' % (folder, hint)]
        return values
    sigma_e = float(sigma_e) if sigma_e is not None else -1.
    for target, key, ratio in zip(E_FOG_TARGETS, E_FOG_KEYS, E_FOG_RATIO_KEYS):
        path = e_fog_path(target, root)
        try:
            value = interpolate(path, float(mass) * 1.e3)  # tables in MeV
        except (OSError, ValueError) as error:
            value = -1.
            warnings.append('%s unavailable: %s. %s' % (key, error, hint))
        else:
            if value == -1.:
                warnings.append('DM mass %s GeV outside the %s table; no extrapolation.' % (mass, key))
        values[key] = value * factor if value > 0 else -1.
        values[ratio] = (sigma_e / values[key] if values[key] > 0 and math.isfinite(sigma_e) and sigma_e >= 0
                         else -1.)
    values[E_FOG_WARNINGS] = warnings
    return values


def electron_curves(rhoDM=FOG_RHO, root=ROOT):
    """{key: (masses [GeV], sigma_e rescaled to rhoDM)} of the available DM-electron fog tables."""
    factor = rho_factor(rhoDM)
    result = {}
    for target, key in zip(E_FOG_TARGETS, E_FOG_KEYS):
        try:
            x, y = table(e_fog_path(target, root))
        except (OSError, ValueError):
            continue
        result[key] = ([10.**v * 1.e-3 for v in x], [10.**v * factor for v in y])
    return result


def report_electron(values, rhoDM=FOG_RHO):
    """Lines describing the DM-electron fog at the current point (screen and MadDM_results.txt)."""
    if not any(k in values for k in E_FOG_KEYS):
        return []
    lines = ['DM-electron neutrino fog (heavy mediator, F_DM = 1; SHM, rescaled to rhoDM = %g GeV/cm^3): reference '
             'boundary, NOT an exclusion limit. %s' % (rhoDM, E_FOG_SOURCE)]
    lines += ['%s = %.10e # cm^2; -1 means unavailable' % (k, values[k]) for k in E_FOG_KEYS if k in values]
    lines += ['%s = %.3g # sigma_e / fog on %s: below the fog if < 1; -1 means unavailable' % (r, values[r], t)
              for t, r in zip(E_FOG_TARGETS, E_FOG_RATIO_KEYS) if r in values]
    lines += ['WARNING: ' + s for s in values.get(E_FOG_WARNINGS, [])]
    return lines
