"""Semi-analytic Galactic transport for annihilation antiprotons and antideuterons.

Adapted from the supplied transport codes accompanying arXiv:2606.10017.
The Bessel expansion is shared by both species. The solver acts on dN/dK,
where K is total kinetic energy, and returns a local interstellar flux.
"""
from configparser import ConfigParser, Error as ConfigError
from dataclasses import asdict, dataclass
from functools import lru_cache
import math
from pathlib import Path
from shutil import copyfileobj

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import solve_banded
from scipy.ndimage import gaussian_filter1d
from scipy.special import exp1, j0, j1, jn_zeros

from . import cr_config
from .pbar.core import DMTemplate, SIGMAV_REF

CARD_NAME = 'propagation_card.dat'
DEFAULT_CARD_NAME = 'propagation_card_default.dat'
LEGACY_CARD_NAME = 'propagation_card.data'
DEFAULT_CARD = cr_config.ROOT / 'Templates' / 'Cards' / DEFAULT_CARD_NAME
KPC_CM = 3.09e21
MYR_S = 3.154e13
C_LIGHT = 3.e10
NUCLEI = {'pbar': (.938, 1), 'dbar': (1.875613, 2)}
TRANSPORT_POINTS = 120
ENERGY_BINS = 300
BESSEL_MODES = 1000


class TransportUnavailable(ValueError):
    """Missing injection for a requested species."""


@dataclass(frozen=True)
class Parameters:
    delta: float
    log10_d0: float
    eta: float
    r_l: float
    r_h: float
    delta_h: float
    s_h: float
    v_a: float
    v_c: float
    l: float
    delta_l: float = 0.
    s_l: float = .05
    r_gal: float = 20.
    r_sun: float = 8.33
    h_disk: float = .2
    n_h: float = 1.
    n_he: float = .07


GEOMETRY_KEYS = ('r_gal', 'r_sun', 'h_disk', 'n_h', 'n_he')


def ensure_card(cards_directory):
    """Install both cards and carry forward edits from the legacy filename."""
    directory = Path(cards_directory)
    default = directory / DEFAULT_CARD_NAME
    path = directory / CARD_NAME
    legacy = directory / LEGACY_CARD_NAME
    for source, target in ((DEFAULT_CARD, default), (legacy if legacy.is_file() else default, path)):
        try:
            with source.open('rb') as original, target.open('xb') as new:
                copyfileobj(original, new)
        except FileExistsError:
            pass
    return path


def load_parameters(path, selection):
    """Read the selected Table 1 section, or apply [USER] overrides."""
    config = ConfigParser(interpolation=None, inline_comment_prefixes=('#', ';'))
    try:
        with Path(path).open() as stream:
            config.read_file(stream)
        scheme = selection['scheme']
        section = 'USER' if scheme == 'USER' else selection['propagation']
        settings = dict(config[section])
        base = settings.pop('base', '').strip().upper()
        if base:
            if scheme != 'USER' or base not in cr_config.BENCHMARKS:
                raise ValueError('base must be a QUAINT/BIG/SLIM MIN/MED/MAX benchmark in [USER]')
            settings = dict(config[base], **settings)
        secondary = settings.pop('secondary_scheme', scheme if scheme != 'USER' else base.split('-')[0]).upper()
        if secondary not in cr_config.SCHEMES:
            raise ValueError('set secondary_scheme to QUAINT, BIG or SLIM in [USER]')
        geometry = dict(config['geometry']) if config.has_section('geometry') else {}
        if set(geometry).difference(GEOMETRY_KEYS):
            raise ValueError('unrecognized [geometry] parameter')
        params = Parameters(**{key: float(value) for key, value in {**geometry, **settings}.items()})
        if not all(math.isfinite(value) for value in asdict(params).values()):
            raise ValueError('all propagation parameters must be finite')
        if not (0 < params.delta < 2 and params.r_l >= 0 and params.r_h > 0 and params.s_h > 0
                and (params.r_l == 0 or params.s_l > 0) and params.v_a >= 0 and params.v_c >= 0
                and params.l > .101 and 0 < params.h_disk < params.l
                and 0 < params.r_sun < params.r_gal and params.r_gal > .101
                and params.n_h >= 0 and params.n_he >= 0):
            raise ValueError('invalid diffusion, geometry, gas density or velocity parameters')
    except (ConfigError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f'Invalid {path}: {error}') from error
    return params, secondary


def diffusion(kinetic, nucleus_mass, p):
    """Spatial diffusion in cm²/s, with delta_l and delta_h the two outer slopes."""
    momentum = np.sqrt(kinetic * (kinetic + 2*nucleus_mass))
    beta = momentum / (kinetic + nucleus_mass)
    log_r = np.log(momentum)  # Rigidity in GV, |Z|=1.
    log_d = p.log10_d0 * np.log(10.) + p.eta * np.log(beta) + p.delta * log_r
    if p.r_l:
        log_d += p.s_l * np.logaddexp(0., (p.delta-p.delta_l)/p.s_l * (np.log(p.r_l)-log_r))
    log_d -= p.s_h * np.logaddexp(0., (p.delta-p.delta_h)/p.s_h * (log_r-np.log(p.r_h)))
    return np.exp(log_d) * KPC_CM**2 / MYR_S, momentum, beta


def _inelastic(kinetic, a, p):
    """InelNew Gaussian Glauber cross sections on hydrogen and helium."""
    per_nucleon = kinetic / a
    mp, mp_fit = NUCLEI['pbar'][0], .9382720813
    # Retain the energy argument used by the supplied InelNew parameterization.
    t_fit = np.sqrt((per_nucleon+mp)**2 - mp + mp_fit**2) - mp_fit
    sigma = 24.7 * (1. + .584*t_fit**(-.115) + .856*t_fit**(-.566))
    slope = 5. + .5*np.log1p(t_fit/(2.*mp))

    def cross_section(target_a):
        area = 20.*np.pi * (.5*1.2**2*(a**(2./3.)+target_a**(2./3.)) + slope*.1973269804**2)
        tau = a * target_a * sigma / area
        return area * (np.euler_gamma + np.log(tau) + exp1(tau)) * 1.e-27

    beta = np.sqrt(per_nucleon*(per_nucleon+2.*mp)) / (per_nucleon+mp)
    return C_LIGHT*beta*(p.n_h*cross_section(1) + p.n_he*cross_section(4))


def _halo_density(radius, profile):
    if profile == 'NFW':
        x = radius / 14.46
        return .566 / (x*(1.+x)**2)
    if profile == 'Einasto':
        return .154 * np.exp(-2./.17*((radius/13.63)**.17-1.))
    x = radius / 10.62
    return 1.143 / ((1.+x)*(1.+x*x))


@lru_cache(maxsize=3)
def _geometry(r_gal, r_sun, height, halo, core, modes):
    zeta = jn_zeros(0, modes)
    inner = np.geomspace(.001, .1, 300)
    r = np.r_[inner, np.linspace(.101, r_gal, 600 if core else 200)]
    z = np.r_[inner, np.linspace(.101, height, 750 if core else 250)]
    wr = simpson(np.eye(len(r)), x=r, axis=0)
    wz = simpson(np.eye(len(z)), x=z, axis=0)
    radius = np.hypot(z[:, None], r)
    if core:
        radius = np.maximum(1., radius)
    density_ratio = _halo_density(radius, halo) / cr_config.TABLE_RHO_GEVCM3
    # Equation (2.19): perform the radial integral once, then integrate over z.
    # Limit the BLAS buffer and overhead on installations with many threads.
    basis = j0(zeta[:, None]*r/r_gal)
    radial = np.einsum('mr,zr->mz', basis, density_ratio**2 * r * wr, optimize=False)
    radial *= wz * (4.*KPC_CM/(j1(zeta)**2*r_gal**2))[:, None]
    return z, 2.*zeta/(r_gal*KPC_CM), radial, j0(zeta*r_sun/r_gal)


@lru_cache(maxsize=8)
def _coefficients(species, p, halo, max_energy, modes):
    mass, a = NUCLEI[species]
    energy = np.geomspace(.1, max_energy, TRANSPORT_POINTS)
    gamma_grid = np.geomspace(.1, max_energy, ENERGY_BINS)
    gamma = np.interp(energy, gamma_grid, _inelastic(gamma_grid, a, p))
    diffusion_values, _, _ = diffusion(energy, mass, p)
    wind = 1.e5*p.v_c
    disk = 2.*p.h_disk*KPC_CM
    z, radial_modes, radial, at_sun = _geometry(
        p.r_gal, p.r_sun, p.l, halo, p.eta > 0. and p.v_c > 5., modes)
    n0 = np.empty((modes, len(energy)))
    c = np.empty_like(n0)
    for i, d in enumerate(diffusion_values):
        sn = np.hypot(wind/d, radial_modes)
        s_half = .5*sn*KPC_CM
        denominator = disk*gamma[i] + wind + d*sn/np.tanh(s_half*p.l)
        # sinh(S_n*(L-z)/2)/sinh(S_n*L/2), evaluated without overflow.
        sinh_ratio = (np.exp(-s_half[:, None]*z)
                      * -np.expm1(-2.*s_half[:, None]*(p.l-z))
                      / -np.expm1(-2.*s_half[:, None]*p.l))
        vertical = np.exp(-wind*KPC_CM*z/(2.*d))
        n0[:, i] = np.einsum('mz,mz,z->m', radial, sinh_ratio, vertical) / denominator
        c[:, i] = disk/(energy[i]*denominator)
    return energy, n0, c, at_sun


def _energy_coefficients(species, energy, dm_mass, p):
    mass, a = NUCLEI[species]
    d, momentum, beta = diffusion(energy, mass, p)
    total = energy + mass
    lorentz = total/mass
    # The supplied solver confines reacceleration to a 0.1 kpc layer.
    va = p.v_a * 1.e5 * np.sqrt(.1/p.l)
    dpp = (4./3.) * (va*momentum)**2 / (p.delta*(4.-p.delta**2)*(4.-p.delta)*d)
    me, ne, gev_cm = 5.e-4, .033, 1.98e-14
    r_e = gev_cm/(137.*me)
    x_m = (3.*np.sqrt(np.pi)/4.)**(1./3.) * np.sqrt(2.*1.e4*8.6e-14/me)
    log_lambda = .5*np.log(me**2/(gev_cm**2*np.pi*r_e*ne)
                           * mass*lorentz**2*beta**4/(mass+2.*lorentz*me))
    coulomb = -4.*np.pi*r_e**2*me*ne*C_LIGHT*log_lambda*beta**2/(x_m**3+beta**3)
    q_max = 2.*me*(beta*lorentz)**2/(1.+2.*lorentz*me/mass)
    log_ion = np.log(2.*me*(beta*lorentz)**2*q_max)
    ion = -2.*np.pi*r_e**2*C_LIGHT*me/beta * (
        p.n_h*(log_ion-2.*np.log(19.e-9)-2.*beta**2)
        + p.n_he*(log_ion-2.*np.log(44.e-9)-2.*beta**2))
    ion = np.where(beta < .01, 0., ion)

    # Use the energy terms in the supplied table-generation scripts. Both
    # switch off adiabatic losses and use their species-specific pion terms.
    pion = 3.85e-16*p.n_h*total**1.28*(total+200.)**(-.2)
    if a == 2:
        pion = np.where(total < dm_mass, -a**.79*pion, pion)
    return ion + coulomb + pion + (1.+beta**2)*dpp/total, beta**2*dpp/energy


def _solve_energy(energy, step, coefficient_energy, n0, c, at_sun, injection, drift, diff):
    """Solve the tridiagonal energy equation for each Bessel mode."""
    dx = step
    b = np.interp(energy, coefficient_energy, drift)
    a = np.interp(energy, coefficient_energy, diff)
    e0 = energy[0]
    b_minus = np.interp(e0*(1.-dx), coefficient_energy, drift)
    a_minus, a_plus = np.interp(e0*np.array([1.-.5*dx, 1.+.5*dx]), coefficient_energy, diff)
    propagated = np.zeros_like(energy)
    for source_mode, disk_mode, local_weight in zip(n0, c, at_sun):
        rhs = np.interp(energy, coefficient_energy, source_mode) * injection
        disk = np.interp(energy, coefficient_energy, disk_mode)/dx
        bands = np.zeros((3, len(energy)))
        bands[1, 1:-1] = 1. + disk[1:-1]*(a[1:-1]+a[2:])/dx
        bands[0, 2:] = disk[1:-1]*(.5*b[2:]-a[2:]/dx)
        bands[2, :-2] = disk[1:-1]*(-.5*b[:-2]-a[1:-1]/dx)
        bands[1, 0] = 1. + disk[0]*(-b_minus + (a_plus-a_minus)/dx)
        bands[0, 1] = disk[0]*(.5*(b_minus+b[1]) - (a[1]-a[0])/dx)
        bands[1, -1] = 1.
        propagated += local_weight * solve_banded((1, 1), bands, rhs, check_finite=False)
    return propagated


def propagate(species, mass, kinetic, yield_per_gev, parameters, halo, *, modes=BESSEL_MODES):
    """Flux for rho=0.4 GeV/cm³ and sigma v=3e-26 cm³/s, per total kinetic energy."""
    particle_mass, _ = NUCLEI[species]
    max_energy = max(1.e5, float(kinetic[-1]))
    step = np.log(2.*max_energy/.09)/ENERGY_BINS
    grid = .09*np.exp(step*np.arange(ENERGY_BINS))
    grid[-1] = 2.*max_energy
    injection = np.interp(grid, kinetic, yield_per_gev, left=0., right=0.)
    injection[grid+particle_mass > mass] = 0.
    if not np.any(injection):
        return grid, np.zeros_like(grid)
    energy, n0, c, at_sun = _coefficients(species, parameters, halo, max_energy, modes)
    drift, diff = _energy_coefficients(species, energy, mass, parameters)
    density = _solve_energy(grid, step, energy, n0, c, at_sun, injection, drift, diff)
    beta = np.sqrt(grid*(grid+2.*particle_mass))/(grid+particle_mass)
    normalization = .5*SIGMAV_REF*(cr_config.TABLE_RHO_GEVCM3/mass)**2
    flux = 1.e4*C_LIGHT/(4.*np.pi)*beta*normalization*np.maximum(density, 0.)
    if species == 'dbar':
        # Reproduce the reference Dbar output smoothing on its own energy grid.
        output_energy = np.geomspace(.1, max_energy, TRANSPORT_POINTS)
        flux = np.interp(output_energy, grid, flux)
        grid = output_energy
        if parameters.v_a < 1.:
            flux[grid+particle_mass > .9*mass] = 0.
        smooth = (grid > 2.) & (grid+particle_mass < mass)
        flux[smooth] = gaussian_filter1d(flux[smooth], 1.)
    elif parameters.v_a < 1.:
        flux[grid+particle_mass > mass] = 0.
    return grid, flux


def build_template(species, mass, logx, yield_per_logx, majorana_dirac, card, *,
                   propagation_card=DEFAULT_CARD, source_method='Pythia8'):
    if len(logx) < 2 or len(logx) != len(yield_per_logx):
        raise TransportUnavailable(f'Missing {source_method} injection spectrum for {species}')
    x, yields = np.asarray(logx, float), np.asarray(yield_per_logx, float)
    if (x.ndim != 1 or x.shape != yields.shape or np.any(~np.isfinite(x))
            or np.any(np.diff(x) <= 0.) or np.any(~np.isfinite(yields)) or np.any(yields < 0.)):
        raise ValueError(f'Invalid {source_method} injection grid for {species}')
    if not math.isfinite(mass) or mass <= 0. or majorana_dirac not in (4, 8):
        raise ValueError('Require positive DM mass and a valid annihilation normalization')
    kinetic = mass*10.**x
    if np.any(~np.isfinite(kinetic)) or np.any(kinetic <= 0.):
        raise ValueError(f'Invalid {source_method} kinetic energy grid for {species}')
    setup = cr_config.selection(card)
    params, secondary = load_parameters(propagation_card, setup)
    energy, flux = propagate(species, mass, kinetic, yields/(kinetic*np.log(10.)), params, setup['halo'])
    rho = cr_config.local_density(card)
    factor = 4./majorana_dirac
    template = DMTemplate.from_propagated_flux(
        energy, flux*factor*(rho/cr_config.TABLE_RHO_GEVCM3)**2)
    template.metadata.update(
        mass_GeV=float(mass), rho_local_GeVcm3=rho, source_factor=factor,
        propagation=setup['propagation'], halo=setup['halo'], injection_method=source_method,
        source=f'{source_method} injection, semi-analytic Galactic propagation (arXiv:2606.10017)',
        propagation_card=str(propagation_card), propagation_parameters=asdict(params),
        secondary_scheme=secondary, bessel_modes=BESSEL_MODES)
    return template
