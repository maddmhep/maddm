"""Noninteractive, vector PDF figures for MadDM run products."""
import json
from pathlib import Path
import numpy as np


from .maddm_plot_style import (
    BLUE, ORANGE, WINE, SKY, GREEN, VERMILION, FIGSIZE, LINEWIDTH, MARKERSIZE,
    PUBLICATION_STYLE, inside_legend, quiet_plot_logging, plot_style,
)


def axes(*, xscale='log'):
    plt = plot_style()
    fig,ax=plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    ax.set_xscale(xscale)
    ax.set_yscale('log')
    ax.tick_params(which='both',direction='in',top=True,right=True)
    return plt,fig,ax


def _plot_yields(curves, output, *, xlabel, ylabel, title, xscale='log', empty_message=None, y_min=None):
    """Use gaps for zero yields rather than drawing across them on log axes."""
    valid = []
    for x, y, label, color, style in curves:
        mask = np.isfinite(x) & np.isfinite(y) & (y > 0)
        if xscale == 'log':
            mask &= x > 0
        if np.any(mask):
            isolated = np.flatnonzero(mask & ~np.r_[False, mask[:-1]] & ~np.r_[mask[1:], False]).tolist()
            valid.append((np.where(mask, x, np.nan), np.where(mask, y, np.nan),
                          label, color, style, isolated))
    if not valid and empty_message is None:
        return False
    plt, fig, ax = axes(xscale=xscale)
    try:
        for x, y, label, color, style, isolated in valid:
            ax.plot(x, y, label=label, color=color, ls=style, lw=LINEWIDTH,
                    marker='o' if isolated else None, markersize=MARKERSIZE, markevery=isolated)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        if xscale != 'log':
            ax.set_title(title)
        if y_min is not None:
            ax.set_ylim(bottom=y_min)
        if valid:
            inside_legend(ax, ncol=4)
        else:
            energy = curves[0][0][np.isfinite(curves[0][0])]
            if energy.size and energy.min() < energy.max():
                ax.set_xlim(energy.min(), energy.max())
            ax.text(.5, .5, empty_message, ha='center', va='center', transform=ax.transAxes)
        fig.savefig(output, format='pdf', dpi=600)
    finally:
        plt.close(fig)
    return True


TARGET_STYLES = {'Xe': ('Xenon', '#1c6ba0', '-'), 'Ar': ('Argon', '#c2542e', '--'),
                 'Ge': ('Germanium', '#27824d', '-.'), 'F': ('Fluorine', '#7b4fa0', ':')}


def _target_columns(data):
    """Columns drde_<target> (total rate of each target) of a RAPIDD rate table, from its header."""
    with open(data) as stream:
        header = stream.readline().lstrip('#').split()
    names = [name for name in header if name.startswith('drde_')]
    return [(index, name[len('drde_'):]) for index, name in enumerate(names)
            if name[len('drde_'):] in TARGET_STYLES]


def recoil_rates_plot(data, output):
    """Plot the RAPIDD nuclear recoil rates of the targets in dRdE_nucleon.dat."""
    table = np.loadtxt(data, ndmin=2)
    energy = table[:, 0]
    return _plot_yields([(energy, table[:, 1 + index]) + TARGET_STYLES[target]
                         for index, target in _target_columns(data)], output,
                        xlabel=r'Recoil energy $E_R$ [keV]',
                        ylabel=r'$dR/dE_R$ [events kg$^{-1}$ day$^{-1}$ keV$^{-1}$]',
                        title='Nuclear recoil spectra')


def electron_recoil_rates_plot(data, output):
    """Plot the total (all shells) ionization spectra of the targets in dRdE_electron.dat."""
    table = np.loadtxt(data, ndmin=2)
    energy = table[:, 1]
    curves = []
    for index, target in _target_columns(data):
        label, color, style = TARGET_STYLES[target]
        curves.append((energy, table[:, 2 + index], label + ', all shells', color, style))
    return _plot_yields(curves, output, xlabel=r'Electron recoil energy $E_e$ [keV]',
                        ylabel=r'$dR/dE_e$ [events kg$^{-1}$ day$^{-1}$ keV$^{-1}$]',
                        title='Electron recoil spectra',
                        empty_message='No positive rates on the recoil energy grid')


def source_spectra_plot(directory, method, output):
    """Plot only the source yields supplied by this run and spectrum backend."""
    species = [
        ('gammas', r'$\gamma$', BLUE, '-'),
        ('neutrinos_e', r'$\nu_e$', '#6F54A3', ':'),
        ('neutrinos_mu', r'$\nu_\mu$', SKY, '--'),
        ('neutrinos_tau', r'$\nu_\tau$', '#555555', '-.'),
        ('antiprotons', r'$\bar p$', ORANGE, '-.'),
        ('positrons', r'$e^+$', GREEN, '--'),
        ('antideuterons', r'$\bar D$', WINE, ':'),
        ('antideuterons_spherical', r'$\bar D$ spherical', WINE, '--'),
        ('antideuterons_AWF', r'$\bar D$ AWF', WINE, '-.'),
        ('antideuterons_pcoalsigma', r'$\bar D$ coalescence', WINE, ':'),
        ('antihelions3_spherical', r'$^3\overline{\mathrm{He}}$', VERMILION, '--'),
        ('antihelions4_spherical', r'$^4\overline{\mathrm{He}}$', VERMILION, ':'),
    ]
    curves = []
    for key, label, color, style in species:
        path = Path(directory) / (key + '_spectrum_' + method + '.dat')
        if not path.is_file():
            continue
        logx, yield_per_logx = np.loadtxt(path, usecols=(0, 1), ndmin=2).T
        curves.append((10.**logx, yield_per_logx, label, color, style))
    return _plot_yields(curves, output, xlabel=r'$x = E_{\rm kin}/m_{\rm DM}$',
                        ylabel=r'$dN/d\log_{10}x$ per annihilation',
                        title='Particle yields at production (%s)' % method)


DBAR_COMPARISON_MODELS = (
    ('pcoal', r'$p_{\rm coal}$', BLUE, '--'),
    ('pcoalsigma', r'$p_{\rm coal}$ + distance cut', SKY, ':'),
    ('GWF', 'Gaussian Wigner', ORANGE, '-.'),
    ('AWF', 'Argonne Wigner', WINE, '-'),
    ('spherical', 'Spherical', VERMILION, (0, (6, 2))),
)


def dbar_source_comparison(directory, method, mass, output):
    """Compare the method-10 production yields per GeV/nucleon."""
    curves = []
    positive_peaks = []
    sampled_minima = []
    for suffix, label, color, style in DBAR_COMPARISON_MODELS:
        path = Path(directory)/f'antideuterons_{suffix}_spectrum_{method}.dat'
        if not path.is_file():
            continue
        logx, dndlogx = np.loadtxt(path, usecols=(0, 1), ndmin=2).T
        energy_per_nucleon = .5*mass*10.**logx
        differential = dndlogx/(energy_per_nucleon*np.log(10.))
        curves.append((energy_per_nucleon, differential, label, color, style))
        positive = differential[differential > 0.]
        if len(positive):
            positive_peaks.append(positive.max())
            if suffix != 'spherical':
                sampled_minima.append(positive.min())
    # Keep every positive Monte Carlo bin visible. The spherical calculation
    # can have an analytically tiny tail beyond the sampled shower yields.
    y_min = min([max(positive_peaks)*1.e-4] + sampled_minima)*.8 if positive_peaks else None
    return bool(curves) and _plot_yields(curves, output, xlabel=r'Kinetic energy per nucleon $T$ [GeV/n]',
                        ylabel=r'$dN_{\bar D}/dT$ [(GeV/n)$^{-1}$]',
                        title='Antideuteron coalescence models', y_min=y_min,
                        empty_message='No positive antideuteron yields in this run')


def relic_density_plot(data, output):
    result = json.loads(Path(data).read_text())
    mass, abundance = (result[key] for key in ('mass_GeV', 'omega_h2'))
    if mass is None or abundance is None or mass <= 0 or abundance <= 0:
        return False
    plt, fig, ax = axes()
    reference, error = (result[key] for key in ('reference_omega_h2', 'reference_error'))
    ax.axhline(reference, color=WINE, ls='--', label='Reference abundance')
    if reference - error > 0 and error > 0:
        ax.axhspan(reference - error, reference + error, color=WINE, alpha=.12)
    ax.scatter(mass, abundance, color=BLUE, s=22, label='Model abundance', zorder=5)
    ax.set(xlim=(mass/2, 2*mass), xlabel=r'DM mass $m_\chi$ [GeV]', ylabel=r'$\Omega_\chi h^2$')
    inside_legend(ax, ncol=1)
    fig.savefig(output, dpi=600)
    plt.close(fig)
    return True


def dbar_plot(result, output):
    plt,fig,ax=axes()
    a=result['_flux_columns'];t=a[:,0]
    line=np.where(a[:,2]>0,a[:,2],np.nan)
    ax.plot(t, line, color=WINE, ls='--', label='DM at model rate')
    if result['xsi'] < 1:
        ax.plot(t, np.where(a[:,4]>0,a[:,4],np.nan), color=BLUE, ls=':', label='DM, thermal density')
    secondary = result.get('_secondary_flux')
    if secondary is not None:
        ax.plot(t, np.where(secondary > 0, secondary, np.nan), color=ORANGE, ls='-.', label='Secondary')
    peak = float(np.max(a[:,2:5]))
    ymax = 1.e-3
    peak_secondary = float(np.max(secondary)) if secondary is not None else 0.
    shading_top = min(ymax, max(2.e-5, 2.*peak, 2.*peak_secondary))
    ymin = min(2.e-10, .1*peak) if peak else 2.e-10
    model = result['cases']['all_dm']
    for name, label, style in [('GAPS', 'GAPS', '-'), ('AMS02_low', 'AMS-02 low', '--'),
                               ('AMS02_high', 'AMS-02 high', '-.')]:
        window = model['windows'][name]
        lo, hi, sens = (window[field] for field in ('T_min_GeV_per_n', 'T_max_GeV_per_n',
                                                   'sensitivity_per_GeV_per_n'))
        ax.fill_between([lo,hi], sens, shading_top, color='.85', alpha=.5, lw=0)
        ax.hlines(sens, lo, hi, color='.55', lw=LINEWIDTH, ls=style)
        ax.text(np.sqrt(lo*hi), sens*1.35, label, ha='center', fontsize=7)
    ax.set(xlim=(t.min(), t.max()), ylim=(ymin, ymax), xlabel=r'Kinetic energy $T$ [GeV/n]',
           ylabel=r'$J_{\bar D}^{\mathrm{TOA}}$ [(GeV/n)$^{-1}$ m$^{-2}$ s$^{-1}$ sr$^{-1}$]')
    counts = model['windows']
    annotation = (r'$m_\chi=%.4g$ GeV, %s' % (result['mass_GeV'], result['propagation'])
                  + '\nExpected DM signal events'
                  + '\nAMS-02 low: %.3g' % counts['AMS02_low']['expected_events']
                  + '\nAMS-02 high: %.3g' % counts['AMS02_high']['expected_events']
                  + '\nAMS-02 sum: %.3g' % model['AMS02_total_events']
                  + '\nGAPS: %.3g' % counts['GAPS']['expected_events'])
    inside_legend(ax, ncol=1, title=annotation, fontsize=14, min_fontsize=10, inside_only=True)
    fig.savefig(output,format='pdf',dpi=600);plt.close(fig)


def gce_plot(result, output):
    plt,fig,ax=axes()
    a=result['_bins'];used=a[:,9]>0
    # Publish the full systematic envelope, including censored bins, independently
    # of the statistical error bars used only for plotting the detections.
    ax.fill_between(a[:,0],np.maximum(a[:,4],1.e-30),np.maximum(a[:,5],1.e-30),
                    color='.55',alpha=.25,label='Systematic envelope',zorder=1)
    stat=a[:,10] if a.shape[1]>10 else None
    ax.errorbar(a[used,0],a[used,3],yerr=stat[used] if stat is not None else None,
                xerr=np.array([a[used,0]-a[used,1],a[used,2]-a[used,0]]),
                fmt='s',ms=MARKERSIZE,color='.55',elinewidth=.8,label='Data',zorder=5)
    if np.any(~used):
        # Use the actual published statistical upper limit; the grey envelope
        # remains the separate systematic information used by the checks.
        upper=a[~used,6]
        ax.errorbar(a[~used,0],upper,yerr=upper*.28,uplims=True,fmt='v',ms=MARKERSIZE,
                    color='.55',label='Data upper limits',zorder=4)
    s=result['_spectrum']
    ax.plot(s[:,0],np.where(s[:,2]>0,s[:,2],np.nan),color=BLUE,label='Best-fit prompt DM')
    ax.fill_between(s[:,0],np.maximum(s[:,3],1.e-30),np.maximum(s[:,4],1.e-30),color=BLUE,alpha=.18,label=r'$\Delta\chi^2=1$ interval')
    ax.plot(s[:,0],np.where(s[:,1]>0,s[:,1],np.nan),color=WINE,ls='--',label='DM at model rate')
    peaks=max(float(np.max(s[:,1:3])),float(np.max(a[used,5])))
    ax.set_xlim(.5,1000.);ax.set_ylim(1.e-10,peaks*5)
    ax.set_xlabel(r'Photon energy $E_\gamma$ [GeV]')
    ax.set_ylabel(r'$E_\gamma^2 d\Phi/dE_\gamma$ [GeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]')
    annotation = r'$m_\chi=%.4g$ GeV, $\chi^2/\mathrm{dof}=%.2g/%d$' % (
        result['mass_GeV'], result['chi2'], result['ndof'])
    annotation += ('\n' + r'$\langle\sigma v\rangle_{\mathrm{best}}=%.3g^{+%.2g}_{-%.2g}$'
                   r' [$10^{-26}$ cm$^3$ s$^{-1}$]'
                   % tuple(result[key]/1.e-26 for key in
                           ('sigmav_best_cm3s', 'error_plus_cm3s', 'error_minus_cm3s')))
    inside_legend(ax, ncol=2, title=annotation, fontsize=14, min_fontsize=10, inside_only=True)
    fig.savefig(output,format='pdf',dpi=600);plt.close(fig)


DD_MODEL_PANELS = (('SI_p', 'SI', 'p', r'$\sigma_{\rm SI}^{p}$'), ('SI_n', 'SI', 'pn', r'$\sigma_{\rm SI}^{n}$'),
                   ('SD_p', 'SD', 'p', r'$\sigma_{\rm SD}^{p}$'), ('SD_n', 'SD', 'n', r'$\sigma_{\rm SD}^{n}$'))
DD_RESCALED_STYLE = {'LZ': ('#1c6ba0', '-'), 'PICO': ('#d7902a', '-'), 'XENONnT_2025': ('#2a9d8f', '-.'),
                     'XENONnT_2026': ('#c0392b', '-.'), 'XLZD': ('#6a3d9a', '--'), 'fog': ('#777777', ':')}


def dd_rescaled_series(result, key):
    """[{label, color, ls, mass, sigma}] of the rescaled limits and fog of the model cross section key (SI_p, SI_n,
    SD_p, SD_n) in DD_limits.json (rescaled_limits, rescaled_fog), without the undefined (null or <= 0) values"""
    series = []
    for c in list(result.get('rescaled_limits', [])) + list(result.get('rescaled_fog', [])):
        m = np.asarray(c['mass'], float)
        y = np.asarray([np.nan if v is None else v for v in c['sigma'].get(key, [])], float)
        if len(y) != len(m):
            continue
        ok = np.isfinite(y) & (y > 0) & (m > 0)
        if not np.any(ok):
            continue
        color, ls = DD_RESCALED_STYLE.get(c['experiment'], ('#444444', '-'))
        series.append(dict(label=c['label'], color=color, ls=ls, mass=m[ok], sigma=y[ok]))
    return series


def dd_limits_plot(data, output):
    """The four DM-nucleon cross sections of the model (one panel each: SI_p, SI_n, SD_p, SD_n; markers at mDM,
    hollow for the thermal fraction) against the limits of LZ, PICO-60, XENONnT (2025) and (2026) and the XLZD
    projection rescaled to the model
    (sigma_X/R, rescaled_limits of DD_limits.json) and the xenon neutrino fog rescaled in the same way (rescaled_fog);
    the published limits of the same kind are drawn faint for reference. Returns False (and writes nothing) for a
    file without rescaled_limits (written before the ratios of event counts)."""
    import json
    result = json.loads(Path(data).read_text()) if not isinstance(data, dict) else data
    if 'rescaled_limits' not in result:
        return False
    quiet_plot_logging()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update(PUBLICATION_STYLE)
    mdm, xsi = float(result['mDM']), float(result.get('xsi', 1.))
    fig, axs = plt.subplots(2, 2, figsize=FIGSIZE, constrained_layout=True)
    plotted = False
    legend_items = {}
    # mass range of the rescaled limits (the published limits are clipped to it)
    grid = [m for c in result['rescaled_limits'] for m in c['mass']]
    m_lo, m_hi = (min(grid), max(grid)) if grid else (0., np.inf)
    for ax, (key, kind, nucleons, name) in zip(axs.ravel(), DD_MODEL_PANELS):
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.tick_params(which='both', direction='in', top=True, right=True)
        for table in result.get('limits', []):
            # published limits of the same kind, faint (their reference model is not the model)
            if table['kind'] != kind or (kind == 'SD' and table['nucleons'] != nucleons):
                continue
            m, y = np.asarray(table['mass'], float), np.asarray(table['sigma'], float)
            ok = np.isfinite(m) & np.isfinite(y) & (m >= m_lo) & (m <= m_hi) & (y > 0)
            if np.any(ok):
                ax.plot(m[ok], y[ok], color='#bbbbbb', lw=LINEWIDTH, ls='--' if table['style'] == 'projection' else '-',
                        zorder=1)
        for c in dd_rescaled_series(result, key):
            ax.plot(c['mass'], c['sigma'], color=c['color'], ls=c['ls'], lw=LINEWIDTH, label=c['label'])
            plotted = True
        sigma = float(result['predictions'].get(key, -1.) if result['predictions'].get(key) is not None else -1.)
        if np.isfinite(sigma) and sigma > 0:
            ax.plot([mdm], [sigma], marker='o', ms=MARKERSIZE, ls='none', color='#c2542e', mec='black', label='All DM')
            if 0. < xsi < 1.:
                ax.plot([mdm], [sigma*xsi], marker='o', ms=MARKERSIZE, ls='none', mfc='none', color='#c2542e',
                        label='Thermal')
            plotted = True
        elif sigma == 0:
            ax.text(.5, .92, 'zero cross section in this model: no rescaled limit', transform=ax.transAxes,
                    ha='center', fontsize=9, color='#555555')
        ax.axvline(mdm, color='#999999', lw=LINEWIDTH, ls='-.', zorder=0)
        ax.set_xlabel(r'Dark matter mass $m_{\rm DM}$ [GeV]')
        ax.set_ylabel(name + ' [cm$^2$]')
        ax.set_title(name)
        ax.tick_params(labelsize=14)
        handles, labels = ax.get_legend_handles_labels()
        legend_items.update(zip(labels, handles))
    density = r'$\rho_{\rm DM}=%.3g$ GeV/cm$^3$' % float(result['rhoDM'])
    if legend_items:
        fig.legend(legend_items.values(), legend_items.keys(), loc='outside upper center',
                   title=density, title_fontsize=14, ncol=min(4, len(legend_items)), fontsize=12)
    else:
        fig.suptitle(density)
    fig.supxlabel(r'Colored curves: 90% CL limits rescaled to the model ($\sigma/R$). Grey: published limits.'
                  '\nNeutrino fog: O\'Hare (2021), arXiv:2109.03116, shown for reference.',
                  fontsize=10)
    if plotted:
        fig.savefig(output, format='pdf', dpi=600)
    plt.close(fig)
    return plotted

