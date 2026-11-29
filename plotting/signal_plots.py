"""Noninteractive, vector PDF figures for MadDM run products."""
from pathlib import Path
import numpy as np


def quiet_plot_logging():
    """Keep third-party warnings/errors; omit rendering DEBUG/INFO chatter.

    MG5's coloring formatter can mutate %-format DEBUG records, causing
    logging tracebacks while fontTools subsets PDF fonts.
    """
    import logging
    for root in ('matplotlib', 'fontTools'):
        logging.getLogger(root).setLevel(logging.WARNING)
        for name, logger in list(logging.Logger.manager.loggerDict.items()):
            if name.startswith(root+'.') and isinstance(logger,logging.Logger):
                logger.setLevel(logging.WARNING)


def axes(*, xscale='log'):
    quiet_plot_logging()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'savefig.dpi':600})
    fig,ax=plt.subplots(figsize=(8.,6.),constrained_layout=True)
    ax.set_xscale(xscale);ax.set_yscale('log')
    ax.grid(which='major',alpha=.35);ax.grid(which='minor',alpha=.12)
    ax.tick_params(which='both',direction='in',top=True,right=True)
    return plt,fig,ax


def _plot_yields(curves, output, *, xlabel, ylabel, title, xscale='log', empty_message=None):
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
            ax.plot(x, y, label=label, color=color, ls=style, lw=1.9,
                    marker='o' if isolated else None, markersize=3.5, markevery=isolated)
        ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
        if valid:
            ax.legend(loc='best', frameon=False)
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
                        title='Nuclear recoil spectra', xscale='linear')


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
                        title='Electron recoil spectra', xscale='linear',
                        empty_message='No positive rates on the recoil energy grid')


def source_spectra_plot(directory, method, output):
    """Plot only the source yields supplied by this run and spectrum backend."""
    species = [
        ('gammas', r'$\gamma$', '#1c6ba0', '-'),
        ('neutrinos_e', r'$\nu_e$', '#7652a2', '--'),
        ('neutrinos_mu', r'$\nu_\mu$', '#7652a2', '-.'),
        ('neutrinos_tau', r'$\nu_\tau$', '#7652a2', ':'),
        ('antiprotons', r'$\bar p$', '#c2542e', '-'),
        ('positrons', r'$e^+$', '#27824d', '-'),
        ('antideuterons', r'$\bar D$', '#b1368a', '-'),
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


def dbar_plot(result, output):
    plt,fig,ax=axes()
    a=result['_flux_columns'];t=a[:,0]
    line=np.where(a[:,2]>0,a[:,2],np.nan)
    ax.plot(t,line,color='#b1368a',lw=2.3,label='DM at model rate')
    if result['xsi']<1:
        ax.plot(t,np.where(a[:,4]>0,a[:,4],np.nan),color='#b1368a',lw=1.8,ls=':',label='DM, thermal density')
    sec=result.get('_secondary_flux')
    if sec is not None:ax.plot(t,sec,'--',color='#444444',lw=2,label='Secondary reference')
    scales=[2.e-6,8.e-7,2.e-7,float(np.nanmax(line)) if np.any(np.isfinite(line)) else 1.e-12]
    if sec is not None:scales.append(float(np.max(sec)))
    ymax=max(scales)*10.
    signal_peak=float(np.nanmax(line)) if np.any(np.isfinite(line)) else 1.e-12
    ymin=max(1.e-20,min(2.e-9,signal_peak*1.e-3))
    for name,color,window in [('GAPS','#9b82d7',(.1,.3,2.e-6)),('AMS-02 low','#79a6ec',(.18,.7,8.e-7)),('AMS-02 high','#79a6ec',(2.,4.2,2.e-7))]:
        lo,hi,sens=window
        ax.fill_between([lo,hi],sens,ymax,color=color,alpha=.32,zorder=0)
        ax.plot([lo,hi],[sens,sens],color=color,lw=1.5)
        ax.text(np.sqrt(lo*hi),sens*1.3,name,ha='center',fontsize=9)
    events=result['cases']['all_dm']
    text=('Model DM signal events\nAMS-02 low: %.3g\nAMS-02 high: %.3g\nAMS-02 sum: %.3g\nGAPS: %.3g' %
          (events['windows']['AMS02_low']['expected_events'],events['windows']['AMS02_high']['expected_events'],events['AMS02_total_events'],events['windows']['GAPS']['expected_events']))
    text+='\nRate: %.3g cm$^3$/s\nFisk potential: %.3g GV'%(result['total_sigmav_cm3s'],events['phi_GV'])
    if result['xsi']<1:
        therm=result['cases']['thermal']
        text+='\nThermal AMS-02 sum: %.3g\nThermal GAPS: %.3g'%(therm['AMS02_total_events'],therm['windows']['GAPS']['expected_events'])
    ax.text(.97,.61,text,transform=ax.transAxes,ha='right',va='top',fontsize=10,
            bbox=dict(facecolor='white',alpha=.9,edgecolor='#dddddd'))
    ax.set_xlim(.1,100.);ax.set_ylim(ymin,ymax)
    ax.set_xlabel(r'Kinetic energy per nucleon $T$ [GeV/n]')
    ax.set_ylabel(r'$\Phi_{\bar D}^{\mathrm{TOA}}$ [m$^{-2}$ s$^{-1}$ sr$^{-1}$ (GeV/n)$^{-1}$]')
    ax.set_title(r'$m_{\mathrm{DM}}=%.4g$ GeV; '%result['mass_GeV']+result['propagation']+' / '+result['halo'])
    ax.legend(loc='lower left',frameon=False)
    fig.savefig(output,format='pdf',dpi=600);plt.close(fig)


def gce_plot(result, output):
    plt,fig,ax=axes()
    a=result['_bins'];used=a[:,9]>0
    # Publish the full systematic envelope, including censored bins, independently
    # of the statistical error bars used only for plotting the detections.
    ax.fill_between(a[:,0],np.maximum(a[:,4],1.e-30),np.maximum(a[:,5],1.e-30),
                    color='#777777',alpha=.38,label='GCE systematic envelope',zorder=1)
    stat=a[:,10] if a.shape[1]>10 else None
    ax.errorbar(a[used,0],a[used,3],yerr=stat[used] if stat is not None else None,
                xerr=np.array([a[used,0]-a[used,1],a[used,2]-a[used,0]]),
                fmt='s',ms=3.8,color='black',elinewidth=1.1,label='GCE data, statistical errors',zorder=5)
    if np.any(~used):
        # Use the actual published statistical upper limit; the grey envelope
        # remains the separate systematic information used by the checks.
        upper=a[~used,6]
        ax.errorbar(a[~used,0],upper,yerr=upper*.28,uplims=True,fmt='v',ms=3,
                    color='black',label='Published upper limits (not fitted)',zorder=4)
    s=result['_spectrum']
    ax.plot(s[:,0],np.where(s[:,2]>0,s[:,2],np.nan),color='#1c6ba0',lw=2.2,label='Best-fit prompt DM')
    ax.fill_between(s[:,0],np.maximum(s[:,3],1.e-30),np.maximum(s[:,4],1.e-30),color='#1c6ba0',alpha=.18,label=r'$\Delta\chi^2=1$ amplitude interval')
    ax.plot(s[:,0],np.where(s[:,1]>0,s[:,1],np.nan),color='#c2542e',ls='--',lw=1.8,label='DM at model rate')
    ax.text(.97,.94,'Best-fit rate: %.3g cm$^3$/s\nError: -%.2g / +%.2g\n$\\chi^2$/dof = %.3g / %d\n$\\overline{J}$ = %.3g'%
            (result['sigmav_best_cm3s'],result['error_minus_cm3s'],result['error_plus_cm3s'],result['chi2'],result['ndof'],result['geometry']['jbar']),
            transform=ax.transAxes,ha='right',va='top',fontsize=10)
    peaks=max(float(np.max(s[:,1:3])),float(np.max(a[used,5])))
    ax.set_xlim(.5,1000.);ax.set_ylim(1.e-10,peaks*5)
    ax.set_xlabel(r'Photon energy $E_\gamma$ [GeV]')
    ax.set_ylabel(r'$E_\gamma^2 d\Phi/dE_\gamma$ [GeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]')
    ax.set_title('Galactic-center excess: prompt spectral fit')
    ax.legend(loc='lower left',frameon=False,fontsize=9)
    fig.savefig(output,format='pdf',dpi=600);plt.close(fig)


DD_MODEL_PANELS = (('SI_p', 'SI', 'p', r'$\sigma_{\rm SI}^{p}$'), ('SI_n', 'SI', 'pn', r'$\sigma_{\rm SI}^{n}$'),
                   ('SD_p', 'SD', 'p', r'$\sigma_{\rm SD}^{p}$'), ('SD_n', 'SD', 'n', r'$\sigma_{\rm SD}^{n}$'))
DD_RESCALED_STYLE = {'LZ': ('#1c6ba0', '-'), 'PICO': ('#d7902a', '-'), 'XLZD': ('#6a3d9a', '--'), 'fog': ('#777777', ':')}


def dd_rescaled_series(result, key):
    """[{label, color, ls, mass, sigma}] of the rescaled limits of the model cross section key (SI_p, SI_n, SD_p,
    SD_n) in DD_limits.json (rescaled_curves), without the undefined (null or <= 0) values"""
    series = []
    for c in result.get('rescaled_curves', []):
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
    hollow for the thermal fraction) against the limits of LZ, PICO-60 and the XLZD projection rescaled to the model
    (sigma_X/R, rescaled_curves of DD_limits.json) and the xenon neutrino fog rescaled with the LZ factor; the
    published curves of the same kind are drawn faint for reference. Files without rescaled_curves are plotted as
    before (dd_limits_plot_published)."""
    import json
    result = json.loads(Path(data).read_text()) if not isinstance(data, dict) else data
    if 'rescaled_curves' not in result:
        return dd_limits_plot_published(result, output)
    quiet_plot_logging()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'savefig.dpi':600})
    mdm, xsi = float(result['mDM']), float(result.get('xsi', 1.))
    fig, axs = plt.subplots(2, 2, figsize=(13., 10.), constrained_layout=True)
    plotted = False
    # mass range of the rescaled curves (the published curves are clipped to it)
    grid = [m for c in result['rescaled_curves'] for m in c['mass']]
    m_lo, m_hi = (min(grid), max(grid)) if grid else (0., np.inf)
    for ax, (key, kind, nucleons, name) in zip(axs.ravel(), DD_MODEL_PANELS):
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.grid(which='major', alpha=.35); ax.grid(which='minor', alpha=.12)
        ax.tick_params(which='both', direction='in', top=True, right=True)
        for curve in result.get('curves', []):
            # published curves of the same kind, faint (their reference model is not the model)
            if curve['kind'] != kind or curve['style'] == 'fog' or (kind == 'SD' and curve['nucleons'] != nucleons):
                continue
            m, y = np.asarray(curve['mass'], float), np.asarray(curve['sigma'], float)
            ok = np.isfinite(m) & np.isfinite(y) & (m >= m_lo) & (m <= m_hi) & (y > 0)
            if np.any(ok):
                ax.plot(m[ok], y[ok], color='#bbbbbb', lw=.9, ls='--' if curve['style'] == 'projection' else '-',
                        zorder=1)
        for c in dd_rescaled_series(result, key):
            ax.plot(c['mass'], c['sigma'], color=c['color'], ls=c['ls'], lw=1.9,
                    label=c['label'] if 'rescaling' in c['label'] else c['label'] + ' (rescaled)')
            plotted = True
        sigma = float(result['predictions'].get(key, -1.) if result['predictions'].get(key) is not None else -1.)
        if np.isfinite(sigma) and sigma > 0:
            ax.plot([mdm], [sigma], marker='o', ms=8, ls='none', color='#c2542e', mec='black', label=name + ' (all DM)')
            if 0. < xsi < 1.:
                ax.plot([mdm], [sigma*xsi], marker='o', ms=8, ls='none', mfc='none', color='#c2542e',
                        label=r'$\xi\,$' + name + ' (thermal)')
            plotted = True
        elif sigma == 0:
            ax.text(.5, .92, 'zero cross section in this model: no rescaled limit', transform=ax.transAxes,
                    ha='center', fontsize=9, color='#555555')
        ax.axvline(mdm, color='#999999', lw=.8, ls='-.', zorder=0)
        ax.set_xlabel(r'Dark matter mass $m_{\rm DM}$ [GeV]')
        ax.set_ylabel(name + ' [cm$^2$]')
        ax.set_title('%s; $\\rho_{\\rm DM}$ = %.3g GeV/cm$^3$' % (name, float(result['rhoDM'])))
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc='best', frameon=False, fontsize=8)
    fig.supxlabel('Rescaled limits: published 90% CL limits rescaled to the model, $\\sigma_X/R$ with '
                  '$R = N_{\\rm model}/N_{\\rm ref}(\\sigma_{\\rm lim})$ (couplings of the point held fixed); grey: published '
                  'curves (reference models). PICO-60: 19F, step efficiency at 3.29 keV.\n'
                  'Neutrino fog: O’Hare (2021), arXiv:2109.03116, rescaled with the LZ factor; reference, not an exclusion.',
                  fontsize=8)
    if plotted:
        fig.savefig(output, format='pdf', dpi=600)
    plt.close(fig)
    return plotted


def dd_limits_plot_published(data, output):
    """SI (left) and SD (right) DM-nucleon cross sections of the run (markers at mDM, hollow for the
    thermal fraction) against the limits, the XLZD projection and the xenon neutrino fog of DD_limits.json:
    the equivalent cross sections (predictions_eq) on the xenon curves and sigma_SD_p on the PICO-60 curve
    (sigma_p, sigma_n for the files written before predictions_eq existed).
    Above the highest tabulated mass the extrapolated limits are drawn thinner."""
    import json
    result = json.loads(Path(data).read_text()) if not isinstance(data, dict) else data
    quiet_plot_logging()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'savefig.dpi':600})
    mdm, xsi = float(result['mDM']), float(result.get('xsi', 1.))
    colors = {('SI','pn'): '#1c6ba0', ('SD','p'): '#c2542e', ('SD','n'): '#27824d'}
    styles = {'limit': '-', 'projection': '--', 'fog': ':'}
    fig, axs = plt.subplots(1, 2, figsize=(13., 5.6), constrained_layout=True)
    plotted = False
    for ax, kind in zip(axs, ('SI', 'SD')):
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.grid(which='major', alpha=.35); ax.grid(which='minor', alpha=.12)
        ax.tick_params(which='both', direction='in', top=True, right=True)
        seen = {}
        for curve in result['curves']:
            if curve['kind'] != kind:
                continue
            m, s = np.asarray(curve['mass'], float), np.asarray(curve['sigma'], float)
            ok = np.isfinite(m) & np.isfinite(s) & (m > 0) & (s > 0)
            if not np.any(ok):
                continue
            m, s = m[ok], s[ok]
            color = '#777777' if curve['style'] == 'fog' else colors.get((kind, curve['nucleons']), '#444444')
            if kind == 'SD' and curve['label'].startswith('PICO'):
                color = '#d7902a'
            target = {'pn': '', 'p': ' proton', 'n': ' neutron'}[curve['nucleons']]
            label = curve['label'] + ('; ' + kind + target if kind == 'SD' else '')
            ls = styles.get(curve['style'], '-')
            tab = m <= curve['table_max']
            ax.plot(m[tab], s[tab], color=color, ls=ls, lw=1.9, label=label)
            if np.any(~tab):
                last = np.flatnonzero(tab)[-1]
                ax.plot(np.r_[m[last], m[~tab]], np.r_[s[last], s[~tab]], color=color, ls=ls, lw=.9, alpha=.7)
            seen[label] = True
            plotted = True
        if 'predictions_eq' in result:
            # equivalent cross sections on the xenon (LZ, XLZD, fog) curves, sigma_SD_p on the PICO-60 curve
            points = [(result['predictions_eq'].get('SI'), colors[('SI', 'pn')], 'o', r'$\sigma_{\rm eq}^{\rm SI}$')] \
                if kind == 'SI' else \
                [(result['predictions_eq'].get('SD_n'), colors[('SD', 'n')], 's', r'$\sigma_{\rm eq}^{\rm SD,n}$'),
                 (result['predictions_eq'].get('SD_p'), colors[('SD', 'p')], 'o', r'$\sigma_{\rm eq}^{\rm SD,p}$'),
                 (result['predictions'].get('SD_p'), '#d7902a', 'D', r'$\sigma_{\rm SD}^{\rm proton}$ (PICO-60)')]
        else:
            points = [(result['predictions'].get(kind + '_' + nucleon), colors[(kind, 'pn' if kind == 'SI' else nucleon)],
                       marker, r'$\sigma_{\rm %s}^{%s}$' % (kind, 'proton' if nucleon == 'p' else 'neutron'))
                      for nucleon, marker in (('p', 'o'), ('n', 's'))]
        for sigma, color, marker, name in points:
            sigma = float(-1. if sigma is None else sigma)
            if not (np.isfinite(sigma) and sigma > 0):
                continue
            ax.plot([mdm], [sigma], marker=marker, ms=8, ls='none', color=color, mec='black',
                    label=name + ' (all DM)')
            if 0. < xsi < 1.:
                ax.plot([mdm], [sigma*xsi], marker=marker, ms=8, ls='none', mfc='none', color=color,
                        label=r'$\xi\,$' + name + ' (thermal)')
            plotted = True
        ax.axvline(mdm, color='#999999', lw=.8, ls='-.', zorder=0)
        ax.set_xlabel(r'Dark matter mass $m_{\rm DM}$ [GeV]')
        ax.set_ylabel(r'$\sigma_{\rm %s}$ (DM-nucleon) [cm$^2$]' % kind)
        ax.set_title('%s; $\\rho_{\\rm DM}$ = %.3g GeV/cm$^3$' % ('Spin independent' if kind == 'SI' else 'Spin dependent',
                                                              float(result['rhoDM'])))
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc='best', frameon=False, fontsize=8)
    fig.supxlabel(('$\\sigma_{\\rm eq}$: cross sections equivalent to the model in LZ (same expected signal as the reference '
                   'model of each curve).\n' if 'predictions_eq' in result else '') +
                  'Thin segments: limits extrapolated as $\\sigma(m_{\\rm max})\\,m_{\\rm DM}/m_{\\rm max}$ above their tables. '
                  'Neutrino fog: O’Hare (2021), arXiv:2109.03116; reference, not an exclusion.', fontsize=8)
    if plotted:
        fig.savefig(output, format='pdf', dpi=600)
    plt.close(fig)
    return plotted
