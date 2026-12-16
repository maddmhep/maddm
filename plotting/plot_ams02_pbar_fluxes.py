#!/usr/bin/env python3
"""Plot the named columns of MadDM's AMS02_pbar_fluxes.dat as a vector PDF.

Usage: python plot_ams02_pbar_fluxes.py path/to/AMS02_pbar_fluxes.dat -o pbar.pdf
Dependencies: numpy, matplotlib. No MadDM import, fitting, or interpolation.
The lower panel defaults to a logarithmic data/total ratio.
"""
import argparse
import json
from pathlib import Path
import numpy as np


PREDICTIONS = {'model': 'model', 'thermal': 'thermal', 'best': 'best', 'upper': 'upper'}


def quiet_plot_logging():
    """Preserve diagnostic warnings from the plotting dependencies."""
    if __package__:
        from .maddm_plot_style import quiet_plot_logging as configure
    else:
        try:
            from maddm_plot_style import quiet_plot_logging as configure
        except ModuleNotFoundError:
            from plotting.maddm_plot_style import quiet_plot_logging as configure
    configure()


def read_fluxes(path, prediction='model'):
    path = Path(path)
    names = None
    for line in path.read_text().splitlines():
        if line.lstrip().startswith('#') and 'R_GV' in line and 'data_per_GV' in line:
            names = line.lstrip().lstrip('#').split()
            break
    if names is None:
        raise ValueError('Missing named column header (R_GV, data_per_GV, error_per_GV, ...)')
    a = np.loadtxt(path, ndmin=2)
    if a.shape[1] != len(names):
        raise ValueError('Numeric columns do not match the header')
    prefix = PREDICTIONS[prediction]
    needed = ['R_GV', 'data_per_GV', 'error_per_GV']+[prefix+'_'+x for x in ('sec', 'dm', 'total')]
    if any(name not in names for name in needed):
        raise ValueError('Missing columns for prediction '+prediction)
    r, data, error, sec, dm, total = [a[:, names.index(name)] for name in needed]
    if (np.any(~np.isfinite(np.array([r, data, error, sec, dm, total])))
            or len(r) < 2 or np.any(r <= 0) or np.any(np.diff(r) <= 0)
            or np.any(data <= 0) or np.any(error <= 0) or np.any(sec < 0)
            or np.any(dm < 0) or np.any(total <= 0)):
        raise ValueError('Require ordered positive rigidities, positive data/errors/total, and finite nonnegative components')
    if not np.allclose(sec+dm, total, rtol=5.e-8, atol=0.):
        raise ValueError('The selected secondary plus DM flux does not equal its total')
    return dict(R=r, data=data, error=error, secondary=sec, dm=dm, total=total,
                residual=(total-data)/total, residual_error=error/total)


def make_plot(flux, output, prediction='model', title=None, residual_scale='ratio', linthresh=.02,
              model_dm=None, setup=None):
    if __package__:
        from .maddm_plot_style import PUBLICATION_STYLE, BLUE, ORANGE, WINE, inside_legend, FIGSIZE, LINEWIDTH, MARKERSIZE
    else:
        try:
            from maddm_plot_style import PUBLICATION_STYLE, BLUE, ORANGE, WINE, inside_legend, FIGSIZE, LINEWIDTH, MARKERSIZE
        except ModuleNotFoundError:
            from plotting.maddm_plot_style import PUBLICATION_STYLE, BLUE, ORANGE, WINE, inside_legend, FIGSIZE, LINEWIDTH, MARKERSIZE
    quiet_plot_logging()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogLocator, NullFormatter

    from matplotlib.ticker import FixedLocator, FuncFormatter

    with plt.rc_context(PUBLICATION_STYLE):
        fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=FIGSIZE,
                  gridspec_kw={'height_ratios': [3., 1.]}, layout='constrained')
        r, scale = flux['R'], flux['R']**3
        top.errorbar(r, scale*flux['data'], yerr=scale*flux['error'],
                     fmt='o', ms=MARKERSIZE, color='.55', ecolor='.55', elinewidth=.85,
                     capsize=1.8, label='AMS-02', zorder=5)
        tag = ' at UL' if prediction == 'upper' else ''
        for key, color, style, label in [('secondary', ORANGE, '-.', 'Secondary'),
                                         ('dm', BLUE, ':', 'DM'+tag),
                                         ('total', 'black', '-', 'Total'+tag)]:
            y = scale*flux[key]
            # Exact zero DM bins stay absent on a logarithmic flux axis.
            top.plot(r, np.where(y > 0, y, np.nan), color=color, ls=style, label=label)
        if model_dm is not None:
            values=scale*np.asarray(model_dm)
            top.plot(r,np.where(values>0,values,np.nan),color=WINE,ls='--',
                     label='Model DM')
        top.set_xscale('log', base=10)
        top.set_yscale('log', base=10)
        # Show the measured flux range, rather than letting a vanishing DM
        # tail stretch the axis over tens of decades. All data are retained.
        envelope = scale*np.minimum(flux['data'], flux['total'])
        ceiling = scale*np.maximum(flux['data']+flux['error'], flux['total'])
        positive_dm = scale*flux['dm'][...]
        floor = min(.2*np.min(envelope), .02*np.max(positive_dm)) if np.any(positive_dm > 0) else .2*np.min(envelope)
        top.set_ylim(floor, 1.8*np.max(ceiling))
        top.set_ylabel(r'$R^3 J_{\bar p}^{\mathrm{TOA}}$ [GV$^2$ m$^{-2}$ s$^{-1}$ sr$^{-1}$]')
        error = flux['residual_error']
        if residual_scale == 'ratio':
            ratio = flux['data']/flux['total']
            bottom.set_yscale('log', base=10)
            bottom.axhline(1., lw=LINEWIDTH, color='black')
            bottom.set_ylabel('Data/total')
            bottom.yaxis.set_major_locator(FixedLocator([.5, 1., 2.]))
            bottom.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:g}'))
            bottom.yaxis.set_minor_formatter(NullFormatter())
            bottom.set_ylim(min(.5, .8*np.min(ratio)), max(2., 1.1*np.max(ratio+error)))
        else:
            ratio = flux['residual']
            bottom.axhline(0., lw=LINEWIDTH, color='black')
            if residual_scale == 'symlog':
                bottom.set_yscale('symlog', base=10, linthresh=linthresh)
            bottom.set_ylabel('(Total − data)/total')
        bottom.errorbar(r, ratio, yerr=error, fmt='o', ms=MARKERSIZE, color='.55',
                        elinewidth=.8, capsize=1.2)
        bottom.set_xlabel(r'Rigidity $R$ [GV]')
        bottom.set_xlim(r[0]/1.08, max(1000., r[-1]*1.08))
        for ax in (top, bottom):
            ax.tick_params(which='both', direction='in', top=True, right=True)
            ax.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10)))
            ax.xaxis.set_minor_formatter(NullFormatter())
        annotation = '\n'.join(item for item in (title, setup) if item)
        inside_legend(top, ncol=1, title=annotation, fontsize=14)
        output = Path(output)
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, format='pdf', dpi=600, metadata={'Title': 'AMS-02 antiproton flux comparison'})
        plt.close(fig)


def fit_label(directory, prediction='upper'):
    """Describe the fit using the JSON accompanying the antiproton flux table."""
    path = Path(directory)/'AMS02_pbar_limits.json'
    if not path.is_file():
        return None
    result = json.loads(path.read_text())
    template = result.get('template', {})
    model = ' / '.join(value for key in ('propagation', 'halo')
                       if (value := result.get(key, template.get(key))))
    mass = template.get('mass_GeV')
    if mass is not None:
        model = '\n'.join(filter(None, (model, r'$m_\chi=%.4g$ GeV' % mass)))
    lines = [model] if model else []
    rates = []
    for label, rate in (('Best fit', (result.get('best_fit') or {}).get('sigmav_cm3s')),
                        ('95% UL', result.get('sigmav95_cm3s'))):
        if rate is not None:
            rates.append('%s: %.3g' % (label, rate/1.e-26))
    if rates:
        lines.append(r'$\langle\sigma v\rangle$ [$10^{-26}$ cm$^3$ s$^{-1}$]')
        lines.append('  '.join(rates[:2]))
    if prediction in ('model', 'thermal'):
        fit = result.get('model_points', {}).get('all_dm' if prediction == 'model' else 'thermal')
    else:
        fit = result.get('upper_limit' if prediction == 'upper' else 'best_fit')
    if fit and fit.get('norm') is not None:
        lines.append('Secondary renorm.: %.3g' % fit['norm'])
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('-o', '--output', type=Path, help='PDF path; default next to input')
    parser.add_argument('--prediction', choices=PREDICTIONS, default='upper',
                        help='Choose the matching secondary/DM/total columns; default: upper, plus model DM')
    parser.add_argument('--residual-scale', choices=['ratio', 'symlog', 'linear'], default='ratio')
    parser.add_argument('--linthresh', type=float, default=.02,
                        help='Linear half-width of the signed symmetric-log residual axis')
    parser.add_argument('--title')
    args = parser.parse_args()
    if args.linthresh <= 0:
        parser.error('--linthresh must be positive')
    output = args.output or args.input.with_name('AMS02_pbar_comparison.pdf')
    if output.suffix.lower() != '.pdf':
        parser.error('--output must end with .pdf')
    try:
        values = read_fluxes(args.input, args.prediction)
        model_dm = read_fluxes(args.input,'model')['dm'] if args.prediction=='upper' else None
        make_plot(values, output, args.prediction, args.title, args.residual_scale, args.linthresh,
                  model_dm=model_dm, setup=fit_label(args.input.parent, args.prediction))
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(output)


if __name__ == '__main__':
    main()
