"""Regression coverage for optional analyses and scans over several inputs."""
import contextlib
import importlib.util
import io
from pathlib import Path
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT/'plotting'/(name+'.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


SUMMARY = load('plot_sigmav_limits')
COUPLING = load('plot_coupling_mass')


def scan_file(path, columns):
    with path.open('w') as stream:
        for i, name in enumerate(columns, 1):
            stream.write('# [%02d] : %s\n' % (i, name))
        for row in zip(*columns.values()):
            stream.write(' '.join(map(str, row))+'\n')


class ScanPlotsTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        output = contextlib.redirect_stdout(io.StringIO())
        output.__enter__()
        self.addCleanup(output.__exit__, None, None, None)

    def base(self):
        return dict(run=np.array(['run_01','run_02','run_03']),
                    **{'mass#32':np.array([.45,4.5,45.]),
                       'mass#9000005':np.array([1.,10.,100.])})

    def test_two_mass_direct_only_includes_electrons_and_all_nuclear_limits(self):
        cols = self.base()
        cols.update(sigma_e=np.array([1e-38,2e-38,3e-38]),
                    lim_sigma_e=np.array([-1.,3e-39,5e-39]),
                    lim_sigma_e_rescaled=np.array([-1.,2e-39,4e-39]),
                    lim_sigma_e_Xenon10=np.array([1e-38,2e-38,-1.]))
        manifest = SUMMARY.generate(cols, self.root, 'dd')
        self.assertEqual(manifest['x_column'], 'mass#9000005')
        self.assertIn('electron_recoil', manifest['plots'])
        for result in manifest['plots'].values():
            colors=[style['color'] for style in result['styles']]
            self.assertEqual(len(colors),len(set(colors)))
        self.assertIn('relic_density', manifest['skipped'])
        path = self.root/'direct.txt'
        scan_file(path, cols)
        curves, meta = COUPLING.generate(path, coupling=.2)
        # scans written before the DM-electron limits were named after the experiment
        self.assertIn('electron_XENON10', meta['envelope_inputs'])
        self.assertIn('electron_XENONnT_2026_rescaled', meta['envelope_inputs'])
        self.assertNotIn('electron_XENONnT_2026', meta['envelope_inputs'])
        self.assertEqual(meta['electron_limit_column'], 'lim_sigma_e_XENONnT_2026_rescaled')
        self.assertEqual(meta['other_mass_columns'], ['mass#32'])

    def test_damicm_published_and_rescaled_are_alternatives(self):
        """only one convention of each published/rescaled pair (XENONnT (2026), DAMIC-M) enters the envelope,
        following --electron-limit-column (default: the rescaled ones)"""
        cols = self.base()
        cols.update(sigma_e=np.array([1e-38,2e-38,3e-38]),
                    lim_sigma_e_XENONnT_2026=np.array([-1.,3e-39,5e-39]),
                    lim_sigma_e_XENONnT_2026_rescaled=np.array([-1.,2e-39,4e-39]),
                    lim_sigma_e_DAMICM=np.array([1e-38,2e-38,3e-38]),
                    lim_sigma_e_DAMICM_rescaled=np.array([-1.,2.6e-38,3.9e-38]),
                    lim_sigma_e_DS50=np.array([-1.,5e-38,6e-38]),
                    lim_sigma_e_DS50_rescaled=np.array([-1.,-2.,7e-38]))
        path = self.root/'damicm.txt'
        scan_file(path, cols)
        curves, meta = COUPLING.generate(path, coupling=.2)
        self.assertIn('electron_DAMICM_rescaled', meta['envelope_inputs'])
        self.assertNotIn('electron_DAMICM', meta['envelope_inputs'])
        # no rescaled DAMIC-M limit at the first mass (below 2 MeV in MadDM): the published one is used there only
        self.assertIn('electron_DAMICM_fallback', meta['envelope_inputs'])
        np.testing.assert_allclose(curves['electron_DAMICM_fallback'][0], curves['electron_DAMICM'][0])
        self.assertTrue(np.isnan(curves['electron_DAMICM_fallback'][1:]).all())
        np.testing.assert_allclose(curves['upper_envelope'][0], curves['electron_DAMICM'][0])
        self.assertIn('electron_XENONnT_2026_rescaled', meta['envelope_inputs'])
        self.assertNotIn('electron_XENONnT_2026', meta['envelope_inputs'])
        # DarkSide-50: the rescaled limit (halo of the card) enters; at the second mass it is -2 (no sensitivity in
        # the halo of the card): no fallback to the published limit there
        self.assertIn('electron_DS50_rescaled', meta['envelope_inputs'])
        self.assertNotIn('electron_DS50', meta['envelope_inputs'])
        self.assertTrue(np.isnan(curves['electron_DS50_fallback']).all())
        _, meta = COUPLING.generate(path, coupling=.2, electron_limit_column='lim_sigma_e_XENONnT_2026')
        self.assertIn('electron_DAMICM', meta['envelope_inputs'])
        self.assertNotIn('electron_DAMICM_rescaled', meta['envelope_inputs'])
        self.assertIn('electron_XENONnT_2026', meta['envelope_inputs'])
        self.assertNotIn('electron_XENONnT_2026_rescaled', meta['envelope_inputs'])
        self.assertNotIn('electron_DAMICM_rescaled_fallback', meta['envelope_inputs'])
        # the old column names of the option still work (before the experiment, before the year of the paper)
        for old in ('lim_sigma_e', 'lim_sigma_e_XENONnT'):
            _, meta = COUPLING.generate(path, coupling=.2, electron_limit_column=old)
            self.assertIn('electron_XENONnT_2026', meta['envelope_inputs'])
        self.assertEqual(COUPLING.electron_label('lim_sigma_e_DAMICM_rescaled'), 'DAMIC-M; rescaled to the model')
        self.assertEqual(SUMMARY.electron_label('lim_sigma_e_DAMICM_rescaled'), 'DAMIC-M; rescaled to the model')
        self.assertEqual(SUMMARY.electron_label('lim_sigma_e_XENONnT_2026_rescaled'),
                         'XENONnT (2026); rescaled to the model')
        self.assertEqual(COUPLING.electron_label('lim_sigma_e_XENONnT_2026'), 'XENONnT (2026); published convention')
        # a scan with the XENONnT names without the year (before XENONnT (2025) was added) plots as XENONnT (2026)
        old = {('lim_sigma_e_XENONnT' + k[len('lim_sigma_e_XENONnT_2026'):] if k.startswith('lim_sigma_e_XENONnT_2026')
                else k): v for k, v in cols.items()}
        scan_file(self.root/'old_xenonnt.txt', old)
        curves_old, meta_old = COUPLING.generate(self.root/'old_xenonnt.txt', coupling=.2)
        self.assertIn('electron_XENONnT_2026_rescaled', meta_old['envelope_inputs'])
        np.testing.assert_allclose(curves_old['upper_envelope'], curves['upper_envelope'])
        manifest = SUMMARY.generate(dict(old), self.root, 'old_xenonnt')
        self.assertIn('lim_sigma_e_XENONnT_2026_rescaled', manifest['plots']['electron_recoil']['columns'])

    def test_direct_nucleon_uses_the_ratios(self):
        """scans with R_DD_*: the ratios against R = 1 and the model cross sections; coupling at the limit
        g_ref R^(-1/4), XLZD and the neutrino fog outside the envelope"""
        cols = self.base()
        n = lambda *v: np.array(v, float)
        cols.update(sigmaN_SI_p=n(1e-46, 2e-46, 3e-46), sigmaN_SI_n=n(1e-46, 2e-46, 3e-46),
                    sigmaN_SD_p=n(0., 0., 0.), sigmaN_SD_n=n(0., 0., 0.),
                    R_DD_LZ=n(16., 1., .5), DD_LZ_limit_code=n(1, 1, 1), R_DD_PICO=n(-1., 1e-3, 1e-3),
                    R_DD_XLZD=n(1e3, 80., 20.), DD_XLZD_limit_code=n(1, 1, 1), DD_LZ_SI_fraction=n(1., 1., 1.),
                    R_fog_Xe=n(1e3, 1e2, 10.), lim_sigmaN_SI_p_LZ=n(1e-47, 1e-47, 1e-47),
                    R_DD_XENONnT_2025=n(81., -1., -1.), DD_XENONnT_2025_limit_code=n(1, -1, -1),
                    R_DD_XENONnT_2026=n(16., -1., -1.), DD_XENONnT_2026_limit_code=n(1, -1, -1))
        manifest = SUMMARY.generate(cols, self.root, 'ratios')
        self.assertEqual(manifest['plots']['dd_ratios']['columns'],
                         ['R_DD_LZ', 'R_DD_PICO', 'R_DD_XENONnT_2025', 'R_DD_XENONnT_2026', 'R_DD_XLZD', 'R_fog_Xe',
                          'dd_exclusion_threshold'])
        self.assertIn('sigmaN_SI_p', manifest['plots']['dd_cross_sections']['columns'])
        # the model cross sections against the limits rescaled to the model, sigma_X / R
        comparison = manifest['plots']['dd_comparison']['columns']
        for key in ('sigmaN_SI_p', 'lim_sigmaN_SI_p_resc_LZ', 'lim_sigmaN_SI_p_resc_PICO', 'lim_sigmaN_SI_p_resc_XLZD',
                    'lim_sigmaN_SI_p_resc_fog', 'sigmaN_SI_n'):
            self.assertIn(key, comparison)
        self.assertNotIn('sigmaN_SD_p', comparison)
        self.assertNotIn('dd_limits', manifest['plots'])
        rescaled = SUMMARY.dd_rescaled_columns(dict(cols))
        styles = dict((key, props) for key, _, props in rescaled)
        self.assertEqual(styles['lim_sigmaN_SI_p_resc_LZ']['ls'], '--')
        self.assertEqual(styles['lim_sigmaN_SI_p_resc_XENONnT_2025']['ls'], '-.')
        self.assertIn('lim_sigmaN_SI_p_resc_XENONnT_2026', comparison)
        self.assertEqual(styles['lim_sigmaN_SI_p_resc_XLZD']['ls'], ':')
        self.assertEqual(styles['lim_sigmaN_SI_p_resc_fog']['ls'], ':')
        work = dict(cols)
        SUMMARY.dd_rescaled_columns(work)
        np.testing.assert_allclose(work['lim_sigmaN_SI_p_resc_LZ'], cols['sigmaN_SI_p'] / cols['R_DD_LZ'])
        self.assertTrue(np.isnan(work['lim_sigmaN_SI_p_resc_PICO'][0]))
        np.testing.assert_allclose(work['lim_sigmaN_SI_p_resc_PICO'][1:], cols['sigmaN_SI_p'][1:] / 1e-3)
        self.assertTrue(np.isnan(work['lim_sigmaN_SD_p_resc_LZ']).all())
        for name in ('DD_EQ', 'DD_EQ_COLORS', 'dd_channels', 'fog_predictions'):
            self.assertFalse(hasattr(SUMMARY, name), name)
            self.assertFalse(hasattr(COUPLING, name), name)
        path = self.root/'ratios.txt'
        scan_file(path, cols)
        curves, meta = COUPLING.generate(path, coupling=.2)
        np.testing.assert_allclose(curves['LZ'], .2*cols['R_DD_LZ']**-.25)
        self.assertTrue(np.isnan(curves['PICO'][0]))
        self.assertEqual(sorted(k for k in meta['envelope_inputs']), ['LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026'])
        # the coupling at the XENONnT limits (only where they have a limit, 3 - 12 GeV)
        np.testing.assert_allclose(curves['XENONnT_2025'][0], .2*81.**-.25)
        self.assertTrue(np.isnan(curves['XENONnT_2025'][1:]).all())
        self.assertIn('XENONnT_2025', meta['direct_reference_sources'])
        self.assertIn('R_fog_Xe', curves)

    def test_old_nucleon_columns_are_ignored(self):
        """scans written before the ratios R_DD_* (sigma_p / sigma_n limits, equivalent cross sections): no DM-nucleon
        entries are drawn and the plotters do not fail"""
        cols = self.base()
        n = lambda *v: np.array(v, float)
        cols.update(sigmaN_SI_p=n(1e-46, 2e-46, 3e-46), lim_sigmaN_SI_p=n(1e-47, 1e-47, 1e-47),
                    sigmaN_SI_eq=n(5e-47, 6e-47, 7e-47), lim_sigmaN_SI_eq=n(1e-47, 1e-47, 1e-47),
                    SigmaN_fog_SI=n(1e-49, 2e-49, 3e-49), sigma_e=n(1e-38, 2e-38, 3e-38),
                    lim_sigma_e_XENONnT=n(-1., 3e-39, 5e-39))
        manifest = SUMMARY.generate(cols, self.root, 'old')
        for kind in ('dd_ratios', 'dd_comparison', 'dd_limits'):
            self.assertNotIn(kind, manifest['plots'])
        self.assertIn('electron_recoil', manifest['plots'])
        path = self.root/'old.txt'
        scan_file(path, cols)
        curves, meta = COUPLING.generate(path, coupling=.2)
        for key in ('SI_p', 'SI_eq', 'SigmaN_fog_SI'):
            self.assertNotIn(key, curves)
        self.assertIn('electron_XENONnT_2026', meta['envelope_inputs'])

    def test_relic_only_and_indirect_only(self):
        for kind in ('relic','indirect'):
            cols = self.base()
            if kind == 'relic':
                cols['Omegah^2'] = np.array([.06,.12,.24])
                expected_plot = 'relic_density'
            else:
                cols['tot_SM_xsec'] = np.array([1e-26,2e-26,3e-26])
                cols['Fermi_sigmav'] = np.array([2e-26,4e-26,6e-26])
                expected_plot = 'sigmav_limits'
            with self.subTest(kind=kind):
                manifest = SUMMARY.generate(cols,self.root,kind)
                self.assertIn(expected_plot, manifest['plots'])
                path = self.root/(kind+'.txt')
                scan_file(path,cols)
                curves,meta = COUPLING.generate(path,coupling=.1)
                key = 'relic_target' if kind=='relic' else 'dwarfs'
                expected = .1*(cols['Omegah^2']/.12)**.25 if kind=='relic' else np.full(3,.1*2**.25)
                np.testing.assert_allclose(curves[key],expected)

    def test_parameter_grid_is_split_and_selection_accepts_a_coupling_axis(self):
        cols = {'run':np.array(['a','b','c','d']), 'mass#1':np.array([1.,2.,1.,2.]),
                'DMINPUTS#1':np.array([.1,.1,.2,.2]), 'Omegah2':np.array([.12,.12,.06,.06])}
        for module in (SUMMARY, COUPLING):
            axis,slices = module.scan_slices(cols,'mass#1')
            self.assertEqual(axis,'mass#1')
            self.assertEqual(len(slices),2)
            self.assertEqual(slices[0][1],'DMINPUTS#1=0.1')
            axis,selected = module.scan_slices(cols,'DMINPUTS#1',select=['mass#1=2'])
            self.assertEqual(axis,'DMINPUTS#1')
            self.assertEqual(list(selected[0][2]['run']),['b','d'])
        path=self.root/'grid.txt'
        scan_file(path,cols)
        result=COUPLING.generate(path,coupling_column='DMINPUTS#1')
        self.assertEqual(len(result),2)
        self.assertEqual(len(list(self.root.glob('*coupling_mass.pdf'))),2)
        manifest=SUMMARY.generate(cols,self.root,'grid')
        self.assertEqual(len(manifest['slices']),2)
        with self.assertRaisesRegex(ValueError,'No rows'):
            SUMMARY.scan_slices(cols,select=['mass#1=100'])

    def test_combined_analyses_and_coupling_column_use_the_same_selected_rows(self):
        cols=self.base()
        cols.update(**{'DMINPUTS#1':np.array([.1,.2,.3]),
                       'xsi':np.ones(3), 'Omegah2':np.array([.12,.1,.08]),
                       'sigmav(xf)':np.array([3e-26,3e-26,3e-26]),
                       'sigmaN_SI_p':np.array([1e-46,1e-45,1e-44]),
                       'R_DD_LZ':np.array([10.,10.,10.]),
                       'tot_SM_xsec':np.array([1e-26,2e-26,3e-26]),
                       'Fermi_sigmav':np.array([2e-26,4e-26,6e-26])})
        manifest=SUMMARY.generate(cols,self.root,'combined',mass_column='DMINPUTS#1')
        for name in ('relic_density','sigmav_limits','dd_comparison'):
            self.assertIn(name,manifest['plots'])
        path=self.root/'scan.v1.txt'
        scan_file(path,cols)
        curves,meta=COUPLING.generate(path,coupling_column='DMINPUTS#1')
        np.testing.assert_allclose(curves['LZ'],cols['DMINPUTS#1']*.1**.25)
        self.assertEqual(meta['relic_target_method'],'freezeout_rate')
        self.assertTrue((self.root/'scan.v1_coupling_mass.pdf').exists())
        self.assertEqual(meta['coupling_column'],'DMINPUTS#1')
        colors=[style['color'] for style in meta['plot_styles']]
        self.assertEqual(len(colors),len(set(colors)))

    def test_zero_or_unavailable_limits_are_not_drawn_as_constraints(self):
        cols=self.base()
        cols.update(sigma_e=np.zeros(3),lim_sigma_e=np.full(3,-1.),Omegah2=np.full(3,-1.))
        manifest=SUMMARY.generate(cols,self.root,'empty')
        self.assertEqual(manifest['plots'],{})
        path=self.root/'empty.txt'
        scan_file(path,cols)
        curves,meta=COUPLING.generate(path)
        self.assertFalse(meta['plot_created'])
        self.assertTrue(np.isnan(curves['upper_envelope']).all())
        self.assertFalse((self.root/'empty_coupling_mass.pdf').exists())


if __name__=='__main__':
    unittest.main()
