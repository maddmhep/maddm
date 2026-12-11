"""Neutrino fog and XLZD references: rhoDM rescaling, download at generation, projected-versus-current semantics."""
import io
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import data_install
import direct_references as refs
from indirect import pbar_interface, gce_interface
from test_pbar_integration import record
from test_scan_plotters import SUMMARY, COUPLING, scan_file


class ReferenceTests(unittest.TestCase):
    def test_log_interpolation_and_no_extrapolation(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'table.txt'
            path.write_text('# mass sigma\n1 1e-40\n100 1e-44\n')
            self.assertAlmostEqual(refs.interpolate(path, 10)/1.e-42, 1.)
            for mass in (0., .99, 101., float('nan')):
                self.assertEqual(refs.interpolate(path, mass), -1.)
            self.assertEqual(refs.interpolate(path, 100), 1.e-44)

    @staticmethod
    def fog_root(folder):
        root = Path(folder)
        floors = root/'NeutrinoFog'/'data'/'floors'; floors.mkdir(parents=True)
        for name in refs.FOG_FILES.values():
            (floors/name).write_text('# mass sigma\n1 1e-40\n100 1e-44\n')
        return root

    def test_fog_is_rescaled_to_rhoDM(self):
        with tempfile.TemporaryDirectory() as folder:
            root = self.fog_root(folder)
            native = refs.evaluate(10., rhoDM=.3, root=root)
            double = refs.evaluate(10., rhoDM=.6, root=root)
            for key in refs.FOG_KEYS:
                self.assertAlmostEqual(native[key]/1e-42, 1.)
                self.assertAlmostEqual(double[key]/native[key], .5)
            self.assertEqual(refs.evaluate(1e3, rhoDM=.6, root=root)['SigmaN_fog_SI'], -1.)
            mass, sigma = refs.fog_tables(.6, root=root)['SigmaN_fog_SD_n']
            np.testing.assert_allclose(sigma, [.5e-40, .5e-44])
        with tempfile.TemporaryDirectory() as folder:
            missing = refs.evaluate(10., rhoDM=.3, root=folder)
            self.assertTrue(all(missing[key] == -1. for key in refs.FOG_KEYS))
            self.assertEqual(len(missing['DD_reference_warnings']), 1)
            self.assertIn('install neutrino_fog', missing['DD_reference_warnings'][0])

    def test_fog_is_downloaded_by_generate_and_evaluated_only_for_direct_nucleon(self):
        import ast
        run = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        calls = lambda tree, name: [n for n in ast.walk(tree) if isinstance(n, ast.Call)
                                    and isinstance(n.func, ast.Attribute) and n.func.attr == name]
        # launch never downloads
        self.assertEqual(calls(run, 'install_neutrino_fog'), [])
        # the fog is computed in the `if self.mode['direct_nucleon']:` block only
        # (besides the rescaled fog of DD_limits.json, dd_rescaled_limits, written only for direct_nucleon)
        grid = next(n for n in ast.walk(run) if isinstance(n, ast.FunctionDef) and n.name == 'dd_rescaled_limits')
        evaluate = [n for n in calls(run, 'evaluate') if isinstance(n.func.value, ast.Name)
                    and n.func.value.id == 'direct_references' and n not in list(ast.walk(grid))]
        self.assertEqual(len(evaluate), 1)
        blocks = [n for n in ast.walk(run) if isinstance(n, ast.If) and evaluate[0] in ast.walk(n)]
        self.assertEqual(ast.unparse(blocks[-1].test), "self.mode['direct_nucleon']")
        interface = ast.parse((refs.ROOT/'maddm_interface.py').read_text())
        generate = next(n for n in ast.walk(interface) if isinstance(n, ast.FunctionDef) and n.name == 'generate_direct')
        self.assertTrue(calls(generate, 'install_neutrino_fog'))
        launch = next(n for n in ast.walk(interface) if isinstance(n, ast.FunctionDef) and n.name == 'do_launch')
        self.assertEqual(calls(launch, 'install_neutrino_fog'), [])

    def test_xlzd_limits_come_from_rapidd_and_are_off_by_default(self):
        import ast
        from test_sigmav_channel_limits import ENV
        tree = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        param = next(n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                     and n.func.attr == 'add_param' and n.args and getattr(n.args[0], 'value', None) == 'xlzd_limits')
        self.assertEqual(param.args[1].value, 'off')
        self.assertEqual(ast.literal_eval(next(k.value for k in param.keywords if k.arg == 'allowed')),
                         ['off', '200ty', '1000ty'])
        limits = ENV['ExpConstraints']()
        limits.load_constraints()
        xlzd = refs.ROOT/'vendor'/'RAPIDD_for_DM'/'lib'/'experiments'/'XLZD'
        if not (xlzd/'XLZD_SI_200ty.dat').is_file():
            self.skipTest('RAPIDD submodule (vendor/RAPIDD_for_DM) not checked out')
        for exposure in ('200ty', '1000ty'):
            for name, value in (('SI', lambda m: limits.SI_max(m, 'XLZD_'+exposure)),
                                ('SDp', lambda m: limits.SD_max(m, 'p', 'XLZD_'+exposure)),
                                ('SDn', lambda m: limits.SD_max(m, 'n', 'XLZD_'+exposure))):
                data = np.loadtxt(xlzd/('XLZD_%s_%s.dat' % (name, exposure)))
                i = len(data)//2
                limits.set_rhoDM(.3)
                self.assertAlmostEqual(value(data[i, 0])/data[i, 1], 1., places=10)
                limits.set_rhoDM(.6)
                self.assertAlmostEqual(value(data[i, 0])/data[i, 1], .5, places=10)
                # linear extrapolation above the table, nothing above 1e15 GeV
                top = data[np.argmax(data[:, 0])]
                self.assertAlmostEqual(value(10.*top[0])/(5.*top[1]), 1., places=10)
                self.assertEqual(value(2e15), -1)
        limits.set_rhoDM(.3)
        mass, sigma, table_max = limits.dd_limit_table('si_xlzd_200ty', 1e9)
        self.assertEqual(mass[-1], 1e9)
        self.assertEqual(table_max, np.loadtxt(xlzd/'XLZD_SI_200ty.dat')[:, 0].max())
        self.assertIsNone(limits.dd_limit_table('missing', 1e3))

    def test_xenonnt_limits_no_extrapolation(self):
        """XENONnT (2025) and (2026): SI and SD_n tables of RAPIDD (3 - 12 and 3 - 8 GeV), rescaled to rhoDM, -1
        outside them (no extrapolation), no SD_p limit; dd_limits_at gives SI and SD_n only"""
        from test_sigmav_channel_limits import ENV
        limits = ENV['ExpConstraints']()
        limits.load_constraints()
        xnt = refs.ROOT/'vendor'/'RAPIDD_for_DM'/'lib'/'experiments'/'XENONnT'
        if not (xnt/'XENONnT_2025_SI.dat').is_file():
            self.skipTest('RAPIDD submodule (vendor/RAPIDD_for_DM) not checked out')
        self.assertEqual(set(limits.DD_NO_EXTRAPOLATION), {'si_xenonnt_2025', 'sd_neutron_xenonnt_2025',
                                                           'si_xenonnt_2026', 'sd_neutron_xenonnt_2026'})
        for year, m_max in (('2025', 12.), ('2026', 8.)):
            exp = 'XENONnT_' + year
            for name, value in (('SI', lambda m: limits.SI_max(m, exp)), ('SDn', lambda m: limits.SD_max(m, 'n', exp))):
                data = np.loadtxt(xnt/('XENONnT_%s_%s.dat' % (year, name)))
                self.assertEqual((data[0, 0], data[-1, 0]), (3., m_max))
                limits.set_rhoDM(.3)
                for m, sig in data:
                    self.assertAlmostEqual(value(m)/sig, 1., places=10)
                limits.set_rhoDM(.6)
                self.assertAlmostEqual(value(data[2, 0])/data[2, 1], .5, places=10)
                limits.set_rhoDM(.3)
                self.assertEqual(value(2.9), -1)
                self.assertEqual(value(m_max*1.001), -1)
                self.assertEqual(value(1e3), -1)
                mass, _, table_max = limits.dd_limit_table(limits.DD_LIMIT_KEYS[exp]['SI' if name == 'SI' else 'SD_n'],
                                                           1e3)
                self.assertEqual((mass[-1], table_max), (m_max, m_max))
            self.assertEqual(limits.SD_max(6., 'p', exp), -1)
            at = limits.dd_limits_at(6., exp, quiet=True)
            self.assertEqual(set(at), {'SI', 'SD_n'})
            self.assertTrue(all(v > 0 for v in at.values()))
            self.assertTrue(all(v == -1 for v in limits.dd_limits_at(50., exp, quiet=True).values()))
        # the other limits are still extrapolated above their tables
        lz = np.loadtxt(refs.ROOT/'vendor'/'RAPIDD_for_DM'/'lib'/'experiments'/'lz2024'/'LZ2024_SI.dat')
        top = lz[np.argmax(lz[:, 0])]
        self.assertAlmostEqual(limits.SI_max(10.*top[0])/(10.*top[1]), 1., places=10)

    def test_xenonnt_verdict_and_rescaled_limits(self):
        """dd_rescaled_results: a light model excluded only by XENONnT (2025) (R from its SD_n limit for an
        SD_p-dominated model: no SD_p limit), XENONnT (2026) with no limit at the mass, LZ without limit"""
        s = self.run_scope()
        inputs = {'LZ': {'model': 1., 'ref_per_sigma': {'SI': 0., 'SD_n': 0., 'SD_p': 0.},
                         'limits': ('SD_p', 'SI', 'SD_n')},
                  'XENONnT_2025': {'model': 4., 'ref_per_sigma': {'SI': 1e39, 'SD_n': 1e34}, 'limits': ('SD_n', 'SI')},
                  'XENONnT_2026': {'model': 4., 'ref_per_sigma': {'SI': 1e39, 'SD_n': 1e34}, 'limits': ('SD_n', 'SI')}}
        published = {'LZ': {'SI': -1, 'SD_n': -1, 'SD_p': -1}, 'XENONnT_2025': {'SI': 2e-45, 'SD_n': 2e-34},
                     'XENONnT_2026': {'SI': -1, 'SD_n': -1}}
        sig = {'SI_p': 0., 'SI_n': 0., 'SD_p': 1e-38, 'SD_n': 1e-41}
        out = s['dd_rescaled_results'](inputs, published, sig)
        self.assertEqual(out['R_DD_LZ'], -1.)
        self.assertAlmostEqual(out['R_DD_XENONnT_2025'], 2.)
        self.assertEqual((out['DD_XENONnT_2025_limit'], out['DD_XENONnT_2025_limit_code']), ('SD_n', 2))
        self.assertAlmostEqual(out['lim_sigmaN_SD_p_resc_XENONnT_2025'], 5e-39)
        self.assertEqual(out['lim_sigmaN_SD_p_XENONnT_2025'], -1.)          # no SD_p limit published
        self.assertEqual(out['lim_sigmaN_SD_n_XENONnT_2025'], 2e-34)
        self.assertEqual((out['R_DD_XENONnT_2026'], out['DD_XENONnT_2026_limit_code']), (-1., -1))
        self.assertEqual(out['lim_sigmaN_SD_p_resc_XENONnT_2026'], -1.)
        self.assertEqual(s['DD_REFERENCES']['XENONnT_2025'], 'XENONnT_2025')
        self.assertEqual(s['DD_EXPERIMENTS']['XENONnT_2026'], ('XENONnT (2026)', 'Xe'))

    @staticmethod
    def run_scope(*methods, **extra):
        """module-level DD_* / dd_* definitions and the given MADDMRunCmd methods of maddm_run_interface.py"""
        import ast
        from test_sigmav_channel_limits import ENV
        tree = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        scope = dict(ENV, **extra)
        for node in tree.body:
            if isinstance(node, ast.Assign) and any(getattr(t, 'id', '').startswith(('DD_', 'DME_', '__dme_'))
                                                    for t in node.targets) or \
                    isinstance(node, ast.FunctionDef) and node.name.startswith(('dd_', 'dme_')):
                exec(compile(ast.Module(body=[node], type_ignores=[]), 'maddm_run_interface.py', 'exec'), scope)
        run = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'MADDMRunCmd')
        for node in run.body:
            if isinstance(node, ast.FunctionDef) and node.name in methods:
                exec(compile(ast.Module(body=[node], type_ignores=[]), 'maddm_run_interface.py', 'exec'), scope)
        return scope

    def test_direct_mode_is_gone(self):
        """the direct detection rates are always computed: no direct_mode in the cards nor in MADDMRunCmd, and the
        old shortcuts 'set limit' / 'set limit_and_rates' log an error naming the removal"""
        import ast
        from test_sigmav_channel_limits import ENV
        for card in ('maddm_card.dat', 'maddm_card_full.dat'):
            self.assertNotIn('direct_mode', (refs.ROOT/'Templates'/'Cards'/card).read_text())
        tree = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        self.assertFalse([n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                          and n.func.attr == 'add_param' and n.args
                          and getattr(n.args[0], 'value', None) == 'direct_mode'])
        run = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'MADDMRunCmd')
        self.assertNotIn('direct_rates', [n.name for n in run.body if isinstance(n, ast.FunctionDef)])
        selector = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'MadDMSelector')
        method = next(n for n in selector.body if isinstance(n, ast.FunctionDef) and n.name == 'direct_mode_removed')
        scope = dict(ENV)
        exec(compile(ast.Module(body=[method], type_ignores=[]), 'maddm_run_interface.py', 'exec'), scope)
        with self.assertLogs('sigmav_test', level='ERROR') as log:
            scope['direct_mode_removed'](None)
        self.assertIn('direct_mode was removed', log.output[0])
        shortcuts = next(n for n in ast.walk(selector) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                         and n.func.attr == 'update' and 'special_shortcut' == getattr(n.func.value, 'attr', ''))
        entries = dict((k.value, ast.unparse(v)) for k, v in zip(shortcuts.args[0].keys, shortcuts.args[0].values))
        for name in ('limit', 'limit_and_rates'):
            self.assertIn('direct_mode_removed', entries[name])

    def test_pico_ratio_uses_the_pico_signal_model_and_halo(self):
        """R_DD_PICO of a proton-only SD model with the real RAPIDD inputs: the reference model of the PICO-60 curve
        is the one-body Fitz2012 rate (the PICO signal model), 1.31 times the HMS one, so R_PICO = sigma_SD^p /
        (1.31 sigma_lim) with the PICO halo; with the default SHM of the card the faster halo adds 5-15% at 100 GeV"""
        import sys
        rapidd_dir = refs.ROOT/'vendor'/'RAPIDD_for_DM'
        lib = rapidd_dir/'lib'/'build'/('libRAPIDD.dylib' if sys.platform == 'darwin' else 'libRAPIDD.so')
        if not lib.is_file():
            self.skipTest('requires the RAPIDD shared library')
        if str(rapidd_dir) not in sys.path:
            sys.path.insert(0, str(rapidd_dir))
        import rapidd
        from rapidd import chiral_eft as ce
        from rapidd.calc_dRdE import nucleon_counts_mdm
        from rapidd.alpha_map import sigmaSD_nucleon_mdm
        card = {'rhoDM': 0.3, 'vmp': 238., 'vescape': 544., 'vSun_r': 11.1, 'vSun_phi': 12.2, 'vSun_theta': 7.3,
                'vEarth_mod': 29.8,
                'SPu': 0.0153, 'SPd': 0.0191, 'SPs': 0.0447, 'SPg': 1 - 0.0153 - 0.0191 - 0.0447,
                'SNu': 0.0110, 'SNd': 0.0273, 'SNs': 0.0447, 'SNg': 1 - 0.0110 - 0.0273 - 0.0447,
                'VPu': 2.0, 'VPd': 1.0, 'VNu': 1.0, 'VNd': 2.0,
                'AVPu': 0.842, 'AVPd': -0.427, 'AVPs': -0.085, 'AVNu': -0.427, 'AVNd': 0.842, 'AVNs': -0.085,
                'SigPu': 0.84, 'SigPd': -0.23, 'SigPs': -0.046, 'SigNu': -0.23, 'SigNd': 0.84, 'SigNs': -0.046}
        # axial-vector alphas with c4_n = 0: alpha_u AVNu + alpha_d AVNd = 0
        alphaq = {'alpha_u': (0., 0., 1e-6, 0.), 'alpha_d': (0., 0., 1e-6 * 0.427 / 0.842, 0.)}
        s = self.run_scope()
        try:
            for m in (30., 100., 1000.):
                sig_p, sig_n = sigmaSD_nucleon_mdm(card, alphaq, m)
                self.assertLess(sig_n, 1e-12 * sig_p)
                sigma = {'SI_p': 0., 'SI_n': 0., 'SD_p': sig_p, 'SD_n': sig_n}
                lim = {'PICO': {'SD_p': 0.5 * sig_p}}
                counts = nucleon_counts_mdm(card, alphaq, m, ('PICO60',), halo_path=ce.PICO60_HALO_PATH)['PICO60']
                pico = s['dd_rescaled_results']({'PICO': counts}, lim, sigma)
                self.assertAlmostEqual(pico['R_DD_PICO'] * 1.31 / 2., 1., delta=0.01)
                self.assertAlmostEqual(pico['lim_sigmaN_SD_p_resc_PICO'] / (1.31 * 0.5 * sig_p), 1., delta=0.01)
                self.assertEqual(pico['lim_sigmaN_SD_p_PICO'], 0.5 * sig_p)
                shm = s['dd_rescaled_results']({'PICO': nucleon_counts_mdm(card, alphaq, m, ('PICO60',))['PICO60']},
                                               lim, sigma)
                if m == 100.:
                    self.assertTrue(1.05 < shm['R_DD_PICO'] / pico['R_DD_PICO'] < 1.15)
        finally:
            rapidd.read_halo(rapidd.halo_path)

    def test_ratio_limit_choice_and_special_values(self):
        """R = N_model / (sigma_lim N_ref/sigma) of the preferred limit with a value (fallback otherwise); rescaled
        limit sigma_X/R; -1 no limit, no reference table or no model rate, 0 no signal; -2 no sensitivity (R = 0) or
        zero cross section"""
        s = self.run_scope()
        self.assertNotIn('DD_EQUIVALENT_KEYS', s)
        self.assertNotIn('dd_rescaling', s)
        lz = {'model': 2., 'ref_per_sigma': {'SI': 1e47, 'SD_n': 0.5e42, 'SD_p': 1e40}, 'limits': ('SD_n', 'SI', 'SD_p')}
        published = {'SI': 1e-47, 'SD_n': 1e-41, 'SD_p': 1e-40}
        R, limit = s['dd_ratio'](lz, published)
        self.assertEqual(limit, 'SD_n'); self.assertAlmostEqual(R, 0.4)
        # the preferred limit has no value at this mass (-1): fallback
        R, limit = s['dd_ratio'](lz, dict(published, SD_n=-1))
        self.assertEqual(limit, 'SI'); self.assertAlmostEqual(R, 2.)
        # no reference counts (below the first nonzero mass, or nan: no table): (-1, '')
        for bad in (0., float('nan'), float('inf'), -3.):
            self.assertEqual(s['dd_ratio']({'model': 2., 'ref_per_sigma': {'SD_p': bad}, 'limits': ('SD_p',)},
                                           {'SD_p': 1e-40}), (-1., ''))
        # model without signal: (0, limit); model rate unavailable: (-1, '')
        self.assertEqual(s['dd_ratio']({'model': 0., 'ref_per_sigma': {'SD_p': 1e40}, 'limits': ('SD_p',)},
                                       {'SD_p': 1e-40}), (0., 'SD_p'))
        self.assertEqual(s['dd_ratio']({'model': float('nan'), 'ref_per_sigma': {'SD_p': 1e40}, 'limits': ('SD_p',)},
                                       {'SD_p': 1e-40}), (-1., ''))
        self.assertEqual(s['dd_ratio'](None, published), (-1., ''))
        sig_ratio = s['dd_signal_ratio']
        self.assertAlmostEqual(sig_ratio(lz, 'SI', 1e-47), 2.)
        self.assertEqual(sig_ratio(lz, 'SI', 0.), -1.)
        self.assertEqual(sig_ratio(lz, 'missing', 1e-47), -1.)
        lim = s['dd_rescaled_limit']
        self.assertAlmostEqual(lim(1e-46, 0.5), 2e-46)
        self.assertEqual(lim(1e-46, -1.), -1.)
        self.assertEqual(lim(-1., 0.5), -1.)
        self.assertEqual(lim(1e-46, 0.), -2.)
        self.assertEqual(lim(0., 0.5), -2.)
        # all the keys of one point; XLZD uses the LZ counts with its own limits
        inputs = {'LZ': {'model': 2., 'ref_per_sigma': {'SI': 1e47, 'SD_n': 2e42, 'SD_p': 2e41},
                         'limits': ('SI', 'SD_n', 'SD_p')},
                  'PICO': {'model': 0., 'ref_per_sigma': {'SD_p': 1e40}, 'limits': ('SD_p',)}}
        limits = {'LZ': {'SI': 1e-47, 'SD_n': 1e-42, 'SD_p': 1e-41}, 'PICO': {'SD_p': 1e-40},
                  'XLZD': {'SI': 1e-49, 'SD_n': 1e-44, 'SD_p': 1e-43}}
        sig = {'SI_p': 1e-46, 'SI_n': 4e-46, 'SD_p': 0., 'SD_n': 1e-44}
        out = s['dd_rescaled_results'](inputs, limits, sig)
        self.assertAlmostEqual(out['R_DD_LZ'], 2.); self.assertEqual(out['DD_LZ_limit'], 'SI')
        self.assertEqual(out['DD_LZ_limit_code'], 1)
        self.assertEqual(out['R_DD_PICO'], 0.)
        self.assertAlmostEqual(out['R_DD_XLZD'], 200.)
        self.assertAlmostEqual(out['lim_sigmaN_SI_n_resc_LZ'], 2e-46)
        self.assertEqual(out['lim_sigmaN_SD_p_resc_LZ'], -2.)
        self.assertEqual(out['lim_sigmaN_SI_p_resc_PICO'], -2.)
        self.assertAlmostEqual(out['lim_sigmaN_SD_n_resc_XLZD'], 5e-47)
        # the published limits used, saved even if redundant
        self.assertEqual(out['lim_sigmaN_SI_p_LZ'], 1e-47); self.assertEqual(out['lim_sigmaN_SI_n_LZ'], 1e-47)
        self.assertEqual(out['lim_sigmaN_SD_n_XLZD'], 1e-44); self.assertEqual(out['lim_sigmaN_SD_p_PICO'], 1e-40)
        self.assertEqual(out['lim_sigmaN_SI_p_PICO'], -1.)
        self.assertFalse([k for k in out if 'curve' in k])
        # no DM-quark process: no inputs, everything -1
        out = s['dd_rescaled_results'](None, limits, dict.fromkeys(sig, -1.))
        self.assertEqual(out['R_DD_LZ'], -1.); self.assertEqual(out['DD_LZ_limit_code'], -1)
        self.assertEqual(out['lim_sigmaN_SI_p_resc_PICO'], -1.)
        # neutrino fog: N_model^fog / N_ref^fog(sigma_fog) of the reference model of R_DD_LZ
        fog = {'model': 2., 'ref_per_sigma': {'SI': 1e47}}
        self.assertAlmostEqual(s['dd_fog_ratio'](fog, 'SI', 1e-48), 20.)
        self.assertEqual(s['dd_fog_ratio'](fog, 'SD_n', 1e-48), -1.)
        self.assertEqual(s['dd_fog_ratio'](None, 'SI', 1e-48), -1.)
        self.assertEqual(s['dd_fog_ratio'](fog, '', 1e-48), -1.)
        self.assertEqual(s['dd_fog_ratio'](fog, 'SI', -1.), -1.)
        self.assertEqual(s['dd_fog_ratio'](dict(fog, model=0.), 'SI', 1e-48), 0.)

    @staticmethod
    def rapidd_path():
        import sys
        rapidd_dir = refs.ROOT/'vendor'/'RAPIDD_for_DM'
        lib = rapidd_dir/'lib'/'build'/('libRAPIDD.dylib' if sys.platform == 'darwin' else 'libRAPIDD.so')
        if not lib.is_file():
            raise unittest.SkipTest('requires the RAPIDD shared library')
        if str(rapidd_dir) not in sys.path:
            sys.path.insert(0, str(rapidd_dir))

    def test_dme_rescaled_results(self):
        """R_DD_e_<E> = N_model / N_ref(sigma_lim^published) and lim_sigma_e_<E>_rescaled = sigma_e / R"""
        s = self.run_scope()
        counts = {'XENONnT_2026': {'model': 6e-40, 'ref_per_sigma': {'e': 1.}, 'limits': ('e',)}, 'DAMICM': None,
                  'DS50': {'model': 0., 'ref_per_sigma': {'e': 1.}, 'limits': ('e',)}}
        out = s['dme_rescaled_results'](counts, {'XENONnT_2026': 1e-40, 'DAMICM': 1e-39, 'DS50': 1e-38}, 3e-40)
        self.assertEqual(set(out), {'R_DD_e_XENONnT_2026', 'R_DD_e_DAMICM', 'R_DD_e_DS50',
                                    'lim_sigma_e_XENONnT_2026_rescaled', 'lim_sigma_e_DAMICM_rescaled',
                                    'lim_sigma_e_DS50_rescaled'})
        self.assertAlmostEqual(out['R_DD_e_XENONnT_2026'], 6.)
        self.assertAlmostEqual(out['lim_sigma_e_XENONnT_2026_rescaled'], 5e-41)
        self.assertEqual((out['R_DD_e_DAMICM'], out['lim_sigma_e_DAMICM_rescaled']), (-1., -1.))
        self.assertEqual((out['R_DD_e_DS50'], out['lim_sigma_e_DS50_rescaled']), (0., -2.))
        # no published limit at the mass: -1
        out = s['dme_rescaled_results'](counts, {'XENONnT_2026': -1, 'DAMICM': -1, 'DS50': -1}, 3e-40)
        self.assertEqual(out['R_DD_e_XENONnT_2026'], -1.)
        # the DM-electron limit of the S2-only paper is XENONnT (2026): its RAPIDD reference and report label
        self.assertEqual(s['DME_EXPERIMENTS']['XENONnT_2026'], ('XENONnT_2026', 'XENONnT_2026_e', 'Xe'))

    def test_s2_ratios(self):
        """R_DD_e_XENON10 = max over the bins of s/mu_up, R_DD_e_XENON1T = s/s_up: sigma_e / R is the equivalent
        upper limit of launch_direct_electron"""
        self.rapidd_path()
        from rapidd.stats import poisson_upper_limit, poisson_upper_limit_signal
        s = self.run_scope()
        res = {'Xenon10_signal': [1., 4.], 'Xenon10_obs': [0, 2], 'Xenon1T_signal': 3., 'Xenon1T_bkg': 2.,
               'Xenon1T_obs': 4}
        out = s['dd_s2_ratios'](res)
        mu_up = poisson_upper_limit(np.array([0, 2]), 0.9)
        self.assertAlmostEqual(out['R_DD_e_XENON10'], max(1. / mu_up[0], 4. / mu_up[1]))
        sigma_e = 2e-40
        self.assertAlmostEqual(sigma_e / out['R_DD_e_XENON10'], sigma_e * np.min(mu_up / np.array([1., 4.])))
        self.assertAlmostEqual(out['R_DD_e_XENON1T'], 3. / poisson_upper_limit_signal(4, 2., 0.9))
        self.assertEqual(s['dd_s2_ratios'](dict(res, Xenon1T_obs=-1))['R_DD_e_XENON1T'], -1.)
        self.assertEqual(s['dd_s2_ratios']({}), {'R_DD_e_XENON10': -1., 'R_DD_e_XENON1T': -1.})
        self.assertEqual(s['dd_s2_ratios'](dict(res, Xenon10_signal=[0., 0.]))['R_DD_e_XENON10'], 0.)

    def test_electron_fog_ratio(self):
        s = self.run_scope()
        fog = {'model': 2e-40, 'ref_per_sigma': {'e': 1.}, 'limits': ('e',)}
        self.assertAlmostEqual(s['dd_fog_ratio'](fog, 'e', 1e-41), 20.)
        self.assertEqual(s['dd_fog_ratio'](None, 'e', 1e-41), -1.)
        self.assertEqual(s['dd_fog_ratio'](fog, 'e', -1.), -1.)
        self.assertEqual(list(s['DME_FOG_REFERENCES']), ['Xe', 'Si', 'Ar'])

    def test_dme_counts_and_the_real_xenonnt_chain(self):
        """dme_counts: N_model of each reference from the model rates (at rho = 0.3), None without the rate of the
        target; with a heavy-mediator model and the default halo R_DD_e_XENONnT_2026 sigma_lim / sigma_e is the
        response ratio Catena2019 / Essig2017 of column 3 of XENONnT_2026_DMe_SI_RAPIDD_FF.dat (within its accuracy),
        not 1"""
        import types, warnings
        self.rapidd_path()
        import rapidd
        from rapidd.electron import coeff_from_sigma_e, difrate_electron
        s = self.run_scope('dme_counts')
        m, sigma_e = 0.1, 1e-40
        rapidd.read_halo(rapidd.halo_path)
        rapidd.read_atomic_responses(target='Xe')
        rapidd.reset_coefficients()
        rapidd.set_any_Ecoeff(coeff_from_sigma_e(sigma_e, m), 1)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            rate = difrate_electron(0.6, m, target='Xe')
        rapidd.reset_coefficients()
        h = types.SimpleNamespace(maddm_card={'rhoDM': 0.6}, _dme_model_rates={'Xe': rate})
        counts = s['dme_counts'](h, m)
        self.assertEqual(list(counts), ['XENONnT_2026', 'DAMICM', 'DS50', 'fog_Xe', 'fog_Si', 'fog_Ar'])
        self.assertIsNone(counts['DAMICM']); self.assertIsNone(counts['fog_Ar'])
        self.assertGreater(counts['fog_Xe']['model'], counts['XENONnT_2026']['model'])
        sigma_lim = 1.752352e-41
        R = s['dme_rescaled_results'](counts, {'XENONnT_2026': sigma_lim, 'DAMICM': -1, 'DS50': -1},
                                      sigma_e)['R_DD_e_XENONnT_2026']
        col3 = np.loadtxt(refs.ROOT/'vendor'/'RAPIDD_for_DM'/'lib'/'experiments'/'XENONnT'/
                          'XENONnT_2026_DMe_SI_RAPIDD_FF.dat')[6, 2]
        self.assertAlmostEqual(R * sigma_lim / sigma_e / col3, 1., delta=0.03)
        self.assertLess(R * sigma_lim / sigma_e, 0.6)
        # rhoDM of the card: N_model is taken back to rho = 0.3
        h.maddm_card['rhoDM'] = 0.3
        self.assertAlmostEqual(s['dme_counts'](h, m)['XENONnT_2026']['model'] / counts['XENONnT_2026']['model'], 2.)

    def test_dme_scan_keys(self):
        import types
        s = self.run_scope('dme_scan_keys')
        keys = s['dme_scan_keys'](types.SimpleNamespace())
        for key in ('R_DD_e_XENONnT_2026', 'R_DD_e_DAMICM', 'R_DD_e_DS50', 'R_DD_e_XENON10', 'R_DD_e_XENON1T',
                    'lim_sigma_e_XENONnT_2026', 'lim_sigma_e_XENONnT_2026_rescaled', 'lim_sigma_e_DS50_rescaled',
                    'R_fog_e_Xe', 'Sigma_e_fog_Si'):
            self.assertIn(key, keys)
        # the names without the year are gone (old scans: legacy columns of the plotters)
        for key in ('R_DD_e_XENONnT', 'lim_sigma_e_XENONnT', 'lim_sigma_e_XENONnT_rescaled'):
            self.assertNotIn(key, keys)

    def test_measurement_ratios(self):
        """R_DD_meas_<X> = N_model^LZ / N_ref,X^LZ(sigma_meas,X) of the gaussian DM-nucleon likelihood"""
        s = self.run_scope()
        inputs = {'LZ': {'model': 5., 'ref_per_sigma': {'SI': 5e46, 'SD_n': 1e41, 'SD_p': 1e40},
                         'limits': ('SI', 'SD_n', 'SD_p')}}
        out = s['dd_measurement_ratios'](inputs, {'SI': 2e-47, 'SD_p': -1})
        self.assertEqual(set(out), {'R_DD_meas_SI', 'R_DD_meas_SD_p', 'R_DD_meas_SD_n'})
        self.assertAlmostEqual(out['R_DD_meas_SI'], 5.)
        self.assertEqual(out['R_DD_meas_SD_p'], -1.); self.assertEqual(out['R_DD_meas_SD_n'], -1.)
        self.assertTrue(all(v == -1. for v in s['dd_measurement_ratios'](None, {'SI': 2e-47}).values()))

    def test_scan_columns_and_their_notes(self):
        """DM-nucleon scan columns: R per experiment with the curve code (none for PICO-60), the SI fraction and the
        fog ratio; the header explains the codes of the columns present"""
        import ast, tempfile, types
        from pathlib import Path
        tree = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        notes = next(n for n in tree.body if isinstance(n, ast.Assign) and n.targets[0].id == 'SCAN_COLUMN_NOTES')
        s = self.run_scope('dd_scan_keys', 'dd_experiments', 'write_scan_output',
                           SCAN_COLUMN_NOTES=ast.literal_eval(notes.value))
        h = types.SimpleNamespace(xlzd_exposure=lambda: '200ty', save_MadDM_card=lambda **k: None)
        h.dd_experiments = types.MethodType(s['dd_experiments'], h)
        keys = s['dd_scan_keys'](h)
        self.assertEqual(keys, ['R_DD_LZ', 'DD_LZ_limit_code', 'R_DD_PICO',
                                'R_DD_XENONnT_2025', 'DD_XENONnT_2025_limit_code',
                                'R_DD_XENONnT_2026', 'DD_XENONnT_2026_limit_code',
                                'R_DD_XLZD', 'DD_XLZD_limit_code',
                                'DD_LZ_SI_fraction', 'R_fog_Xe',
                                'lim_sigmaN_SI_p_LZ', 'lim_sigmaN_SI_n_LZ', 'lim_sigmaN_SD_p_LZ', 'lim_sigmaN_SD_n_LZ',
                                'lim_sigmaN_SD_p_PICO',
                                'lim_sigmaN_SI_p_XENONnT_2025', 'lim_sigmaN_SI_n_XENONnT_2025',
                                'lim_sigmaN_SD_n_XENONnT_2025',
                                'lim_sigmaN_SI_p_XENONnT_2026', 'lim_sigmaN_SI_n_XENONnT_2026',
                                'lim_sigmaN_SD_n_XENONnT_2026',
                                'lim_sigmaN_SI_p_XLZD', 'lim_sigmaN_SI_n_XLZD',
                                'lim_sigmaN_SD_p_XLZD', 'lim_sigmaN_SD_n_XLZD',
                                'SigmaN_fog_SI', 'SigmaN_fog_SD_p', 'SigmaN_fog_SD_n'])
        self.assertFalse([n for _, n in s['SCAN_COLUMN_NOTES'] if 'curve' in n])
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp)/'scan.txt')
            s['write_scan_output'](h, path, ['run', 'sigma_e', 'lim_sigma_e_XENONnT_2026'] + keys, header=True)
            text = Path(path).read_text()
        self.assertIn('# [04] : R_DD_LZ', text)
        self.assertIn('limit_code: published limit used for R_DD_<experiment>: 1 SI, 2 SD_n, 3 SD_p', text)
        self.assertIn('R_DD_XENONnT_2025, R_DD_XENONnT_2026 use the SI or SD_n limit', text)
        for name in ('DD_LZ_SI_fraction:', 'R_fog_Xe:', 'lim_sigma_e_<experiment>:', 'lim_sigmaN_<X>_<experiment>:',
                     'SigmaN_fog_<X>:'):
            self.assertIn('# ' + name, text)
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp)/'scan.txt')
            s['write_scan_output'](h, path, ['run', 'Omegah^2'], header=True)
            self.assertNotIn('R_DD_', Path(path).read_text())
        # DM-electron columns: their own notes (N_model/N_ref), not the DM-nucleon R_DD_ note nor the old conventions
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp)/'scan.txt')
            s['write_scan_output'](h, path, ['run', 'sigma_e', 'lim_sigma_e_XENONnT_2026_rescaled', 'R_DD_e_XENONnT_2026',
                                             'R_DD_e_XENON10', 'Sigma_e_fog_Xe', 'R_fog_e_Xe'], header=True)
            text = Path(path).read_text()
        self.assertNotIn('# R_DD_<experiment>:', text)
        for name in ('# R_DD_e_<experiment>:', '# R_fog_e_<target>:', '# Sigma_e_fog_<target>:', 's/mu_up'):
            self.assertIn(name, text)
        self.assertIn('N_model/N_ref(sigma_fog)', text)
        notes = ' '.join(n for _, n in s['SCAN_COLUMN_NOTES'])
        for old in ('RAPIDD atomic responses', 'sigma_e / DM-electron neutrino fog'):
            self.assertNotIn(old, notes)

    def test_direct_detection_table_one_verdict_per_experiment(self):
        """one verdict per experiment (XLZD only with xlzd_limits, as a projection) and always the four model
        cross sections with one rescaled limit per experiment"""
        import types
        s = self.run_scope('direct_detection_table', 'xlzd_exposure', 'dd_experiments')
        s['ExpConstraints'] = types.SimpleNamespace(XLZD_EXPOSURES=('200ty', '1000ty'))
        res = {'sigmaN_SI_p': 1e-46, 'sigmaN_SI_n': 0., 'sigmaN_SD_p': 1e-40, 'sigmaN_SD_n': 1e-41,
               'R_DD_LZ': 0.4, 'DD_LZ_limit': 'SI', 'R_DD_PICO': 0.03, 'DD_PICO_limit': 'SD_p',
               'R_DD_XLZD': 3.1, 'DD_XLZD_limit': 'SI'}
        res.update({'R_DD_XENONnT_2025': 2.5, 'DD_XENONnT_2025_limit': 'SD_n', 'R_DD_XENONnT_2026': -1.,
                    'DD_XENONnT_2026_limit': ''})
        for X in ('SI_p', 'SI_n', 'SD_p', 'SD_n'):
            for e in ('LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026', 'XLZD'):
                res['lim_sigmaN_%s_resc_%s' % (X, e)] = 1e-45
        h = types.SimpleNamespace(maddm_card={'xlzd_limits': 'off'}, last_results=res)
        for name in ('direct_detection_table', 'xlzd_exposure', 'dd_experiments'):
            setattr(h, name, types.MethodType(s[name], h))
        t = h.direct_detection_table()
        current = ['LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026']
        self.assertEqual([v['exp'] for v in t['verdicts']], current)
        self.assertEqual(t['verdicts'][0]['R'], 0.4)
        self.assertIn('SI limit', t['verdicts'][0]['label'])
        self.assertEqual(t['verdicts'][2]['label'], 'XENONnT (2025) (Xe, SD_n limit)')
        self.assertEqual((t['verdicts'][3]['label'], t['verdicts'][3]['R']), ('XENONnT (2026) (Xe)', -1.))
        self.assertFalse(any(v['projection'] for v in t['verdicts']))
        self.assertEqual([r['n'] for r in t['rows']], ['SigmaN_SI_p', 'SigmaN_SI_n', 'SigmaN_SD_p', 'SigmaN_SD_n'])
        self.assertEqual(t['rows'][1]['sig'], 0.)
        self.assertEqual(set(t['rows'][0]['lims']), set(current))
        h.maddm_card['xlzd_limits'] = '200ty'
        t = h.direct_detection_table()
        self.assertEqual([v['exp'] for v in t['verdicts']], current + ['XLZD'])
        self.assertTrue(t['verdicts'][-1]['projection'])
        self.assertEqual(set(t['rows'][3]['lims']), set(current + ['XLZD']))

    def test_multinest_direct_nucleon_single_term_from_the_strongest_experiment(self):
        """half_gauss: one term -0.5 (log10 R_max/width)^2 with R_max = max(R_LZ, R_PICO, R_XENONnT_2025,
        R_XENONnT_2026) (never XLZD), added once
        whatever the number of half_gauss DM-nucleon observables, width = smallest enabled; gaussian unchanged"""
        import ast
        import types
        from test_sigmav_channel_limits import ENV
        tree = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        scope = dict(ENV)
        for node in tree.body:
            if isinstance(node, ast.FunctionDef) and node.name == 'secure_float_f77' or \
                    isinstance(node, ast.ClassDef) and node.name == 'Multinest':
                exec(compile(ast.Module(body=[node], type_ignores=[]), 'maddm_run_interface.py', 'exec'), scope)
        mn = object.__new__(scope['Multinest'])
        mn.options = {'loglikelihood': {'directSI': 'half_gauss', 'directSD_p': 'half_gauss', 'directSD_n': ''},
                      'half_gauss_width': {'spinSI': 0.01, 'spinSD_p': 0.01, 'spinSD_n': 0.01, 'directSI': 0.5,
                                           'directSD_p': 0.2}}
        mn.maddm_run = types.SimpleNamespace(limits=types.SimpleNamespace(
            _sigma_SI=2e-47, _sigma_SI_width=1e-47, _sigma_SDp=-1, _sigma_SDp_width=-1, _sigma_SDn=-1,
            _sigma_SDn_width=-1))
        res = {'R_DD_LZ': 10., 'R_DD_PICO': 100., 'R_DD_XLZD': 1e6, 'R_DD_meas_SI': 5.}
        self.assertEqual(scope['Multinest'].DIRECT_NUCLEON_LIKELIHOODS,
                         {'directSI': ('SI', 'spinSI'), 'directSD_p': ('SD_p', 'spinSD_p'),
                          'directSD_n': ('SD_n', 'spinSD_n')})
        # R_max = 100 (PICO), width 0.2 (smallest of directSI 0.5 and directSD_p 0.2; directSD_n disabled)
        self.assertAlmostEqual(mn.direct_nucleon_half_gauss(res), -0.5*(2/0.2)**2)
        self.assertEqual(mn.direct_nucleon_half_gauss(dict(res, R_DD_LZ=0.5, R_DD_PICO=-1)), 0.)
        self.assertEqual(mn.direct_nucleon_half_gauss(dict(res, R_DD_LZ=-1, R_DD_PICO=-1)), 0.)
        self.assertAlmostEqual(mn.direct_nucleon_half_gauss(dict(res, R_DD_PICO=-1)), -0.5*(1/0.2)**2)
        # a model excluded only by XENONnT (2025) or (2026): R_max is theirs
        self.assertEqual(scope['Multinest'].DIRECT_NUCLEON_EXPERIMENTS, ('LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026'))
        light = dict(res, R_DD_LZ=-1, R_DD_PICO=0.01, R_DD_XENONnT_2025=1e3, R_DD_XENONnT_2026=10.)
        self.assertAlmostEqual(mn.direct_nucleon_half_gauss(light), -0.5*(3/0.2)**2)
        self.assertAlmostEqual(mn.direct_nucleon_half_gauss(dict(light, R_DD_XENONnT_2025=-1)), -0.5*(1/0.2)**2)
        self.assertEqual(mn.direct_nucleon_half_gauss(dict(light, R_DD_XENONnT_2025=0.9, R_DD_XENONnT_2026=0.5)), 0.)
        # legacy width keys only
        mn.options['half_gauss_width'] = {'spinSI': 0.01, 'spinSD_p': 0.05, 'spinSD_n': 0.01}
        mn.options['loglikelihood'] = {'directSD_p': 'half_gauss'}
        self.assertAlmostEqual(mn.direct_nucleon_half_gauss(res), -0.5*(2/0.05)**2)
        # gaussian on R_DD_meas = N_model / N_ref(sigma_meas): -0.5 ((R - 1)/(width/value))^2, as the old
        # -0.5 ((sigma_eq - value)/width)^2 with sigma_eq = R value = 1e-46
        self.assertAlmostEqual(mn.direct_nucleon_loglike('directSI', 'gaussian', res), -0.5*(8e-47/1e-47)**2)
        self.assertEqual(mn.direct_nucleon_loglike('directSI', 'gaussian', dict(res, R_DD_meas_SI=-1.)), 0.)
        self.assertEqual(mn.direct_nucleon_loglike('directSD_n', 'gaussian', res), 0.)   # directSD_n unset
        self.assertEqual(mn.direct_nucleon_loglike('directSD_n', 'user', res), 0.)
        # DM-electron: R_e = sigma_e / strongest limit (rescaled XENONnT / DAMIC-M / DS50, XENON10, XENON1T)
        mn.options['half_gauss_width'] = {'directE': 0.5}
        res_e = {'sigma_e': 1e-38, 'lim_sigma_e_XENONnT_2026': 1e-42, 'lim_sigma_e_XENONnT_2026_rescaled': -1,
                 'lim_sigma_e_DAMICM_rescaled': 1e-36, 'lim_sigma_e_DS50': 1e-42, 'lim_sigma_e_DS50_rescaled': 1e-39,
                 'lim_sigma_e_XENON10': -1}
        # published XENONnT (2026) and DarkSide-50 (1e-42) never enter: R_e = 1e-38/1e-39 = 10
        self.assertAlmostEqual(mn.direct_electron_loglike('half_gauss', res_e), -0.5*(1/0.5)**2)
        self.assertEqual(mn.direct_electron_loglike('half_gauss', dict(res_e, lim_sigma_e_DS50_rescaled=1e-37)), 0.)
        # -2: no sensitivity in the halo of the card
        self.assertEqual(mn.direct_electron_loglike('half_gauss', dict(res_e, lim_sigma_e_DS50_rescaled=-2)), 0.)
        self.assertEqual(mn.direct_electron_loglike('half_gauss', dict(res_e, sigma_e=-1)), 0.)
        self.assertEqual(mn.direct_electron_loglike('user', res_e), 0.)

    def test_run_folder_dd_limits_plot(self):
        import json, types
        import run_products
        with tempfile.TemporaryDirectory() as folder:
            root = self.fog_root(folder)
            scope = self.run_scope('write_dd_limits', 'xlzd_exposure', 'dd_experiments', 'dd_rescaled_limits',
                                   json=json, direct_references=types.SimpleNamespace(
                                       fog_tables=lambda rho: refs.fog_tables(rho, root=root),
                                       evaluate=lambda m, rhoDM: refs.evaluate(m, rhoDM=rhoDM, root=root),
                                       FOG_SOURCE=refs.FOG_SOURCE))
            def point(self, m):
                # constant counts: R_LZ = 2/(1e47 lim_SI) on the SI limit, R_PICO = 1/(1e41 lim_PICO); sigma_X fixed
                return ({'LZ': {'model': 2., 'ref_per_sigma': {'SI': 1e47, 'SD_n': 2e41, 'SD_p': 2e40},
                                'limits': ('SI', 'SD_n', 'SD_p')},
                         'PICO': {'model': 1., 'ref_per_sigma': {'SD_p': 1e41}, 'limits': ('SD_p',)},
                         'XENONnT_2025': {'model': 2., 'ref_per_sigma': {'SI': 1e45, 'SD_n': 1e40},
                                          'limits': ('SI', 'SD_n')},
                         'XENONnT_2026': {'model': 2., 'ref_per_sigma': {'SI': 1e45, 'SD_n': 1e40},
                                          'limits': ('SI', 'SD_n')},
                         'fog': {'model': 3., 'ref_per_sigma': {'SI': 1e48, 'SD_n': 1e42, 'SD_p': 1e41}}},
                        {'SI_p': 1e-47, 'SI_n': 1.1e-47, 'SD_p': 1e-42, 'SD_n': 0.})
            h = types.SimpleNamespace(maddm_card={'rhoDM': .6, 'xlzd_limits': '1000ty'},
                                      proc_characteristics={'dm_candidate': [1000022]},
                                      param_card=types.SimpleNamespace(get_value=lambda *a: 50.),
                                      last_results={'xsi': .5, 'sigmaN_SI_p': 1e-47, 'sigmaN_SI_n': 1.1e-47,
                                                    'sigmaN_SD_p': 1e-42, 'sigmaN_SD_n': -1.},
                                      limits=scope['ExpConstraints']())
            h.limits.load_constraints()
            h.dd_rescaling_point = types.MethodType(point, h)
            for name in ('write_dd_limits', 'xlzd_exposure', 'dd_experiments', 'dd_rescaled_limits'):
                setattr(h, name, types.MethodType(scope[name], h))
            out = Path(folder)/'run_01'; out.mkdir()
            h.write_dd_limits(str(out))
            text = (out/'DD_limits.json').read_text()
            data = json.loads(text)
            self.assertEqual(set(data), {'mDM', 'rhoDM', 'xsi', 'xlzd_limits', 'predictions', 'limits', 'fog',
                                         'rescaled_limits', 'rescaled_fog', 'notes'})
            self.assertNotIn('curve', text); self.assertNotIn('equivalent', text)
            self.assertEqual(data['rhoDM'], .6)
            labels = {(c['kind'], c['nucleons'], c['label']) for c in data['limits']}
            self.assertIn(('SI', 'pn', 'LZ (2024)'), labels)
            fog = next(c for c in data['fog'] if c['kind'] == 'SI')
            np.testing.assert_allclose(fog['sigma'], [.5e-40, .5e-44])
            resc = {c['experiment']: c for c in data['rescaled_limits']}
            self.assertEqual(set(resc), {'LZ', 'PICO', 'XENONnT_2025', 'XENONnT_2026', 'XLZD'})
            # XENONnT: published limits only inside their tables (no extrapolation), null rescaled limits outside
            labels_x = {(c['kind'], c['nucleons'], c['label']): c for c in data['limits'] if 'XENONnT' in c['label']}
            self.assertEqual(set(labels_x), {('SI', 'pn', 'XENONnT (2025)'), ('SD', 'n', 'XENONnT (2025)'),
                                             ('SI', 'pn', 'XENONnT (2026)'), ('SD', 'n', 'XENONnT (2026)')})
            self.assertEqual(labels_x[('SI', 'pn', 'XENONnT (2026)')]['mass'][-1], 8.)
            self.assertEqual(labels_x[('SD', 'n', 'XENONnT (2025)')]['table_max'], 12.)
            x26 = resc['XENONnT_2026']
            self.assertTrue(all(v is None for m, v in zip(x26['mass'], x26['sigma']['SI_p']) if m > 8.))
            self.assertTrue(any(v is not None for v in x26['sigma']['SI_p']))
            self.assertIn('XENONnT (2025) and (2026), which have no limit outside', ' '.join(data['notes']))
            lz = resc['LZ']
            self.assertLessEqual(len(lz['mass']), 25)
            self.assertAlmostEqual(lz['mass'][-1], 500.)
            # LZ: sigma_X / R with R = N_model / (lim_SI N_ref/sigma) at each mass; the zero cross section is null
            lim_si = [h.limits.SI_max(m) for m in lz['mass']]
            self.assertEqual([v is None for v in lz['sigma']['SI_n']], [l <= 0 for l in lim_si])
            np.testing.assert_allclose([v for v in lz['sigma']['SI_n'] if v is not None],
                                       [1.1e-47*l*1e47/2. for l in lim_si if l > 0], rtol=1e-10)
            self.assertTrue(all(v is None for v in lz['sigma']['SD_n']))
            self.assertEqual(lz['limit'][-1], 'SI')
            # the fog: sigma_X / R_fog_Xe, R_fog_Xe = N_model^fog / (fog_SI N_ref^fog/sigma) on the limit of R_LZ
            f = data['rescaled_fog'][0]
            i = int(np.argmin(np.abs(np.array(f['mass']) - 10.)))
            fog_si = refs.evaluate(f['mass'][i], rhoDM=.6, root=root)['SigmaN_fog_SI']
            self.assertAlmostEqual(f['sigma']['SI_p'][i] / (1e-47 * fog_si * 1e48 / 3.), 1., places=8)
            # the four model points against the rescaled limits, also without the published limits
            from plotting import signal_plots
            self.assertTrue(signal_plots.dd_limits_plot(dict(data, limits=[]), str(out/'only_rescaled.pdf')))
            self.assertEqual(signal_plots.dd_rescaled_series(data, 'SI_n')[0]['label'], 'LZ 2024')
            self.assertFalse(hasattr(signal_plots, 'dd_limits_plot_published'))
            run_products.write_run_products(out, recoil=True)
            self.assertTrue((out/'DD_limits.pdf').is_file())
            self.assertIn('DD_limits.pdf', (out/'README.md').read_text())
            # an old DD_limits.json (curves, rescaled_curves): no plot, no file
            old = dict(mDM=50., rhoDM=.3, predictions={}, curves=data['limits'], rescaled_curves=[])
            self.assertFalse(signal_plots.dd_limits_plot(old, str(out/'old.pdf')))
            self.assertFalse((out/'old.pdf').exists())

    def test_set_dd_limits_keeps_values_and_rejects_files(self):
        """set dd_si_limits / dd_sd_limits: <value> <width> of the gaussian likelihood; a limit file was removed"""
        import ast, logging, re, types
        tree = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        sel = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'MadDMSelector')
        nodes = [next(n for n in sel.body if isinstance(n, ast.FunctionDef) and n.name == 'do_set'),
                 next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'secure_float_f77')]
        log = logging.getLogger('dd_set_test')
        scope = dict(logger=log, re=re, logging=logging, MadDMSelector=object)
        exec(compile(ast.Module(body=nodes, type_ignores=[]), 'maddm_run_interface.py', 'exec'), scope)
        limits = types.SimpleNamespace(_sigma_SI=-1, _sigma_SI_width=-1, _sigma_SDp=-1, _sigma_SDp_width=-1,
                                       _sigma_SDn=-1, _sigma_SDn_width=-1, _dd_limit_file={'si': 'lz'})
        h = types.SimpleNamespace(split_arg=str.split, maddm_set=[], conflict=[], switch={}, limits=limits)
        with self.assertLogs(log, 'ERROR') as logs:
            scope['do_set'](h, 'dd_si_limits my_limit.dat')
            scope['do_set'](h, 'dd_sd_limits p my_limit.dat')
        self.assertEqual(sum('was removed' in m for m in logs.output), 2)
        self.assertEqual(limits._dd_limit_file, {'si': 'lz'})
        scope['do_set'](h, 'dd_si_limits 1e-46 2e-47')
        scope['do_set'](h, 'dd_sd_limits n 1e-40 1e-41')
        self.assertEqual((limits._sigma_SI, limits._sigma_SI_width, limits._sigma_SDn), (1e-46, 2e-47, 1e-40))
        self.assertEqual(limits._sigma_SDp, -1)

    def test_first_use_download_is_atomic_and_cached(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)/'plugin'; root.mkdir()
            archive = Path(folder)/'upstream.tar.gz'
            prefix = 'NeutrinoFog-'+data_install.NEUTRINO_FOG_REVISION
            with tarfile.open(archive, 'w:gz') as tar:
                for name in ('data/floors/Xe_SI.txt','data/floors/Xe_SDp.txt','data/floors/Xe_SDn.txt','LICENSE'):
                    raw = b'1 1e-40\n100 1e-44\n' if name.endswith('txt') else b'MIT'
                    member = tarfile.TarInfo(prefix+'/'+name); member.size=len(raw)
                    tar.addfile(member, io.BytesIO(raw))
            with patch.object(data_install, 'verified_archive', return_value=archive) as download:
                destination=data_install.install_neutrino_fog(root)
                data_install.install_neutrino_fog(root)
                self.assertEqual(download.call_count,1)
                self.assertTrue((destination/'LICENSE').is_file())
                self.assertAlmostEqual(refs.evaluate(10., root=root)['SigmaN_fog_SI']/1e-42,1.)
                self.assertFalse(list(root.glob('.neutrino-fog-*')))

    @staticmethod
    def electron_fog_root(folder):
        root = Path(folder)
        tables = root/refs.E_FOG_DIR/'HeavyMediator'; tables.mkdir(parents=True)
        for target in refs.E_FOG_TARGETS:
            # DM mass in MeV, sigma_e in cm^2 (upstream format, with its comment header)
            (tables/('nufog_n2_%s.txt' % target)).write_text('# #See https://arxiv.org/pdf/2312.04303\n1 1e-40\n100 1e-44\n')
        return root

    def test_electron_fog_mass_in_MeV_and_rhoDM(self):
        """evaluate_electron gives only the fog values (the ratios R_fog_e are N_model / N_ref(sigma_fog), computed by
        MADDMRunCmd)"""
        with tempfile.TemporaryDirectory() as folder:
            root = self.electron_fog_root(folder)
            native = refs.evaluate_electron(.01, rhoDM=.3, root=root)  # 10 MeV
            double = refs.evaluate_electron(.01, rhoDM=.6, root=root)
            for key in refs.E_FOG_KEYS:
                self.assertAlmostEqual(native[key]/1e-42, 1.)
                self.assertAlmostEqual(double[key]/native[key], .5)
            self.assertFalse([k for k in native if k.startswith('R_fog')])
            self.assertEqual(native[refs.E_FOG_WARNINGS], [])
            # outside the tables (no extrapolation)
            outside = refs.evaluate_electron(1., root=root)
            self.assertTrue(all(outside[k] == -1. for k in refs.E_FOG_KEYS))
            self.assertEqual(len(outside[refs.E_FOG_WARNINGS]), len(refs.E_FOG_TARGETS))
            mass, sigma = refs.electron_fog_tables(.6, root=root)['Sigma_e_fog_Si']
            np.testing.assert_allclose(mass, [1e-3, .1]); np.testing.assert_allclose(sigma, [.5e-40, .5e-44])
        with tempfile.TemporaryDirectory() as folder:
            missing = refs.evaluate_electron(.01, root=folder)
            self.assertTrue(all(missing[k] == -1. for k in refs.E_FOG_KEYS))
            self.assertIn('install neutrino_fog', missing[refs.E_FOG_WARNINGS][0])

    def test_electron_fog_download_is_verified_atomic_and_cached(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)/'plugin'; root.mkdir()
            def fake(cache, url, sha256):
                cache.mkdir(parents=True, exist_ok=True)
                name = url.rsplit('/', 1)[-1]
                self.assertEqual(sha256, data_install.ELECTRON_FOG_FILES[name])
                self.assertIn(data_install.ELECTRON_FOG_REVISION, url)
                path = cache/name; path.write_text('1 1e-40\n100 1e-44\n')
                return path
            with patch.object(data_install, 'verified_archive', side_effect=fake) as download:
                destination = data_install.install_neutrino_fog_electron(root)
                data_install.install_neutrino_fog_electron(root)
                self.assertEqual(download.call_count, len(data_install.ELECTRON_FOG_FILES))
            self.assertIn('2312.04303', (destination/'SOURCE.txt').read_text())
            self.assertAlmostEqual(refs.evaluate_electron(.01, root=root)['Sigma_e_fog_Xe']/1e-42, 1.)
            self.assertFalse(list(root.glob('.neutrino-fog-electron-*')))
            # a failed download publishes nothing
            other = Path(folder)/'other'; other.mkdir()
            with patch.object(data_install, 'verified_archive', side_effect=data_install.DataInstallError('SHA-256')):
                with self.assertRaises(data_install.DataInstallError):
                    data_install.install_neutrino_fog_electron(other)
            self.assertFalse((other/refs.E_FOG_DIR).exists())

    def test_electron_fog_is_downloaded_by_generate_and_evaluated_only_for_electron_recoil(self):
        import ast
        run = ast.parse((refs.ROOT/'maddm_run_interface.py').read_text())
        calls = lambda tree, name: [n for n in ast.walk(tree) if isinstance(n, ast.Call)
                                    and isinstance(n.func, ast.Attribute) and n.func.attr == name]
        self.assertEqual(calls(run, 'install_neutrino_fog_electron'), [])
        evaluate = calls(run, 'evaluate_electron')
        self.assertEqual(len(evaluate), 1)
        blocks = [n for n in ast.walk(run) if isinstance(n, ast.If) and evaluate[0] in ast.walk(n)]
        self.assertEqual(ast.unparse(blocks[-1].test), 'electron_recoil')
        interface = ast.parse((refs.ROOT/'maddm_interface.py').read_text())
        generate = next(n for n in ast.walk(interface) if isinstance(n, ast.FunctionDef) and n.name == 'generate_direct')
        self.assertTrue(calls(generate, 'install_neutrino_fog_electron'))
        install = next(n for n in ast.walk(interface) if isinstance(n, ast.FunctionDef) and n.name == 'do_install')
        self.assertTrue(calls(install, 'install_neutrino_fog_electron'))
        launch = next(n for n in ast.walk(interface) if isinstance(n, ast.FunctionDef) and n.name == 'do_launch')
        self.assertEqual(calls(launch, 'install_neutrino_fog_electron'), [])

    def test_missing_mediator_contribution_preserves_gce_signal_rate(self):
        engine=gce_interface.GCEFit()
        known=[record([5,-5],3e-26)]
        complete=engine.evaluate(50.,known,1000022,4,{})
        partial=engine.evaluate(50.,known+[record([9000001,9000001],9e-26)],1000022,4,{})
        for key in ('sigmav_best_cm3s','chi2','model_sigmav_cm3s'):
            self.assertEqual(partial[key],complete[key])
        self.assertAlmostEqual(partial['omitted_fraction'],.75)
        self.assertTrue(partial['warnings'])
        output={};pbar_interface.record_omissions(output,'GCE',partial)
        self.assertAlmostEqual(output['GCE_omitted_sigmav']/1e-26,9.)
        self.assertIn('unknown source spectra', output['ID_incomplete_warnings']['GCE'][0])

    def test_new_references_are_plotted_but_not_in_current_exclusion_envelope(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            cols={'run':np.array(['a','b','c']),'mass#1':np.array([10.,50.,100.]),
                  'sigmaN_SI_p':np.full(3,1e-45),'R_DD_LZ':np.full(3,10.),
                  'R_DD_XLZD':np.full(3,1e4),'R_fog_Xe':np.full(3,1e5)}
            result=SUMMARY.generate(cols,root,'reference')
            for key in ('lim_sigmaN_SI_p_resc_fog','lim_sigmaN_SI_p_resc_XLZD','lim_sigmaN_SI_p_resc_LZ'):
                self.assertIn(key,result['plots']['dd_comparison']['columns'])
            path=root/'scan.txt';scan_file(path,cols)
            curves,meta=COUPLING.generate(path,coupling=.1)
            self.assertIn('R_fog_Xe',curves); self.assertIn('XLZD',curves)
            self.assertEqual(meta['envelope_inputs'],['LZ'])
            np.testing.assert_allclose(curves['upper_envelope'],.1*(.1**.25))


class PartialTemplateTests(unittest.TestCase):
    def test_antiproton_antideuteron_and_earth_templates_keep_known_amplitude(self):
        from types import SimpleNamespace
        from indirect import cr_config, dbar_interface, cr_earth
        from indirect.pbar.core import CHANNELS, FluxTable
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder); table=root/'synthetic.dat'
            energy=np.geomspace(.001,1e5,100)
            # Controlled template fixture, not a physical transport prediction.
            rows=[[mass,np.log10(e),*([1e-5*np.exp(-e/100.)]*len(CHANNELS))]
                  for mass in (10.,100.,1000.) for e in energy]
            np.savetxt(table, rows, header='mDM log10K '+' '.join(CHANNELS))
            secondary=root/'secondary.dat'
            np.savetxt(secondary,np.column_stack((energy,1e-7/(1+energy)**2)))
            known=[record([5,-5],3e-26)]; extra=known+[record([9999,9999],9e-26)]
            a=pbar_interface.channel_mixture(known,1000022,4)
            b=pbar_interface.channel_mixture(extra,1000022,4)
            with patch.object(cr_config,'table_path',return_value=table), \
                 patch.object(cr_config,'secondary_path',return_value=secondary):
                d=dbar_interface.AntideuteronEvents()
                x=d.evaluate(100.,known,1000022,4,1.,{})
                y=d.evaluate(100.,extra,1000022,4,1.,{})
                self.assertEqual(x['cases'],y['cases'])
                self.assertTrue(y['warnings'])
                for species in ('pbar','dbar'):
                    earth=cr_earth.EarthFluxes()
                    x=earth.evaluate(species,100.,a,4,1.,{})
                    y=earth.evaluate(species,100.,b,4,1.,{})
                    np.testing.assert_array_equal(x['_columns'],y['_columns'])
                    self.assertEqual(y['prediction_scope'],'supported_channels_only')
            class Likelihood:
                secondary_path=secondary
                config=SimpleNamespace(delta_chi2=2.71)
                def upper_limit(self, template):
                    return dict(status='ok',sigmav95_cm3s=1e-25,
                                best_fit=dict(chi2=0.,sigmav_cm3s=0.),warnings=[])
                def profile(self,template,rate):
                    value=(rate/1e-26)**2
                    return SimpleNamespace(chi2=value,to_dict=lambda:dict(chi2=value))
            engine=pbar_interface.AntiprotonLimits();engine.table=FluxTable(table)
            with patch.object(engine,'configure',return_value=(Likelihood(),('fixture',))):
                x=engine.evaluate(100.,known,1000022,4,1.,{})
                y=engine.evaluate(100.,extra,1000022,4,1.,{})
                self.assertEqual(x['model_points'],y['model_points'])
                self.assertEqual(y['total_sigmav_cm3s'],3e-26)
                self.assertTrue(y['warnings'][0].startswith('Incomplete indirect'))

    def test_prompt_source_and_dwarf_likelihood_use_supported_rate(self):
        import ast,types
        from test_sigmav_channel_limits import RUN, ENV
        import auxiliary
        scope=dict(ENV,HAS_SCIPY=True,aux=auxiliary)
        names=('read_tabulatedspectra','cont_spectra_available_channels','calculate_fermi_limits',
               'dNdE_dPhidE','dNdlog10x_int','Phi')
        for node in RUN.body:
            if isinstance(node,ast.FunctionDef) and node.name in names:
                exec(compile(ast.Module(body=[node],type_ignores=[]),'<actual run methods>','exec'),scope)
        h=types.SimpleNamespace()
        for name in names:
            setattr(h,name,types.MethodType(scope[name],h))
        h.maddm_card={'indirect_flux_source_method':'cosmixs','sigmav_method':'reshuffling',
                      'vave_indirect_cont':2e-5,'fermi_fast_dwarfs':'all'}
        h.mode={'indirect':'flux_source'};h.vave_indirect_cont_range=(3e-6,1.5e-4)
        h.options={'pppc4dmid_path':'fixture'};h.proc_characteristics={'dm_candidate':[1000022]}
        h.param_card=types.SimpleNamespace(get_value=lambda *a:100.)
        h.is_spectral_finalstate=lambda p:False;h.norm_Majorana_Dirac=lambda:4
        h.str_processes={'known':types.SimpleNamespace(final_states=['5','-5']),
                         'dark':types.SimpleNamespace(final_states=['9999','9999'])}
        h.last_results={'taacsID#known':3e-26,'taacsID#dark':9e-26,'taacsID':12e-26,'xsi':1.}
        spectra={'x':[],'gammas':[]}
        h.Spectra=types.SimpleNamespace(spectra=spectra,spectra_id={'gx':'gammas'},
            map_allowed_final_state_PPPC={'5.-5':'bb'},initialize_spectra=lambda:spectra.update(x=[],gammas=[]),
            check_mass=lambda m:True,load_tabulated_sourcespectra=lambda *a,**k:{'x':[.1,.3,.5]},
            interpolate_spectra=lambda *a,**k:np.array([1.,2.,3.]))
        self.assertTrue(h.read_tabulatedspectra())
        np.testing.assert_array_equal(spectra['gammas'],[1.,2.,3.])
        self.assertEqual(h.last_results['tot_SM_xsec'],3e-26)
        self.assertAlmostEqual(h.last_results['Fermi_omitted_fraction'],.75)
        evaluated=[]
        def limit(*args,**kw):
            if 'sigmav_th' in kw:
                evaluated.append(kw['sigmav_th']);return .5,1.
            return 1e-25
        h.Fermi=types.SimpleNamespace(Fermi_sigmav_lim=limit,last_limit={'n_dwarfs':1})
        with tempfile.TemporaryDirectory() as folder:
            h.dir_path=folder;h.run_name='point';(Path(folder)/'output/point').mkdir(parents=True)
            h.calculate_fermi_limits(100.)
        self.assertEqual(evaluated,[3e-26])
        self.assertEqual(h.last_results['Fermi_model_sigmav'],3e-26)

        h.maddm_card.update(halo_profile='NFW', jfactors={'NFW':1.}, npts_for_flux=50)
        h.Spectra.flux_source={'e':100.*np.asarray(spectra['x']), 'gammas':{}}
        h.Spectra.flux_earth={'gammas':{}}
        h.dNdE_dPhidE('gammas')
        differential=h.Spectra.flux_earth['gammas']['dPhidE'].copy()
        integrated=h.Phi('gammas')
        # Removing the unmodeled contribution from the full total must not
        # change either flux: the original supported rate was already used.
        h.last_results['taacsID']=3e-26
        h.dNdE_dPhidE('gammas')
        np.testing.assert_array_equal(differential,h.Spectra.flux_earth['gammas']['dPhidE'])
        self.assertEqual(integrated,h.Phi('gammas'))


class DirectReportTests(unittest.TestCase):
    """Direct detection on screen and in MadDM_results.txt: Model (Thermal) = xsi * Model (All DM) columns only for
    0 < xsi < 1, verdicts next to each value, neutrino fog of both kinds with their ratios per column."""
    NAMES = ('direct_detection_table', 'dd_verdict', 'dd_limit_text', 'dd_fog_screen', 'dd_fog_file',
             '_log_recoil_files', 'xlzd_exposure', 'dd_experiments', 'dd_screen_verdicts', 'dd_screen_name',
             'dd_mass_range')

    def harness(self, directory, xsi):
        import ast
        from test_sigmav_channel_limits import ENV, Harness, RUN, SOURCE, TREE
        for node in TREE.body:
            if isinstance(node, ast.Assign) and any(getattr(t, 'id', '').startswith(('DD_EXPERIMENTS', 'DD_MODEL_KEYS', 'DD_SCREEN', '__dme_', 'DME_'))
                                                    for t in node.targets):
                exec(compile(ast.Module(body=[node], type_ignores=[]), str(SOURCE), 'exec'), ENV)
        for node in RUN.body:
            if isinstance(node, ast.FunctionDef) and node.name in self.NAMES:
                exec(compile(ast.Module(body=[node], type_ignores=[]), str(SOURCE), 'exec'), ENV)
        H = type('DirectHarness', (Harness,), {n: ENV[n] for n in self.NAMES})
        H.DD_MEDIATOR_FLAG = {'nucleon': 'dd_light_mediator_warning', 'electron': 'dd_e_light_mediator_warning'}
        h = H(directory)
        h.mode.update(indirect=False, direct_nucleon=True, direct_electron=True)
        h.maddm_card.update(xlzd_limits='off', direct_electron_dm_mass_max=1., direct_electron_mode='always')
        res = h.last_results
        res.update(xsi=xsi, sigmaN_SI_p=5.13e-41, sigmaN_SI_n=5.14e-41, sigmaN_SD_p=0., sigmaN_SD_n=0.,
                   R_DD_LZ=7.82e5, DD_LZ_limit='SI', R_DD_PICO=600., DD_PICO_limit='SD_p', DD_LZ_SI_fraction=1.,
                   R_fog_Xe=1.17e7, SigmaN_fog_SI=4.33e-48, SigmaN_fog_SD_p=1.95e-40, SigmaN_fog_SD_n=1.06e-42,
                   DD_reference_warnings=[], dd_light_mediator_warning=0, dd_e_light_mediator_warning=0,
                   sigma_e=2.02e-48, lim_sigma_e_XENONnT_2026=1.54e-41, lim_sigma_e_XENONnT_2026_rescaled=3.01e-41,
                   lim_sigma_e_DAMICM=1.59e-37, lim_sigma_e_DAMICM_rescaled=2.02e-37, lim_sigma_e_DS50=-1,
                   lim_sigma_e_DS50_rescaled=-2, lim_sigma_e_XENON10=4.73e-38, lim_sigma_e_XENON1T=3.04e-40,
                   pvalue_Xenon10=.5, pvalue_Xenon10_thermal=.8, pvalue_Xenon1T=.4, pvalue_Xenon1T_thermal=.7,
                   Xenon10_signal=[1.], Sigma_e_fog_Xe=1.2e-44, Sigma_e_fog_Si=3.4e-45, Sigma_e_fog_Ar=-1.,
                   R_fog_e_Xe=2.02e-48/1.2e-44, R_fog_e_Si=2.02e-48/3.4e-45, R_fog_e_Ar=-1.,
                   DMe_reference_warnings=['DM mass outside the Sigma_e_fog_Ar table; no extrapolation.'])
        for X in ('SI_p', 'SI_n', 'SD_p', 'SD_n'):
            for e, lim in (('LZ', 6.56e-47), ('PICO', 8.55e-44)):
                res['lim_sigmaN_%s_resc_%s' % (X, e)] = lim if X.startswith('SI') else -2.
        return h

    def outputs(self, xsi):
        with tempfile.TemporaryDirectory() as directory:
            h = self.harness(directory, xsi)
            (Path(directory)/'output'/'run_01').mkdir(parents=True, exist_ok=True)
            with self.assertLogs('sigmav_test', level='INFO') as logs:
                h.print_results()
            h.save_summary_single(direct=True, direct_electron=True)
            text = (Path(directory)/'output'/'run_01'/'MadDM_results.txt').read_text()
        self.warnings = [r.getMessage() for r in logs.records if r.levelname == 'WARNING']
        return [r.getMessage() for r in logs.records], text

    def test_thermal_columns(self):
        import re
        strip = lambda line: re.sub('\033\\[[0-9;]*m', '', line)
        screen, text = self.outputs(.31)
        joined = '\n'.join(screen)
        self.assertIn('Thermal = xsi * All DM, with xsi = Omega/Omega_Planck = 3.10e-01.', joined)
        r_head = next(l for l in screen if l.startswith('R_DD = expected signal'))
        self.assertTrue(r_head.endswith('LZ 2024      PICO-60'))
        r_rows = [l for l in screen if l.startswith('  Model (')]
        self.assertEqual([r.split()[-2:] for r in r_rows[:2]], [['2.42e+05', '1.86e+02'], ['7.82e+05', '6.00e+02']])
        self.assertIn('    - a model is excluded if R_DD > 1 for at least one experiment', screen)
        header = next(l for l in screen if l.startswith('Cross section [cm^2]') and 'LZ 2024 ul' in l)
        row = next(l for l in screen if l.lstrip().startswith('SigmaN_SI_p'))
        self.assertEqual(row.split(), ['SigmaN_SI_p', '1.59e-41', 'EXCLUDED', '5.13e-41', 'EXCLUDED', '6.56e-47',
                                       '8.55e-44'])
        self.assertEqual(len(header), len(row))  # right-aligned limits under their headers
        self.assertEqual(next(l for l in screen if l.lstrip().startswith('SigmaN_SD_p')).split(),
                         ['SigmaN_SD_p', '0.00e+00', '0.00e+00', 'n/a', 'n/a'])  # no verdict for a zero cross section
        row = next(l for l in screen if l.lstrip().startswith('R_fog_Xe'))
        self.assertEqual(strip(row).split(), ['R_fog_Xe', '3.63e+06', 'WITHIN', 'REACH', '1.17e+07', 'WITHIN', 'REACH'])
        fog_head = next(l for l in screen if l.startswith('  Exp. signal / signal at Sigma_fog'))
        self.assertEqual(fog_head.index('Model (All DM)'), row.index('1.17e+07'))  # values under their columns
        self.assertIn('    SigmaN_fog_SD_p = 1.95e-40', screen)
        header = next(l for l in screen if l.startswith('Cross section [cm^2]') and 'Upper limit' in l)
        rows = [l for l in screen if l.lstrip().startswith('Sigma_e_')]
        self.assertEqual([r.split()[0] for r in rows if '=' not in r],
                         ['Sigma_e_XENONnT_2026', 'Sigma_e_XENONnT_2026', 'Sigma_e_DAMIC-M', 'Sigma_e_DAMIC-M',
                          'Sigma_e_DarkSide-50', 'Sigma_e_DarkSide-50', 'Sigma_e_XENON10', 'Sigma_e_XENON1T'])
        self.assertTrue(all(len(r) == len(header) for r in rows if '=' not in r))
        self.assertEqual(rows[0].split(), ['Sigma_e_XENONnT_2026', '6.26e-49', 'ALLOWED', '2.02e-48', 'ALLOWED',
                                           '1.54e-41'])
        self.assertEqual(rows[4].split()[-5:], ['2.02e-48', 'NO', 'LIMIT', 'no', 'limit'])
        self.assertTrue(rows[5].endswith('no limit'))
        self.assertEqual(strip(next(l for l in screen if l.lstrip().startswith('R_fog_e_Ar'))).split(),
                         ['R_fog_e_Ar', '-1.00e+00', 'UNAVAILABLE', '-1.00e+00', 'UNAVAILABLE'])
        row = next(l for l in screen if l.lstrip().startswith('R_fog_e_Si'))
        self.assertEqual(strip(row).split()[-4:], ['5.94e-04', 'BELOW', 'THE', 'FOG'])
        warn = next(i for i, l in enumerate(screen) if l.startswith('DM mass outside the Sigma_e_fog_Ar'))
        self.assertEqual(screen[warn - 1], '')  # blank line before the warnings
        self.assertIn('  (**) = from the recoil spectrum of the model and the S2-only data', screen)
        self.assertEqual(self.warnings, ['DM mass outside the Sigma_e_fog_Ar table; no extrapolation.'])
        start = next(i for i, l in enumerate(screen) if 'Direct detection (DM-nucleon)' in l)
        self.assertFalse([l for l in screen[start:] if l != l.rstrip()])  # no trailing spaces

        self.assertIn('# Direct Detection - Nuclear Recoil', text)
        self.assertIn('# Thermal = xsi * All DM, with xsi = Omega/Omega_Planck = 3.10e-01.', text)
        self.assertIn('R_DD_LZ                       = [2.42e+05, 7.82e+05] # LZ 2024 (Xe, SI limit)\n', text)
        self.assertNotIn('EXCLUDED', text)
        # MadDM_results.txt: always all the experiments; screen: XENONnT only inside the mass range of its limits
        self.assertIn('# [Model (Thermal), Model (All DM), LZ 2024 ul, PICO-60 ul, XENONnT (2025) ul, XENONnT (2026) ul]',
                      text)
        self.assertIn('R_DD_XENONnT_2025             = [-1.00e+00, -1.00e+00] # XENONnT (2025) (Xe)\n', text)
        self.assertIn('SigmaN_SI_p                   = [1.59e-41, 5.13e-41, 6.56e-47, 8.55e-44, -1.00e+00, -1.00e+00]',
                      text)
        self.assertNotIn('XENONnT 2025 ul', joined)
        self.assertIn('  XENONnT 2025, XENONnT 2026: not shown, no limit at this DM mass (limits at 3 - 12, 3 - 8 GeV; '
                      'see MadDM_results.txt).', screen)
        self.assertIn('SigmaN_SD_p                   = [0.00e+00, 0.00e+00, -2.00e+00, -2.00e+00, -1.00e+00, -1.00e+00]',
                      text)
        self.assertIn('SigmaN_fog_SI                 = 4.33e-48', text)
        self.assertIn('R_fog_Xe                      = [3.63e+06, 1.17e+07]', text)
        self.assertIn('# Light-mediator check:', text)
        self.assertIn('# Direct Detection - Electron Recoil', text)
        self.assertIn('Sigma_e_XENONnT_2026_resc     = [6.26e-49, 2.02e-48, 3.01e-41]  # (*)', text)  # aligned marks
        self.assertIn('Sigma_e_DarkSide-50_resc      = [6.26e-49, 2.02e-48, -2.00e+00] # (*)', text)
        self.assertIn('Xenon10_pvalue                = [8.00e-01, 5.00e-01]', text)
        self.assertIn('Xenon1T_pvalue                = [7.00e-01, 4.00e-01]', text)
        self.assertIn('Sigma_e_fog_Si                = 3.40e-45', text)
        self.assertIn('R_fog_e_Si                    = [1.84e-04, 5.94e-04]', text)
        self.assertIn('# WARNING: DM mass outside the Sigma_e_fog_Ar table; no extrapolation.', text)
        self.assertNotIn('neutrino_fog', text)

    def test_xenonnt_columns_inside_their_mass_range(self):
        """with a XENONnT limit at the DM mass its columns are shown, as wide as their headings and without
        parentheses, the R_DD values under them; the hidden-experiment note lists only the others"""
        with tempfile.TemporaryDirectory() as directory:
            h = self.harness(directory, 1.)
            res = h.last_results
            res.update(R_DD_XENONnT_2025=0.905, DD_XENONnT_2025_limit='SI', R_DD_XENONnT_2026=-1.,
                       lim_sigmaN_SI_p_XENONnT_2025=2.53e-45, lim_sigmaN_SI_n_XENONnT_2025=2.53e-45,
                       lim_sigmaN_SD_n_XENONnT_2025=3.84e-40)
            for X in ('SI_p', 'SI_n', 'SD_p', 'SD_n'):
                res['lim_sigmaN_%s_resc_XENONnT_2025' % X] = 5.67e-41 if X.startswith('SI') else -2.
            with self.assertLogs('sigmav_test', level='INFO') as logs:
                h.print_results()
        screen = [r.getMessage() for r in logs.records]
        header = next(l for l in screen if l.startswith('Cross section [cm^2]') and 'LZ 2024 ul' in l)
        self.assertTrue(header.endswith('LZ 2024 ul   PICO-60 ul  XENONnT 2025 ul'))
        row = next(l for l in screen if l.lstrip().startswith('SigmaN_SI_p'))
        self.assertEqual(row.split()[-3:], ['6.56e-47', '8.55e-44', '5.67e-41'])
        self.assertEqual(len(header), len(row))
        r_head = next(l for l in screen if l.rstrip().endswith('XENONnT 2025') and 'ul' not in l)
        r_row = next(l for l in screen if l.startswith('R_DD = expected signal'))
        self.assertEqual(r_row.split()[-1], '9.05e-01')
        self.assertEqual(len(r_head), len(r_row))
        self.assertIn('  XENONnT 2026: not shown, no limit at this DM mass (limits at 3 - 8 GeV; see MadDM_results.txt).',
                      screen)

    def test_all_dm_has_no_thermal_column(self):
        for xsi in (1., 1.7):
            screen, text = self.outputs(xsi)
            joined = '\n'.join(screen)
            self.assertNotIn('Thermal', joined)
            self.assertEqual(next(l for l in screen if l.lstrip().startswith('SigmaN_SI_n')).split(),
                             ['SigmaN_SI_n', '5.14e-41', 'EXCLUDED', '6.56e-47', '8.55e-44'])
            self.assertEqual([l for l in screen if l.lstrip().startswith('Sigma_e_XENONnT')][0].split(),
                             ['Sigma_e_XENONnT_2026', '2.02e-48', 'ALLOWED', '1.54e-41'])
            self.assertEqual(next(l for l in screen if l.startswith('R_DD = expected signal')).split()[-2:],
                             ['7.82e+05', '6.00e+02'])
            self.assertIn('# Assuming All DM.', text)
            self.assertNotIn('Thermal', text)
            self.assertIn('R_DD_PICO                     = 6.00e+02    # PICO-60 (F, SD_p limit)\n', text)
            self.assertIn('Xenon10_pvalue                = 5.00e-01', text)
            self.assertIn('R_fog_e_Xe                    = 1.68e-04', text)

    def test_verdict_below_all_current_limits_and_never_from_xlzd(self):
        """ALLOWED below the rescaled limits of LZ and PICO-60, EXCLUDED above at least one; the XLZD projection is
        shown but never enters the verdict"""
        with tempfile.TemporaryDirectory() as directory:
            h = self.harness(directory, .5)
            h.maddm_card['xlzd_limits'] = '200ty'
            res = h.last_results
            res.update(sigmaN_SI_p=1e-46, R_DD_XLZD=3., DD_XLZD_limit='SI', lim_sigmaN_SI_p_resc_LZ=1.5e-46,
                       lim_sigmaN_SI_p_resc_PICO=1e-44, lim_sigmaN_SI_p_resc_XLZD=1e-48)
            with self.assertLogs('sigmav_test', level='INFO') as logs:
                h.print_results()
        screen = [r.getMessage() for r in logs.records]
        # thermal 5e-47 and all DM 1e-46 below LZ (1.5e-46) and PICO-60, above XLZD
        self.assertEqual(next(l for l in screen if l.lstrip().startswith('SigmaN_SI_p')).split()[1:5],
                         ['5.00e-47', 'ALLOWED', '1.00e-46', 'ALLOWED'])
        self.assertTrue(any('not used for the verdicts' in l for l in screen))
        # R_DD of XLZD under its ul column (xsi = 0.5), the projection left out of the exclusion rule
        self.assertTrue(next(l for l in screen if l.startswith('R_DD = expected signal'))
                        .endswith('LZ 2024      PICO-60         XLZD'))
        self.assertEqual([l for l in screen if l.startswith('  Model (')][0].split()[-3:],
                         ['3.91e+05', '3.00e+02', '1.50e+00'])
        self.assertIn('    - a model is excluded if R_DD > 1 for at least one experiment (XLZD excluded)', screen)
        res['lim_sigmaN_SI_p_resc_LZ'] = 7e-47  # between the thermal and the all-DM cross section
        with tempfile.TemporaryDirectory() as directory:
            h.dir_path = directory
            with self.assertLogs('sigmav_test', level='INFO') as logs:
                h.print_results()
        row = next(r.getMessage() for r in logs.records if r.getMessage().lstrip().startswith('SigmaN_SI_p'))
        self.assertEqual(row.split()[1:5], ['5.00e-47', 'ALLOWED', '1.00e-46', 'EXCLUDED'])

