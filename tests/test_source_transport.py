"""Regression checks for the Galactic injection solver and flux-mode dispatch."""
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from test_pbar_integration import Harness, record
from flux_test_data import requires_pbar, requires_dbar
from indirect import cr_config, cr_earth, dbar_interface, pbar_interface, source_transport


class GalacticTransportTests(unittest.TestCase):
    def test_benchmarks_and_user_overrides(self):
        for label in cr_config.BENCHMARKS:
            family, setup = label.split('-')
            card = dict(cr_propagation_scheme=family, cr_propagation_set=setup)
            p, secondary = source_transport.load_parameters(
                source_transport.DEFAULT_CARD, cr_config.selection(card))
            self.assertEqual(secondary, family)
            self.assertGreater(p.l, 2.)
            self.assertEqual(p.r_l == 0., family == 'QUAINT')
            self.assertEqual(p.v_a == 0., family == 'SLIM')
        with tempfile.TemporaryDirectory() as directory:
            path = source_transport.ensure_card(directory)
            card = dict(cr_propagation_scheme='USER')
            text = path.read_text().replace('base = QUAINT-MED', 'base = BIG-MED')
            text = text.replace('# L = 5.0', 'L = 5.0').replace('# secondary_scheme = QUAINT', 'secondary_scheme = SLIM')
            path.write_text(text)
            self.assertEqual(source_transport.ensure_card(directory).read_text(), text)
            user, secondary = source_transport.load_parameters(path, cr_config.selection(card))
            self.assertEqual((user.l, user.delta, secondary), (5., .498, 'SLIM'))
            self.assertTrue(cr_config.secondary_path(card, user_scheme=secondary).name.endswith('SLIM_IS.txt'))
            with self.assertRaisesRegex(ValueError, 'flux_earth'):
                cr_config.table_path('pbar', card)

    def test_legacy_card_is_copied_to_active_card(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            legacy = folder/'propagation_card.data'
            original = source_transport.DEFAULT_CARD.read_text()
            custom = original.replace('# L = 5.0', 'L = 5.0')
            legacy.write_text(custom)
            card = source_transport.ensure_card(folder)
            self.assertEqual(card.name, 'propagation_card.dat')
            self.assertEqual(card.read_text(), custom)
            self.assertEqual((folder/'propagation_card_default.dat').read_text(), original)
            card.write_text(original)
            self.assertEqual(source_transport.ensure_card(folder).read_text(), original)

    def test_runtime_transport_scales_and_is_reused_by_analyses(self):
        card = dict(rhoDM=.4)
        x = np.linspace(-4, 0, 100)
        yield_per_logx = np.exp(-((x + 1.)/.6)**2)
        pbar = source_transport.build_template('pbar', 40., x, yield_per_logx, 4, card)
        dbar = source_transport.build_template('dbar', 40., x, yield_per_logx, 4, card)
        dirac = source_transport.build_template('pbar', 40., x, yield_per_logx, 8, dict(rhoDM=.8))
        energy = np.geomspace(.1, 15., 50)
        self.assertFalse(np.allclose(pbar(energy), dbar(energy), rtol=.01, atol=0.))
        np.testing.assert_allclose(dirac(energy), 2.*pbar(energy))
        mixture = {'status': 'ok', 'total_sigmav_cm3s': 3.e-26, 'prediction_scope': 'runtime_continuum_spectrum'}
        rates = [record([5, -5, 21], 3.e-26)]
        with patch.object(cr_config, 'table_path', side_effect=AssertionError('channel table accessed')):
            p_engine = pbar_interface.AntiprotonLimits()
            result = p_engine.evaluate(40., rates, 1000022, 4, 1., card, runtime=(mixture, pbar))
            self.assertEqual(result['status'], 'ok')
            self.assertEqual(result['template']['propagation_parameters']['v_a'], 52.066)
            events = dbar_interface.AntideuteronEvents().evaluate(
                40., rates, 1000022, 4, 1., card, result, runtime=(mixture, dbar))
            self.assertEqual(events['status'], 'ok')
            earth = cr_earth.EarthFluxes().evaluate('pbar', 40., mixture, 4, 1., card, result, template=pbar)
            self.assertEqual(earth['status'], 'ok')
            self.assertEqual(earth['transport']['injection_method'], 'Pythia8')

    @requires_pbar
    @requires_dbar
    def test_precise_source_mode_uses_prepropagated_tables(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Harness(directory)
            run.maddm_card['indirect_flux_source_method'] = 'pythia8'
            run.Spectra = SimpleNamespace(spectra={})
            with patch.object(run, '_transport_shower', side_effect=AssertionError('injection propagated')):
                run.calculate_pbar_limits(40.)
                run.calculate_dbar_events(40.)
            self.assertEqual(run._pbar_result['status'], 'ok')
            self.assertEqual(run._dbar_result['status'], 'ok')
            self.assertEqual(run._pbar_result['template']['normalization'], 'native CosmiXsPPPC annihilation tables')

    def test_missing_earth_injection_is_reported(self):
        with self.assertRaisesRegex(source_transport.TransportUnavailable, 'Missing Pythia8 injection'):
            source_transport.build_template('pbar', 40., [], [], 4, {})


if __name__ == '__main__':
    unittest.main()
