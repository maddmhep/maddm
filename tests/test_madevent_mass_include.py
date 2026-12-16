"""Numerical beam energies must use the same masses as the compiled model."""
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

from indirect.indirect_compat import write_precise_mass_include


class MassIncludeTest(unittest.TestCase):
    def test_precision_and_stable_include_timestamp(self):
        mass = 1.59985872
        for parent_mass in ('1.599859d+00', '1.5998587200000000d+00'):
            with self.subTest(parent_mass=parent_mass), tempfile.TemporaryDirectory() as directory:
                directory = Path(directory)
                ident = directory/'ident_card.dat'
                include = directory/'param_card.inc'
                ident.write_text('mass 300 mdl_msdm\nsminputs 1 mdl_aewm1\n')
                card = {'mass': {(300,): SimpleNamespace(value=mass)}}

                def native_writer(card, target, ident, default, *, need_mp):
                    self.assertTrue(need_mp)
                    Path(target).write_text(
                        '      MDL_MSDM = '+parent_mass+'\n'
                        '      MP__MDL_MSDM = 1.59985872_16\n'
                        '      MDL_AEWM1 = 1.279000d+02\n')

                write_precise_mass_include(native_writer, card, include, ident, None, need_mp=True)
                first_stamp = include.stat().st_mtime_ns
                write_precise_mass_include(native_writer, card, include, ident, None, need_mp=True)
                self.assertEqual(include.stat().st_mtime_ns, first_stamp)
                compiled = float(include.read_text().splitlines()[0].split('=')[1].replace('d', 'e'))
                self.assertEqual(compiled, mass)
                self.assertLess(compiled, mass/(1.-.75*(2.e-5)**2)**.5)
                self.assertIn('MP__MDL_MSDM = 1.59985872_16', include.read_text())
                self.assertIn('MDL_AEWM1 = 1.279000d+02', include.read_text())


if __name__ == '__main__':
    unittest.main()
