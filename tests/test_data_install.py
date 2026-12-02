"""Check data installation with local upstream archives and no network access."""

import gzip
import hashlib
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import data_install


class PythonDependencyTests(unittest.TestCase):
    def test_conda_targets_the_python_prefix(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / 'env with spaces'
            (prefix / 'conda-meta').mkdir(parents=True)
            with patch.object(data_install.sys, 'prefix', str(prefix)), \
                 patch.object(data_install.shutil, 'which', return_value='/tools/conda'):
                self.assertEqual(data_install.conda_install_command(['matplotlib']),
                                 ['/tools/conda', 'install', '--prefix', str(prefix),
                                  '--yes', 'matplotlib'])
            with patch.object(data_install.sys, 'prefix', directory), \
                 patch.dict(data_install.os.environ, CONDA_PREFIX=str(prefix)):
                self.assertIsNone(data_install.conda_install_command(['matplotlib']))

    def test_manual_choice_does_not_install_or_exit_the_program(self):
        question = []
        def ask(text, default, choices, **kwargs):
            question.append((text, default, choices, kwargs))
            return 'n'
        with patch.object(data_install, 'missing_python_requirements', return_value=['numpy','scipy','matplotlib']), \
             patch.object(data_install, 'python_install_command', return_value=('pip', ['python','-m','pip'])), \
             patch.object(data_install.subprocess, 'run') as run:
            with self.assertRaisesRegex(data_install.DataInstallError, 'install py_requirements'):
                data_install.ensure_python_requirements(ask=ask)
        run.assert_not_called()
        self.assertIn('through pip [y]', question[0][0])
        self.assertIn('yourself [n]', question[0][0])
        self.assertEqual(question[0][1:3], ('n', ['y','n']))
        self.assertIs(question[0][3]['timeout'], False)

    def test_explicit_install_uses_selected_manager_and_checks_result(self):
        for manager, command in [('conda',['conda','install','numpy','meson']),
                                 ('pip',['python','-m','pip','install','numpy','meson'])]:
            with self.subTest(manager=manager), \
                 patch.object(data_install, 'missing_python_requirements', side_effect=[['numpy','meson'], []]), \
                 patch.object(data_install, 'python_install_command', return_value=(manager, command)), \
                 patch.object(data_install.subprocess, 'run') as run, \
                 patch.dict(data_install.sys.modules):
                data_install.sys.modules.pop('numpy', None)  # a numpy already loaded asks for a restart
                data_install.install_python_requirements()
                run.assert_called_once_with(command, check=True)

    def test_acceptance_installs_and_no_manager_preserves_manual_route(self):
        with patch.object(data_install, 'missing_python_requirements', return_value=['scipy']), \
             patch.object(data_install, 'python_install_command', return_value=('conda', ['conda'])), \
             patch.object(data_install, 'install_python_requirements') as install:
            data_install.ensure_python_requirements(ask=lambda *args, **kwargs: 'y', build_tools=True)
            install.assert_called_once_with(True, tools_bin=None)
        with patch.object(data_install, 'missing_python_requirements', return_value=['scipy']), \
             patch.object(data_install, 'python_install_command', return_value=(None, None)), \
             patch.object(data_install.subprocess, 'run') as run:
            with self.assertRaisesRegex(data_install.DataInstallError, 'yourself'):
                data_install.ensure_python_requirements()
            run.assert_not_called()

    def test_pip_is_bound_to_the_running_python_and_is_not_assumed(self):
        with patch.object(data_install, 'conda_install_command', return_value=None), \
             patch.object(data_install, 'find_spec', return_value=object()):
            self.assertEqual(data_install.python_install_command(['matplotlib']),
                             ('pip', [data_install.sys.executable, '-m', 'pip', 'install', 'matplotlib']))
        with patch.object(data_install, 'conda_install_command', return_value=None), \
             patch.object(data_install, 'find_spec', return_value=None):
            self.assertEqual(data_install.python_install_command(['matplotlib']), (None, None))


class PythonVersionTests(unittest.TestCase):
    def test_too_old_or_broken_packages_are_reinstalled_with_their_minimum(self):
        versions = dict(numpy='1.26.4', scipy='1.14.0', matplotlib='3.10.0rc1')
        def module(name):
            if name == 'matplotlib':
                raise ImportError('numpy ABI mismatch')
            return type('Module', (), {'__version__': versions[name]})
        with patch.object(data_install.importlib, 'import_module', side_effect=module):
            self.assertEqual(data_install.missing_python_requirements(),
                             ['numpy>=2.0', 'matplotlib>=3.8.4'])
        versions.update(numpy='2.0.0rc1', scipy='1.13')
        with patch.object(data_install.importlib, 'import_module',
                          side_effect=lambda name: type('Module', (), {'__version__': versions[name]})):
            self.assertEqual(data_install.missing_python_requirements(), [])

    def test_outdated_packages_are_not_imported_and_a_loaded_one_asks_for_a_restart(self):
        versions = dict(numpy='1.26.4', scipy='1.14.0', matplotlib='3.10.0')
        imported = []
        def module(name):
            imported.append(name)
            return type('Module', (), {'__version__': versions[name]})
        with patch.object(data_install.importlib.metadata, 'version', side_effect=versions.get), \
             patch.object(data_install.importlib, 'import_module', side_effect=module):
            self.assertEqual(data_install.missing_python_requirements(), ['numpy>=2.0'])
        self.assertEqual(imported, ['scipy', 'matplotlib'])
        with patch.object(data_install, 'missing_python_requirements', side_effect=[['numpy>=2.0'], []]), \
             patch.object(data_install, 'python_install_command', return_value=('pip', ['pip'])), \
             patch.object(data_install, 'externally_managed', return_value=False), \
             patch.object(data_install.subprocess, 'run'):
            with patch.dict(data_install.sys.modules, numpy=object()):
                with self.assertRaisesRegex(data_install.DataInstallError, 'previous numpy: quit MadDM, start it again'):
                    data_install.install_python_requirements()
            with patch.dict(data_install.sys.modules):
                data_install.sys.modules.pop('numpy', None)
                data_install.install_python_requirements()

    def test_old_python_gets_a_clear_message_instead_of_a_pip_failure(self):
        with patch.object(data_install.sys, 'version_info', (3, 9, 18)), \
             patch.object(data_install, 'missing_python_requirements', return_value=['numpy>=2.0']), \
             patch.object(data_install.subprocess, 'run') as run:
            for call in (data_install.install_python_requirements,
                         lambda: data_install.ensure_python_requirements(ask=lambda *a, **kw: 'y')):
                with self.assertRaisesRegex(data_install.DataInstallError, 'Python 3.10 or later.*running with Python 3.9'):
                    call()
        run.assert_not_called()
        with patch.object(data_install.sys, 'version_info', (3, 9, 18)), \
             patch.object(data_install, 'missing_python_requirements', return_value=[]):
            data_install.ensure_python_requirements()

    def test_os_managed_python_is_sent_to_a_virtual_environment_before_asking(self):
        asked = []
        ask = lambda *a, **kw: asked.append(a) or 'y'
        with patch.object(data_install, 'externally_managed', return_value=True), \
             patch.object(data_install, 'missing_python_requirements', return_value=['numpy>=2.0']), \
             patch.object(data_install, 'python_install_command', return_value=('pip', ['pip'])), \
             patch.object(data_install.subprocess, 'run') as run:
            for call in (data_install.install_python_requirements,
                         lambda: data_install.ensure_python_requirements(ask=ask)):
                with self.assertRaisesRegex(data_install.DataInstallError, 'python3 -m venv'):
                    call()
        run.assert_not_called()
        self.assertEqual(asked, [])
        with patch.object(data_install, 'externally_managed', return_value=True), \
             patch.object(data_install, 'missing_python_requirements', return_value=['numpy>=2.0']), \
             patch.object(data_install, 'python_install_command', return_value=('conda', ['conda'])), \
             patch.object(data_install, 'install_python_requirements') as install:
            data_install.ensure_python_requirements(ask=ask)
        install.assert_called_once()

    def test_the_os_marker_counts_only_outside_a_virtual_environment(self):
        with tempfile.TemporaryDirectory() as stdlib:
            with patch.object(data_install.sysconfig, 'get_path', return_value=stdlib), \
                 patch.object(data_install.sys, 'prefix', '/usr'), patch.object(data_install.sys, 'base_prefix', '/usr'):
                self.assertFalse(data_install.externally_managed())
                (Path(stdlib) / 'EXTERNALLY-MANAGED').write_text('[externally-managed]\n')
                self.assertTrue(data_install.externally_managed())
                with patch.object(data_install.sys, 'prefix', '/home/user/maddm-env'):
                    self.assertFalse(data_install.externally_managed())

    def test_trapezoid_is_available_with_the_minimum_numpy(self):
        import numpy
        if data_install._older_than(numpy.__version__, '2.0'):
            self.skipTest('numpy older than 2.0 in this environment')
        self.assertEqual(numpy.trapezoid([1.0, 1.0], [0.0, 2.0]), 2.0)


class CMakeTests(unittest.TestCase):
    def test_cmake_older_than_the_rapidd_build_needs_is_reported(self):
        def cmake(output):
            return patch.object(data_install.subprocess, 'run',
                                return_value=data_install.subprocess.CompletedProcess([], 0, stdout=output))
        with cmake('cmake version 3.10.2\n\nCMake suite maintained by Kitware'):
            self.assertEqual(data_install.outdated_cmake(), '3.10.2')
        for output in ('cmake version 3.13.0\n', 'cmake version 4.1.2\n', 'unexpected\n'):
            with self.subTest(output=output), cmake(output):
                self.assertIsNone(data_install.outdated_cmake())
        with patch.object(data_install.subprocess, 'run', side_effect=OSError):
            self.assertIsNone(data_install.outdated_cmake())

    def test_a_recent_cmake_on_path_comes_first_then_the_one_maddm_installed(self):
        versions = {'/usr/bin/cmake': None, '/tools/bin/cmake': None}
        which = lambda name, path=None: '/tools/bin/cmake' if path == '/tools/bin' else '/usr/bin/cmake'
        with patch.object(data_install.shutil, 'which', side_effect=which), \
             patch.object(data_install, 'outdated_cmake', side_effect=lambda cmake: versions[cmake]):
            self.assertEqual(data_install.cmake_executable(Path('/tools/bin')), '/usr/bin/cmake')
            versions['/usr/bin/cmake'] = '3.10.2'
            self.assertEqual(data_install.cmake_executable(Path('/tools/bin')), '/tools/bin/cmake')
            self.assertIsNone(data_install.cmake_executable())
            versions['/tools/bin/cmake'] = '3.10.2'
            self.assertIsNone(data_install.cmake_executable(Path('/tools/bin')))

    def test_cmake_is_installed_with_pip_outside_the_python_running_madgraph(self):
        with tempfile.TemporaryDirectory() as heptools:
            bin_dir = data_install.reweight_tools_bin(Path(heptools))
            with patch.object(data_install.subprocess, 'run') as run, \
                 patch.object(data_install, 'cmake_executable', return_value=str(bin_dir / 'cmake')) as find:
                self.assertEqual(data_install.install_cmake(Path(heptools)), str(bin_dir / 'cmake'))
            venv, pip = [call.args[0] for call in run.call_args_list]
            self.assertEqual(venv[-1], str(bin_dir.parent))
            self.assertEqual(pip[0], str(bin_dir / 'python'))
            self.assertEqual(pip[-3:], ['pip', 'install', 'cmake>=3.13'])
            find.assert_called_once_with(bin_dir)
            with patch.object(data_install.subprocess, 'run'), \
                 patch.object(data_install, 'cmake_executable', return_value=None):
                with self.assertRaisesRegex(data_install.DataInstallError, 'cmake 3.13 or later is still missing'):
                    data_install.install_cmake(Path(heptools))


class ZlibTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.heptools = Path(tmp.name)

    def fake_zlib(self, prefix, version):
        (prefix / 'include').mkdir(parents=True, exist_ok=True)
        (prefix / 'lib').mkdir(exist_ok=True)
        (prefix / 'include/zlib.h').write_text('#define ZLIB_VERSION "%s"\n' % version)
        (prefix / 'lib/libz.a').write_bytes(b'')

    def test_version_needs_header_and_library(self):
        prefix = self.heptools / 'zlib'
        self.assertIsNone(data_install.zlib_version(prefix))
        self.fake_zlib(prefix, '1.4')
        self.assertEqual(data_install.zlib_version(prefix), '1.4')
        (prefix / 'lib/libz.a').unlink()
        self.assertIsNone(data_install.zlib_version(prefix))

    def test_pinned_zlib_is_kept_and_other_versions_are_rebuilt(self):
        prefix = self.heptools / 'zlib'
        self.fake_zlib(prefix, data_install.ZLIB_VERSION)
        with patch.object(data_install, 'verified_archive') as archive:
            self.assertEqual(data_install.install_zlib(self.heptools), prefix)
        archive.assert_not_called()

        self.fake_zlib(prefix, '1.4')
        commands = []
        def run(command, cwd, check):
            commands.append(command)
            if command[0] == 'tar':
                (Path(cwd) / ('zlib-' + data_install.ZLIB_VERSION)).mkdir()
            if command == ['make', 'install']:
                self.fake_zlib(prefix, data_install.ZLIB_VERSION)
        with patch.object(data_install, 'verified_archive', return_value=self.heptools / 'z.tar.gz'), \
             patch.object(data_install.subprocess, 'run', side_effect=run):
            self.assertEqual(data_install.install_zlib(self.heptools), prefix)
        self.assertEqual(commands[1], ['sh', 'configure', '--prefix=' + str(prefix)])
        self.assertEqual(data_install.zlib_version(prefix), data_install.ZLIB_VERSION)

    def test_the_archive_matches_the_pinned_version(self):
        self.assertTrue(data_install.ZLIB_ARCHIVE[0].endswith('/zlib-%s.tar.gz' % data_install.ZLIB_VERSION))


def record(name, content, **details):
    return dict(file=name, bytes=len(content), sha256=hashlib.sha256(content).hexdigest(),
                **details)


class DataInstallTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.manifest = dict(repository='https://github.com/test/data', revision='pinned',
                             sources=[])

    def flux_archive(self, species, correct=True):
        name = species + '.dat'
        contents = (species + '\n1 2 3\n').encode()
        archive = self.root / (species + '.zip')
        with zipfile.ZipFile(archive, 'w') as handle:
            handle.writestr(species + '/' + name, contents if correct else b'changed')
        self.manifest['sources'].append(record(name + '.gz', contents,
                                              source_archive=archive.name, upstream_file=name))
        return contents

    def test_flux_install_reuses_tables_and_repairs_a_missing_one(self):
        expected = {species: self.flux_archive(species) for species in ('pbar', 'dbar')}
        cache = self.root / 'cache'

        def download(url, path):
            self.assertIn('/test/data/pinned/', url)
            shutil.copyfile(self.root / Path(url).name, path)

        with patch.object(data_install, '_manifest', return_value=self.manifest), \
                patch.object(data_install, '_download', side_effect=download) as downloader:
            data_install.install_cosmixs_flux(cache)
            self.assertEqual(downloader.call_count, 2)
            self.assertEqual(set(cache.iterdir()),
                             {cache / (species + '.dat.gz') for species in expected})
            for species, contents in expected.items():
                self.assertEqual(gzip.decompress((cache / (species + '.dat.gz')).read_bytes()),
                                 contents)
            data_install.install_cosmixs_flux(cache)
            self.assertEqual(downloader.call_count, 2)
            (cache / 'dbar.dat.gz').unlink()
            data_install.install_cosmixs_flux(cache)
            self.assertEqual(downloader.call_count, 3)
            self.assertTrue(downloader.call_args.args[0].endswith('/dbar.zip'))

    def test_bad_table_does_not_publish_a_partial_installation(self):
        self.flux_archive('dbar')
        self.flux_archive('pbar', correct=False)
        cache = self.root / 'cache'

        def download(url, path):
            shutil.copyfile(self.root / Path(url).name, path)

        with patch.object(data_install, '_manifest', return_value=self.manifest), \
                patch.object(data_install, '_download', side_effect=download):
            with self.assertRaisesRegex(data_install.DataInstallError, 'SHA-256 mismatch'):
                data_install.install_cosmixs_flux(cache)
        self.assertEqual(list(cache.iterdir()), [])
