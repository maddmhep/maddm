"""Check and install MadDM's runtime dependencies, build tools and data."""

import gzip
import hashlib
from http.client import HTTPException
import importlib
import importlib.metadata
from importlib.util import find_spec
import json
import logging
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import sysconfig
import tarfile
import tempfile
from urllib.parse import quote
from urllib.request import urlopen
import zipfile
import zlib


logger = logging.getLogger('madgraph.plugin.maddm')
ROOT = Path(__file__).resolve().parent
FLUX_DIR = ROOT / 'ExpData' / 'CR_flux'
# numpy 2.0 introduced np.trapezoid (used by RAPIDD); scipy 1.13 and matplotlib 3.8.4
# are the first releases built against numpy 2.
PYTHON_REQUIREMENTS = ('numpy>=2.0', 'scipy>=1.13', 'matplotlib>=3.8.4')
# These releases need Python 3.9 or later; MG5_aMC 3.8 no longer supports Python 3.9.
MIN_PYTHON = (3, 10)
BUILD_REQUIREMENTS = ('ninja', 'meson')
# MadDM builds this zlib itself: the MadGraph installer, downloaded again at every
# `install`, unpacks a --zlib_tarball into a directory named after its own zlib version.
ZLIB_VERSION = '1.3.2'
ZLIB_ARCHIVE = (
    'https://zlib.net/fossils/zlib-%s.tar.gz' % ZLIB_VERSION,
    'bb329a0a2cd0274d05519d61c667c062e06990d72e125ee2dfa8de64f0119d16',
)
# install_rapidd configures with `cmake -S/-B` and builds with `--parallel`.
MIN_CMAKE = '3.13'
GSL_ARCHIVE = (
    'https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz',
    '6a99eeed15632c6354895b1dd542ed5a855c0f15d9ad1326c6fe2b2c9e423190',
)
COSMIXS_SOURCE_ARCHIVE = (
    'https://madgraph.mi.infn.it/Downloads/maddm/PPPC4DMID_V1.16.tar.gz',
    'd7bbeadb1a8656e18e33c197f6e44b62d6a6fb094bc2183d0eeba6dea3af20ba',
)


class DataInstallError(RuntimeError):
    """A MadDM dataset or dependency could not be installed."""


def conda_install_command(packages):
    """Use Conda only when it manages the interpreter's actual environment."""
    prefix = Path(sys.prefix)
    if not (prefix / 'conda-meta').is_dir():
        return None
    conda = shutil.which(os.environ.get('CONDA_EXE') or 'conda') or shutil.which('conda')
    if conda:
        return [conda, 'install', '--prefix', str(prefix), '--yes', *packages]
    return None


def _version_tuple(version):
    """Leading numeric release of a version string: '2.0.0rc1' -> (2, 0, 0)."""
    match = re.match(r'\d+(?:\.\d+)*', str(version))
    return tuple(int(part) for part in match.group(0).split('.')) if match else ()


def _older_than(version, minimum):
    found, required = _version_tuple(version), _version_tuple(minimum)
    width = max(len(found), len(required))
    return found + (0,) * (width - len(found)) < required + (0,) * (width - len(required))


def missing_python_requirements(build_tools=False, tools_bin=None):
    """Return the requirements (as install specifiers) that are missing, broken or too old,
    respecting externally installed tools."""
    missing = []
    for requirement in PYTHON_REQUIREMENTS:
        name, _, minimum = requirement.partition('>=')
        # Read the installed version without importing it: an outdated module, once imported,
        # stays loaded in this session even after an upgrade.
        try:
            installed = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            installed = None
        if minimum and installed and _older_than(installed, minimum):
            logger.debug('%s %s is older than %s', name, installed, minimum)
            missing.append(requirement)
            continue
        try:
            module = importlib.import_module(name)
        except (ImportError, OSError, RuntimeError, ValueError, AttributeError) as error:
            logger.debug('Cannot import %s: %s', name, error)
            missing.append(requirement)
            continue
        version = getattr(module, '__version__', '')
        if minimum and _older_than(version, minimum):
            logger.debug('%s %s is older than %s', name, version, minimum)
            missing.append(requirement)
    if build_tools:
        paths = [str(Path(sys.executable).parent), str(Path(sys.prefix) / 'bin')]
        if tools_bin is not None:
            paths.append(str(tools_bin))
        paths.append(os.environ.get('PATH', ''))
        search = os.pathsep.join(paths)
        missing.extend(name for name in BUILD_REQUIREMENTS if shutil.which(name, path=search) is None)
    return missing


def python_install_command(packages):
    """Select the manager for this interpreter; never assume pip is installed."""
    command = conda_install_command(packages)
    if command:
        return 'conda', command
    if find_spec('pip') is not None:
        return 'pip', [sys.executable, '-m', 'pip', 'install', *packages]
    return None, None


def externally_managed():
    """True for a Python whose packages the operating system manages (PEP 668): pip refuses to install there."""
    if sys.prefix != sys.base_prefix:
        return False
    return (Path(sysconfig.get_path('stdlib')) / 'EXTERNALLY-MANAGED').is_file()


def check_python_environment(manager, missing):
    """Say why the requirements cannot be installed for this Python before asking or trying:
    pip and conda have no releases for an older Python, and pip refuses an OS-managed one."""
    if sys.version_info[:2] < MIN_PYTHON:
        raise DataInstallError('MadDM needs Python %d.%d or later (as MG5_aMC 3.8; %s need 3.9); '
                               'MadGraph is running with Python %d.%d (%s). Start MadGraph with a newer '
                               'Python, then retry.' % (MIN_PYTHON + (', '.join(PYTHON_REQUIREMENTS),)
                                                        + tuple(sys.version_info[:2]) + (sys.executable,)))
    if manager == 'pip' and externally_managed():
        raise DataInstallError('The Python running MadGraph (%s) is managed by the operating system: pip cannot '
                               'install %s in it, and the system packages can be older than required. Create '
                               'a virtual environment (python3 -m venv ~/maddm-env), activate it (source '
                               '~/maddm-env/bin/activate), start MadGraph again from it and repeat the command.'
                               % (sys.executable, ', '.join(missing)))


def install_python_requirements(build_tools=True, tools_bin=None):
    """Explicit `install py_requirements` target, also used after consent."""
    missing = missing_python_requirements(build_tools, tools_bin=tools_bin)
    if not missing:
        logger.info('All requested MadDM Python requirements are available.')
        return
    manager, command = python_install_command(missing)
    check_python_environment(manager, missing)
    if command is None:
        raise DataInstallError('Missing packages: %s. No conda or pip is available for %s. '
                               'Install these packages yourself in this Python environment, then retry.' %
                               (', '.join(missing), sys.executable))
    logger.info('Installing %s through %s in %s: %s', ', '.join(missing), manager,
                sys.prefix, shlex.join(command))
    try:
        subprocess.run(command, check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        raise DataInstallError('Dependency installation failed: %s. Install the packages yourself or '
                               'retry `install py_requirements`.' % error) from error
    importlib.invalidate_caches()
    loaded = [name for name in (spec.partition('>=')[0] for spec in missing) if name in sys.modules]
    if loaded:
        raise DataInstallError('Installed %s, but this session still uses the previous %s: quit MadDM, '
                               'start it again and repeat the command.' % (', '.join(missing), ', '.join(loaded)))
    remaining = missing_python_requirements(build_tools, tools_bin=tools_bin)
    if remaining:
        raise DataInstallError('Packages still unavailable: %s. Check the installation in %s, then retry.' %
                               (', '.join(remaining), sys.executable))


def ensure_python_requirements(ask=None, build_tools=False, tools_bin=None):
    """Offer installation only when the user requests a numerical calculation."""
    missing = missing_python_requirements(build_tools, tools_bin=tools_bin)
    if not missing:
        return
    required = PYTHON_REQUIREMENTS + (BUILD_REQUIREMENTS if build_tools else ())
    logger.warning('MadDM numerical calculations require: %s. Missing, too old or unusable: %s. '
                   'Python: %s. You can use `install py_requirements` at the main MadDM prompt '
                   'or install the packages yourself.', ', '.join(required), ', '.join(missing), sys.executable)
    manager, command = python_install_command(missing)
    check_python_environment(manager, missing)
    if ask is not None and command is not None:
        question = ('Do you want to install the required packages through %s [y] '
                    'or do you want to install them yourself [n]?' % manager)
        # Declining leaves model import and diagram generation available.
        answer = ask(question, 'n', ['y', 'n'], timeout=False)
        if str(answer).strip().lower() == 'y':
            install_python_requirements(build_tools, tools_bin=tools_bin)
            return
    raise DataInstallError('Missing packages: %s. Install them in %s yourself, or run '
                           '`install py_requirements`, then launch the calculation again. '
                           'Model import and diagram generation remain available.' %
                           (', '.join(missing), sys.executable))


def heptools_dir(mg5_dir, configured=None):
    return Path(mg5_dir) / Path(configured or 'HEPTools').expanduser()


def verified_archive(cache, url, sha256):
    """Reuse a verified download and publish replacements atomically."""
    def valid(path):
        if not path.is_file():
            return False
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(256 * 1024), b''):
                digest.update(chunk)
        return digest.hexdigest() == sha256

    archive = cache / url.rsplit('/', 1)[-1]
    try:
        if valid(archive):
            return archive
        cache.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='.download-', dir=cache) as work:
            temporary = Path(work) / archive.name
            _download(url, temporary)
            if not valid(temporary):
                raise DataInstallError('SHA-256 mismatch for %s' % archive.name)
            temporary.replace(archive)
    except (OSError, HTTPException) as error:
        raise DataInstallError('Could not download %s: %s' % (url, error)) from error
    return archive


def install_cosmixs_source(destination, heptools):
    """Install the MadDM-format CosmiXs table without replacing legacy PPPC tables."""
    destination = Path(destination)
    if _available(destination / 'CosmiXs.npy'):
        return
    logger.info('Downloading CosmiXs source spectra [arXiv:2312.01153].')
    archive = verified_archive(heptools / 'maddm_cache', *COSMIXS_SOURCE_ARCHIVE)
    try:
        destination.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='.cosmixs-', dir=destination) as work:
            temporary = Path(work) / 'CosmiXs.npy'
            with tarfile.open(archive, 'r:gz') as tables:
                with tables.extractfile('PPPC4DMID/CosmiXs.npy') as source, temporary.open('wb') as target:
                    shutil.copyfileobj(source, target)
            temporary.replace(destination / temporary.name)
    except (OSError, KeyError, tarfile.TarError) as error:
        raise DataInstallError('Could not install CosmiXs source spectra: %s' % error) from error


def reweight_tools_bin(heptools):
    environment = heptools / ('maddm_build_tools_py%d%d' % sys.version_info[:2])
    return environment / ('Scripts' if os.name == 'nt' else 'bin')


def tools_environment_command(bin_dir, packages):
    """pip command for the HEPTools virtualenv holding MadDM's build tools, created when missing."""
    logger.info('Installing %s with pip in %s.', ', '.join(packages), bin_dir.parent)
    python = bin_dir / ('python.exe' if os.name == 'nt' else 'python')
    if not python.is_file():
        subprocess.run([sys.executable, '-I', '-m', 'venv', str(bin_dir.parent)], check=True)
    return [str(python), '-I', '-m', 'pip', 'install', *packages]


def install_reweight_tools(heptools):
    """Reuse build tools or install them with Conda or in a HEPTools virtualenv."""
    from .indirect.indirect_compat import missing_reweight_build_tools

    bin_dir = reweight_tools_bin(heptools)
    missing = missing_reweight_build_tools(bin_dir)
    if not missing:
        return
    command = conda_install_command(missing)
    try:
        if command is None:
            command = tools_environment_command(bin_dir, missing)
        else:
            logger.info('Installing %s with Conda in %s.', ', '.join(missing), sys.prefix)
        subprocess.run(command, check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        raise DataInstallError('Could not install Meson and Ninja: %s' % error) from error
    remaining = missing_reweight_build_tools(bin_dir)
    if remaining:
        raise DataInstallError('Build executables are still missing: %s' % ', '.join(remaining))


def outdated_cmake(cmake='cmake'):
    """The version of cmake when it is older than MIN_CMAKE, None otherwise (or when unreadable)."""
    try:
        output = subprocess.run([cmake, '--version'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True).stdout
    except OSError:
        return None
    match = re.search(r'cmake version (\d+(?:\.\d+)*)', output)
    if match and _older_than(match.group(1), MIN_CMAKE):
        return match.group(1)
    return None


def cmake_executable(tools_bin=None):
    """A cmake recent enough for RAPIDD: the one on PATH, else the one MadDM installed in tools_bin."""
    candidates = [shutil.which('cmake')]
    if tools_bin is not None:
        candidates.append(shutil.which('cmake', path=str(tools_bin)))
    for cmake in candidates:
        if cmake and not outdated_cmake(cmake):
            return cmake
    return None


def install_cmake(heptools):
    """Install the CMake wheel from PyPI in the HEPTools build-tools virtualenv, outside the Python
    running MadGraph (an OS-managed Python accepts no pip packages)."""
    bin_dir = reweight_tools_bin(heptools)
    try:
        subprocess.run(tools_environment_command(bin_dir, ['cmake>=%s' % MIN_CMAKE]), check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        raise DataInstallError('Could not install cmake: %s' % error) from error
    cmake = cmake_executable(bin_dir)
    if cmake is None:
        raise DataInstallError('cmake %s or later is still missing after the installation in %s'
                               % (MIN_CMAKE, bin_dir))
    return cmake


def install_gsl(heptools):
    """Build GNU GSL in the same HEPTools prefix used by MadGraph."""
    prefix = heptools / 'GSL'
    if (prefix / 'bin' / 'gsl-config').is_file() and (prefix / 'include/gsl/gsl_version.h').is_file():
        return prefix
    logger.info('Building GNU GSL in %s.', prefix)
    archive = verified_archive(heptools / 'maddm_cache', *GSL_ARCHIVE)
    try:
        with tempfile.TemporaryDirectory(prefix='.gsl-', dir=heptools) as work:
            subprocess.run(['tar', '-xzf', str(archive)], cwd=work, check=True)
            source = Path(work) / 'gsl-2.8'
            subprocess.run(['sh', 'configure', '--prefix=' + str(prefix)], cwd=source, check=True)
            jobs = min(os.cpu_count() or 1, 8)
            subprocess.run(['make', '-j', str(jobs)], cwd=source, check=True)
            subprocess.run(['make', 'install'], cwd=source, check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        raise DataInstallError('Could not build GNU GSL: %s' % error) from error
    return prefix


def zlib_version(prefix):
    """Version of the zlib installed in prefix, None when headers or library are missing."""
    prefix = Path(prefix)
    try:
        header = (prefix / 'include' / 'zlib.h').read_text(errors='replace')
    except OSError:
        return None
    match = re.search(r'#define\s+ZLIB_VERSION\s+"([^"]+)"', header)
    if match is None or not any(prefix.glob('lib*/libz.*')):
        return None
    return match.group(1)


def install_zlib(heptools):
    """Build the pinned zlib in HEPTools/zlib, where the MadGraph installers look for it."""
    prefix = heptools / 'zlib'
    found = zlib_version(prefix)
    if found == ZLIB_VERSION:
        return prefix
    if found:
        logger.warning('Replacing zlib %s in %s with zlib %s, the version used by MadDM.',
                       found, prefix, ZLIB_VERSION)
    logger.info('Building zlib %s in %s.', ZLIB_VERSION, prefix)
    archive = verified_archive(heptools / 'maddm_cache', *ZLIB_ARCHIVE)
    try:
        with tempfile.TemporaryDirectory(prefix='.zlib-', dir=heptools) as work:
            subprocess.run(['tar', '-xzf', str(archive)], cwd=work, check=True)
            source = Path(work) / ('zlib-' + ZLIB_VERSION)
            subprocess.run(['sh', 'configure', '--prefix=' + str(prefix)], cwd=source, check=True)
            jobs = min(os.cpu_count() or 1, 8)
            subprocess.run(['make', '-j', str(jobs)], cwd=source, check=True)
            subprocess.run(['make', 'install'], cwd=source, check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        raise DataInstallError('Could not build zlib %s: %s' % (ZLIB_VERSION, error)) from error
    installed = zlib_version(prefix)
    if installed != ZLIB_VERSION:
        raise DataInstallError('zlib build finished, but %s contains zlib %s instead of %s.'
                               % (prefix, installed, ZLIB_VERSION))
    return prefix


def _manifest(name):
    with (ROOT / 'ExpData' / name).open(encoding='utf-8') as stream:
        return json.load(stream)


def _raw_url(manifest, path):
    repo = manifest['repository'].split('github.com/', 1)[1]
    return 'https://raw.githubusercontent.com/%s/%s/%s' % (
        repo, manifest['revision'], quote(path))


def _download(url, path):
    with urlopen(url, timeout=60) as source, path.open('wb') as target:
        shutil.copyfileobj(source, target)


def _copy_verified(source, target, entry):
    digest = hashlib.sha256()
    length = 0
    for chunk in iter(lambda: source.read(256 * 1024), b''):
        length += len(chunk)
        if length > entry['bytes']:
            break
        digest.update(chunk)
        target.write(chunk)
    if length != entry['bytes'] or digest.hexdigest() != entry['sha256']:
        raise DataInstallError('Size or SHA-256 mismatch for %s' % entry['file'])


def _available(path, size=None):
    try:
        return path.is_file() and (path.stat().st_size == size if size is not None
                                   else path.stat().st_size > 0)
    except OSError:
        return False


def install_cosmixs_flux(destination=FLUX_DIR):
    """Download only the two annihilation ZIPs, verify each table, and cache gzip files."""
    destination = Path(destination)
    manifest = _manifest('CR_flux_provenance.json')
    missing = [entry for entry in manifest['sources']
               if not _available(destination / entry['file'])]
    if not missing:
        return

    logger.info('Downloading the pbar and Dbar fluxes from CosmiXsPPPC: %s',
                manifest['repository'])
    try:
        destination.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='.cosmixs-', dir=destination) as work:
            stage = Path(work)
            for name in sorted({entry['source_archive'] for entry in missing}):
                archive = stage / name
                _download(_raw_url(manifest, name), archive)
                with zipfile.ZipFile(archive) as upstream:
                    for entry in missing:
                        if entry['source_archive'] != name:
                            continue
                        member = Path(name).stem + '/' + entry['upstream_file']
                        with upstream.open(member) as source, (stage / entry['file']).open('wb') as raw:
                            with gzip.GzipFile(filename='', mode='wb', compresslevel=6,
                                               fileobj=raw, mtime=0) as compressed:
                                _copy_verified(source, compressed, entry)
                archive.unlink()
            # Do not publish any table until all requested inputs have passed validation.
            for entry in missing:
                filename = entry['file']
                (stage / filename).replace(destination / filename)
    except (DataInstallError, OSError, KeyError, zipfile.BadZipFile, EOFError, HTTPException, zlib.error) as error:
        raise DataInstallError('Could not install CosmiXsPPPC flux tables in %s: %s'
                               % (destination, error)) from error
    logger.info('Installed %d CosmiXsPPPC flux tables in %s.', len(missing), destination)


NEUTRINO_FOG_REVISION = '0df3d0cd2322602dc147a66d94055f7f64879d80'
NEUTRINO_FOG_ARCHIVE = (
    'https://codeload.github.com/cajohare/NeutrinoFog/tar.gz/' + NEUTRINO_FOG_REVISION,
    '43c53d675ef844919090e11cc1ba87d4bc6d55f1edf432725298aeb3752d44aa',
)


def install_neutrino_fog(root=ROOT):
    """Fetch the pinned upstream project when the DM-nucleon diagrams are generated, never import its code."""
    root = Path(root)
    destination = root/'NeutrinoFog'
    required = ['data/floors/Xe_SI.txt', 'data/floors/Xe_SDp.txt', 'data/floors/Xe_SDn.txt', 'LICENSE']
    marker = destination/'maddm_revision.txt'
    if marker.is_file() and marker.read_text().strip() == NEUTRINO_FOG_REVISION and all(
            (destination/p).is_file() for p in required):
        return destination
    if destination.exists():
        raise DataInstallError('Existing %s is incomplete or from another revision; preserve or move it before retrying.' % destination)
    root.mkdir(parents=True, exist_ok=True)
    logger.info('Downloading NeutrinoFog for DD references: https://github.com/cajohare/NeutrinoFog (arXiv:2109.03116).')
    with tempfile.TemporaryDirectory(prefix='.neutrino-fog-', dir=root) as work:
        stage = Path(work)
        archive = verified_archive(stage, *NEUTRINO_FOG_ARCHIVE)
        with tarfile.open(archive, 'r:gz') as source:
            prefix = 'NeutrinoFog-'+NEUTRINO_FOG_REVISION
            # Explicit copying avoids links and archive path traversal on all supported Python versions.
            unpack = stage/'project'
            for member in source.getmembers():
                parts = Path(member.name).parts
                if not parts or parts[0] != prefix or '..' in parts or member.name.startswith('/'):
                    raise DataInstallError('Unsafe NeutrinoFog archive path')
                target = unpack.joinpath(*parts[1:])
                if member.isdir():
                    target.mkdir(parents=True, exist_ok=True)
                elif member.isfile():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with source.extractfile(member) as inp, target.open('wb') as out:
                        shutil.copyfileobj(inp, out)
                else:
                    raise DataInstallError('Unexpected link in NeutrinoFog archive')
        if not all((unpack/p).is_file() for p in required):
            raise DataInstallError('NeutrinoFog archive is missing required reference tables')
        (unpack/'maddm_revision.txt').write_text(NEUTRINO_FOG_REVISION+'\n')
        unpack.rename(destination)
    return destination


# DM-electron neutrino fog (arXiv:2312.04303): the heavy-mediator tables of the RAPIDD DM-electron targets, single
# files of the pinned upstream revision (the repository holds ~60 MB of plots), each verified by SHA-256
ELECTRON_FOG_REVISION = '7d669ed5b9321e67c64dbbb361a9fc72af6f5f2c'
ELECTRON_FOG_URL = ('https://raw.githubusercontent.com/cajohare/DirectDetectionPlots/%s/data/fog/Electron/'
                    'HeavyMediator/' % ELECTRON_FOG_REVISION)
ELECTRON_FOG_FILES = {
    'nufog_n2_Xe.txt': '9754047b66d8ec74838c1ff93d9af934e867afbe1e51726f7bbff7f3e93c6865',
    'nufog_n2_Si.txt': '6d97fd9ab0cb19c9ea150036bedffd8780929d376081b1349a7622f58bb581ec',
    'nufog_n2_Ar.txt': '749c5200cdb9dcc3e135c7274484a344dd63afd33e859d2c2c00f9212ce9b176',
}


def install_neutrino_fog_electron(root=ROOT):
    """Fetch the DM-electron fog tables when the DM-electron diagrams are generated, never at launch."""
    root = Path(root)
    destination = root/'NeutrinoFogElectron'
    marker = destination/'maddm_revision.txt'
    if marker.is_file() and marker.read_text().strip() == ELECTRON_FOG_REVISION and all(
            (destination/'HeavyMediator'/name).is_file() for name in ELECTRON_FOG_FILES):
        return destination
    if destination.exists():
        raise DataInstallError('Existing %s is incomplete or from another revision; preserve or move it before retrying.' % destination)
    root.mkdir(parents=True, exist_ok=True)
    logger.info('Downloading the DM-electron neutrino fog for DD references: '
                'https://github.com/cajohare/DirectDetectionPlots (arXiv:2312.04303).')
    with tempfile.TemporaryDirectory(prefix='.neutrino-fog-electron-', dir=root) as work:
        stage = Path(work)
        unpack = stage/'project'
        (unpack/'HeavyMediator').mkdir(parents=True)
        for name, sha256 in ELECTRON_FOG_FILES.items():
            archive = verified_archive(stage/'download', ELECTRON_FOG_URL + name, sha256)
            archive.replace(unpack/'HeavyMediator'/name)
        (unpack/'SOURCE.txt').write_text(
            'Neutrino fog (n = 2) for DM-electron scattering, heavy mediator (F_DM = 1), rho_0 = 0.3 GeV/cm^3.\n'
            'Columns: DM mass [MeV], sigma_e [cm^2].\n'
            'B. Carew, A. R. Caddell, T. N. Maity, C. A. J. O\'Hare, Phys. Rev. D 109, 083016 (2024), '
            'arXiv:2312.04303.\n%s\n' % ELECTRON_FOG_URL)
        (unpack/'maddm_revision.txt').write_text(ELECTRON_FOG_REVISION+'\n')
        unpack.rename(destination)
    return destination
