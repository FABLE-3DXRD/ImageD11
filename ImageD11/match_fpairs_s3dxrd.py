"""
match_fpairs_s3dxrd.py
======================
Friedel pair matching pipeline for large scanning-3DXRD datasets (2D or 4D
peaks), run locally or as a slurm job.

Steps: load the dataset and its peaks, match the pair types requested by
chunks (omega pairs on mirror dty scans or omega-dty frames, eta pairs on
mirror eta bins, horizontal pairs on minus-eta bins), group them into
quadruplets, update the geometry with the pairs (update_geometry_fpairs) and
save the paired columnfile.

Usage -- run locally:
    python /path/to/ImageD11/match_fpairs_s3dxrd.py -dsfile /path/to/dataset.h5 \\
                    [-parfile /path/to/pars.json] \\
                    [-pairing_options /path/to/options.json] \\
                    [-use2Dpeaks True]

Usage -- submit to slurm: same, with
                    -usecluster True

The ImageD11 used is always the one holding this file (its folder is put
first in sys.path), not an older ImageD11 installed in the python
environment. The slurm job runs this same file.

Options: see the class Options below. Write a template options file with
    python -c "import ImageD11.match_fpairs_s3dxrd as m; m.Options().save('opts.json')"
Missing keys take their default values. Old options files (tol_gv,
weights, n_steps, filter_mode, tol_omega, intensity_tie_window) are
accepted: the obsolete keys are ignored and the tolerances take their
default values, with a warning.

Outputs:
    ds.col2dfile or ds.col4dfile (<dsname>_peaks_{2d|4d}.h5), replaced by
        the columnfile with the columns <pair_type>_pair_id, quadruplet_id
        and, after the geometry update, sx, sy and the corrected tth, eta,
        ds, gx, gy, gz. With drop_unpaired (peaks removed):
        <dataset folder>/<dsname>_peaks_{2d|4d}_paired.h5 instead
    <dataset folder>/friedel_pairs/
        match_fpairs_s3dxrd_<timestamp>.log    log file
        <dsname>_<pair_type>_pair_distances.svg  pair distance histograms
        <dsname>_dty_symmetry.svg                dty symmetry check (omega pairs)
        <dsname>_source_maps.svg                 (doplots) source positions,
                                                 one panel per pair type
        <dsname>_geometry_update.svg             (doplots) update_geometry_fpairs check
        <dsname>_memory_profile.svg              (slurm_memory_profile) memory used at
                                                 each step, raw data in
                                                 <dsname>_memory_*.txt (kept after an
                                                 OOM kill, see ImageD11.memory_profile)
        slurm/                                   batch script, slurm .out/.err
"""

from __future__ import print_function, division

import os
import sys

# one thread per process: the chunks are run in parallel processes. Set
# before numpy is imported, otherwise it has no effect
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"


# =============================================================================
#  ImageD11 of this file, not an older installed one
# =============================================================================

def _under(path, folder):
    """ True if path is inside folder """
    path = os.path.realpath(path)
    folder = os.path.realpath(folder)
    return path == folder or path.startswith(folder + os.sep)


def _use_this_imaged11():
    """
    Put the folder holding this ImageD11 package first in sys.path, so that
    'import ImageD11' gives the package of this file and not an older
    ImageD11 installed in the environment (jupyter kernel, cluster python).
    Returns that folder (the code path), or None if this file is not inside
    an ImageD11 package.
    """
    here = os.path.dirname(os.path.abspath(__file__))        # .../ImageD11
    if not os.path.exists(os.path.join(here, '__init__.py')):
        return None
    code_path = os.path.dirname(here)
    # 'python .../ImageD11/match_fpairs_s3dxrd.py' puts the package folder
    # itself in sys.path: its modules would then also be top-level modules
    sys.path[:] = [p for p in sys.path
                   if os.path.realpath(p or os.curdir) != os.path.realpath(here)]
    while code_path in sys.path:
        sys.path.remove(code_path)
    sys.path.insert(0, code_path)
    # another ImageD11 already imported in this process (e.g. a jupyter
    # kernel running this file): forget it, so that it is imported again
    # from code_path
    mod = sys.modules.get('ImageD11')
    if mod is not None and not _under(getattr(mod, '__file__', '') or '', here):
        for name in list(sys.modules):
            if name == 'ImageD11' or name.startswith('ImageD11.'):
                del sys.modules[name]
    return code_path


_CODE_PATH = _use_this_imaged11()

import json
import time
import logging
import argparse
import datetime
import subprocess
import contextlib

import numpy as np
import matplotlib
if os.environ.get('SLURM_JOB_ID') or not os.environ.get('DISPLAY'):
    if 'matplotlib.pyplot' not in sys.modules:
        matplotlib.use('Agg')         # no display: write the figures only
import matplotlib.pyplot as plt

import ImageD11
import ImageD11.cImageD11
import ImageD11.sinograms.dataset
import ImageD11.columnfile
import ImageD11.friedel_pairs as fp
from ImageD11.memory_profile import MemoryProfile

if _CODE_PATH is not None:
    for _m in (ImageD11, ImageD11.cImageD11, fp):
        if not _under(_m.__file__, _CODE_PATH):
            raise ImportError(
                '{} was imported from {}, not from {}. Another ImageD11 was '
                'already loaded in this python process: run this file in a '
                'new process (python {} ...), or restart the kernel.'.format(
                    _m.__name__, _m.__file__, _CODE_PATH,
                    os.path.abspath(__file__)))

logger = logging.getLogger('ImageD11.match_fpairs_s3dxrd')

PAIR_TYPES = ('omega', 'eta', 'horizontal')
# chunks of match_friedel_pairs_by_chunks for eta and horizontal pairs
# (omega pairs: Options.omega_chunks)
CHUNK_TYPES = {'eta': 'eta_bins', 'horizontal': 'minus_eta_bins'}


# =============================================================================
#  Options
# =============================================================================

class Options(object):
    """
    Pairing options, with JSON save / load. The tolerances and matching
    options are those of fp.FriedelPairIndexer, the chunk options those of
    FriedelPairIndexer.match_friedel_pairs_by_chunks and the geometry
    options those of fp.update_geometry_fpairs: see their docstrings.
    None stands for np.inf (no limit) where JSON cannot store inf.
    """

    # keys of old options files, no longer used. If one is found, the
    # tolerances of the file are not used either (TOLERANCES: defaults)
    OBSOLETE = ('tol_gv', 'weights', 'n_steps', 'filter_mode', 'tol_omega',
                'intensity_tie_window')
    TOLERANCES = ('tol_ang_g', 'tol_dg_rel', 'tol_eta', 'tol_logI')

    def __init__(self):
        # -- tolerances: which candidates can be pairs -------------------------
        self.tol_ang_g = 1.0            # deg, angle between g1 and the expected direction of its mate (-g2; g2 for horizontal pairs)
        self.tol_dg_rel = 0.01          # relative |g| difference |ln|g1| - ln|g2||, ~ 2 dx_max / distance (dx_max: largest source distance to the rotation axis)
        self.tol_eta = 0.5              # deg, eta difference from the expected eta of the mate; also the margin around eta = 0 / 180 where the eta sign is not trusted
        self.tol_logI = None            # largest |log10(I1 / I2)|; None: no intensity limit
        # -- matching: which candidates become pairs ---------------------------
        self.k_neighbours = 8           # max candidates per peak in the KD-tree search; increase if warned that peaks have k candidates or more
        self.intensity_weight = None    # None: cost = distance (1 = one tolerance); w: cost = distance + w |ln(I1/I2)| (keep w <= 1)
        self.assignment = 'greedy'      # one-to-one matching: 'greedy' (shortest cost first, fast) or 'optimal' (smallest total cost, slower)
        self.max_component_size = 2000  # 'optimal' only: groups of connected candidates larger than this are matched greedily; None: no limit
        self.autoscale = False          # True: a pilot search sets the search-space scales from the spread of true pairs (only ranks the candidates)
        # -- chunks -------------------------------------------------------------
        self.pair_type = 'all'          # pair types to match: 'omega', 'eta', 'horizontal', a list of them, or 'all' (the three, in this order)
        self.omega_chunks = 'scans'     # chunks for omega pairs: 'scans' (mirror dty scans) or 'frames' (mirror omega-dty frames, 2D peaks only)
        self.n_eta_bins = 360           # number of eta bins (even) for eta and horizontal pairs
        self.extended_bin_search = False # search each chunk with its two neighbours (pairs across chunk edges); not used with 'frames'
        self.y0 = None                  # dty of the rotation axis; None: ds.y0 (middle of the dty range if ds has none)
        self.drop_unpaired = False      # True: the saved columnfile only keeps peaks paired by at least one pair type
        self.n_workers = -1             # parallel processes for the chunks; -1: all available cores but one
        self.timeout = 120              # s, time limit per chunk (peaks not searched stay unpaired); None: no limit
        self.max_time = None            # s, time limit per pair type: chunks not started by then are skipped (run in random order); None: no limit
        # -- geometry update ------------------------------------------------------
        self.update_geometry = True     # recompute tth, eta, ds, g of paired peaks from their source position (update_geometry_fpairs), with the first pair type matched in the order omega, eta, horizontal
        self.tol_pair = None            # deg, largest pair residual of update_geometry_fpairs: pairs above it keep the raw geometry; None: all pairs
        self.dty_unit = None            # length of one dty unit in the unit of the detector distance (1: um, 1000: mm); None: guessed from ds.dtymotor
        # -- outputs ---------------------------------------------------------------
        self.doplots = True             # also save the source maps (one per pair type) and the update_geometry_fpairs check
        # -- slurm ------------------------------------------------------------------
        self.slurm_partition = 'nice'   # slurm partition
        self.slurm_mem_G = 64           # memory of the job (GB)
        self.slurm_time = '02:00:00'    # time limit of the job (hh:mm:ss)
        self.slurm_cpus = 16            # cores of the job (n_workers = -1 uses all but one)
        self.slurm_memory_profile = False  # True: record the memory used at each step (also for local runs): table in the log, figure and raw data in friedel_pairs/ (ImageD11.memory_profile, Linux only)

    @staticmethod
    def _inf(v):
        """ None -> np.inf """
        return np.inf if v is None else float(v)

    def to_dict(self):
        return dict(self.__dict__)

    def save(self, path='friedel_pairs_opts.json'):
        with open(path, 'w') as f:
            json.dump(self.to_dict(), f, indent=4, sort_keys=False)
        print('[SAVED] Options saved to {}'.format(path))

    @classmethod
    def load(cls, path):
        """
        Options from a JSON file; missing keys keep their default values.
        Old files: obsolete keys are ignored and the tolerances take their
        default values (warning). Unknown keys are ignored (warning).
        """
        with open(path, 'r') as f:
            data = json.load(f)
        obj = cls()
        old = sorted(k for k in data if k in cls.OBSOLETE)
        if old:
            logger.warning(
                'Old options file %s: %s no longer used. The tolerances take '
                'their default values: %s. Update the file to set them.',
                path, ', '.join(old), ', '.join(
                    '{}={}'.format(k, getattr(obj, k)) for k in cls.TOLERANCES))
            data = dict((k, v) for k, v in data.items()
                        if k not in cls.OBSOLETE and k not in cls.TOLERANCES)
        unknown = sorted(k for k in data if not hasattr(obj, k))
        if unknown:
            logger.warning('Options file %s: unknown keys ignored: %s',
                           path, ', '.join(unknown))
        for k, v in data.items():
            if k not in unknown:
                setattr(obj, k, v)
        return obj

    def pair_types(self):
        """ pair types to match, in the order omega, eta, horizontal """
        pt = self.pair_type
        if pt == 'all':
            pt = PAIR_TYPES
        elif not isinstance(pt, (list, tuple)):
            pt = [pt]
        bad = [p for p in pt if p not in PAIR_TYPES]
        if bad:
            raise ValueError('pair_type: unknown {}, use {} or "all"'.format(
                bad, PAIR_TYPES))
        return [p for p in PAIR_TYPES if p in pt]

    def __repr__(self):
        params = ', '.join('{}={}'.format(k, v) for k, v in self.__dict__.items())
        return '<Options {}>'.format(params)

    def __str__(self):
        lines = ['Pairing options:']
        for k, v in self.__dict__.items():
            lines.append('  {:25s} {}'.format(k, v))
        return '\n'.join(lines)


# =============================================================================
#  Logging: log file + terminal
# =============================================================================

@contextlib.contextmanager
def log_to_file(log_path):
    """
    Log at INFO level to log_path and to stdout. Python warnings are logged
    too. The progress bars of the chunks are written to stdout only: the
    log file gets their final state (see match_friedel_pairs_by_chunks).
    """
    root = logging.getLogger()
    old_level = root.level
    logging.getLogger('matplotlib').setLevel(logging.WARNING)
    logging.getLogger('PIL').setLevel(logging.WARNING)

    fh = logging.FileHandler(log_path, mode='a')
    fh.setLevel(logging.INFO)
    fh.setFormatter(logging.Formatter(
        '%(asctime)s  %(levelname)-8s  %(name)s  %(message)s',
        datefmt='%H:%M:%S'))
    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter('%(levelname)s: %(message)s'))

    root.addHandler(fh)
    root.addHandler(ch)
    root.setLevel(logging.INFO)
    logging.captureWarnings(True)
    try:
        yield logger
    finally:
        logging.captureWarnings(False)
        root.removeHandler(fh)
        root.removeHandler(ch)
        root.setLevel(old_level)
        fh.close()
        ch.close()


def _format_time(seconds):
    return '{} ({:.1f} s)'.format(
        datetime.timedelta(seconds=int(round(seconds))), seconds)


# =============================================================================
#  Paths
# =============================================================================

def _basedir(dsfile):
    """ folder of the dataset file """
    return os.path.dirname(os.path.abspath(dsfile))


def _dsname(dsfile):
    """ dataset name: file name without '_dataset.h5' / '.h5' """
    base = os.path.basename(dsfile)
    for suffix in ('_dataset.h5', '.h5'):
        if base.endswith(suffix):
            return base[:-len(suffix)]
    return base


def _makedirs(d):
    if not os.path.isdir(d):
        os.makedirs(d)
    return d


def _out_dir(dsfile):
    """ <dataset folder>/friedel_pairs: figures and log file """
    return _makedirs(os.path.join(_basedir(dsfile), 'friedel_pairs'))


def _slurm_dir(dsfile):
    return _makedirs(os.path.join(_out_dir(dsfile), 'slurm'))


def _figure_path(dsfile, suffix):
    return os.path.join(_out_dir(dsfile),
                        '{}_{}.svg'.format(_dsname(dsfile), suffix))


def _log_path(dsfile):
    ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    return os.path.join(_out_dir(dsfile),
                        'match_fpairs_s3dxrd_{}.log'.format(ts))


def _paired_colfile_path(dsfile, ds, use2Dpeaks, drop_unpaired=False):
    """ the peak file itself (all peaks kept), or <dataset folder>/<name of
    the peak file>_paired.h5 with drop_unpaired (peaks removed) """
    src = ds.col2dfile if use2Dpeaks else ds.col4dfile
    if not drop_unpaired:
        return src
    base = os.path.splitext(os.path.basename(src))[0]
    return os.path.join(_basedir(dsfile), base + '_paired.h5')


def _save_figure(fig, path):
    try:
        fig.savefig(path, format='svg', bbox_inches='tight')
        logger.info('Figure saved: %s', path)
    except Exception as e:
        logger.warning('Could not save figure %s: %s', path, e)
    finally:
        plt.close(fig)


# =============================================================================
#  Slurm submission
# =============================================================================

def prepare_bash_script(dsfile, parfile, pairing_options_file,
                        use2Dpeaks, opts):
    """
    Write the slurm batch script into <dataset folder>/friedel_pairs/slurm.
    The job runs this file with the python of this process: the same
    ImageD11 (see _use_this_imaged11) and the same environment.
    """
    sdir = _slurm_dir(dsfile)
    dsname = _dsname(dsfile)
    script_path = os.path.join(sdir, '{}_match_fpairs_s3dxrd.sh'.format(dsname))

    py_args = ['-dsfile "{}"'.format(os.path.abspath(dsfile)),
               '-use2Dpeaks {}'.format(use2Dpeaks)]
    if parfile:
        py_args.append('-parfile "{}"'.format(os.path.abspath(parfile)))
    if pairing_options_file:
        py_args.append('-pairing_options "{}"'.format(
            os.path.abspath(pairing_options_file)))

    script = (
        '#!/bin/bash\n'
        '#SBATCH --job-name=fpairs_{dsname}\n'
        '#SBATCH --nodes=1\n'
        '#SBATCH --ntasks=1\n'
        '#SBATCH --cpus-per-task={cpus}\n'
        '#SBATCH --mem={mem}G\n'
        '#SBATCH --time={time}\n'
        '#SBATCH --partition={partition}\n'
        '#SBATCH --output={sdir}/{dsname}_%j.out\n'
        '#SBATCH --error={sdir}/{dsname}_%j.err\n'
        '#SBATCH --export=ALL\n'
        '\n'
        'echo "------------------------------------------------------------"\n'
        'echo "Job ID    : $SLURM_JOB_ID"\n'
        'echo "Node      : $SLURM_NODELIST"\n'
        'echo "CPUs      : $SLURM_CPUS_PER_TASK"\n'
        'echo "Started   : $(date)"\n'
        'echo "dsfile    : {dsfile}"\n'
        'echo "ImageD11  : {code_path}"\n'
        'echo "------------------------------------------------------------"\n'
        '\n'
        'export OMP_NUM_THREADS=1\n'
        'export PYTHONPATH="{code_path}${{PYTHONPATH:+:$PYTHONPATH}}"\n'
        '"{python}" "{script}" \\\n'
        '    {py_args}\n'
        'status=$?\n'
        '\n'
        'echo "------------------------------------------------------------"\n'
        'echo "Finished  : $(date)  (exit status $status)"\n'
        'echo "------------------------------------------------------------"\n'
        'exit $status\n'
    ).format(
        dsname=dsname,
        cpus=int(opts.slurm_cpus),
        mem=int(opts.slurm_mem_G),
        time=opts.slurm_time,
        partition=opts.slurm_partition,
        sdir=sdir,
        dsfile=os.path.abspath(dsfile),
        code_path=_CODE_PATH or '',
        python=sys.executable,
        script=os.path.abspath(__file__).replace('.pyc', '.py'),
        py_args=' \\\n    '.join(py_args),
    )
    with open(script_path, 'w') as f:
        f.write(script)
    os.chmod(script_path, 0o755)
    return script_path


def submit_to_slurm(dsfile, parfile, pairing_options_file, use2Dpeaks, opts):
    """ Write the batch script and submit it with sbatch. Returns the job id. """
    script_path = prepare_bash_script(dsfile, parfile, pairing_options_file,
                                      use2Dpeaks, opts)
    print('Batch script written : {}'.format(script_path))
    proc = subprocess.Popen(['sbatch', '--parsable', script_path],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            universal_newlines=True)
    out, err = proc.communicate()
    if proc.returncode != 0:
        raise RuntimeError('sbatch failed:\n{}'.format(err.strip()))
    job_id = out.strip().split(';')[0]
    sdir, dsname = _slurm_dir(dsfile), _dsname(dsfile)
    print('Submitted job        : {}'.format(job_id))
    print('Monitor queue        : squeue -j {}'.format(job_id))
    print('Live stdout          : tail -f {}/{}_{}.out'.format(sdir, dsname, job_id))
    print('Live stderr          : tail -f {}/{}_{}.err'.format(sdir, dsname, job_id))
    print('Log file             : {}/match_fpairs_s3dxrd_<timestamp>.log'.format(
        _out_dir(dsfile)))
    print('Cancel               : scancel {}'.format(job_id))
    return job_id


# =============================================================================
#  Pipeline steps
# =============================================================================

def _pair_summary(cf, pair_type):
    """ log the number of pairs, and the fraction of peaks / intensity paired """
    col = pair_type + '_pair_id'
    if col not in cf.titles:
        return
    m = cf.getcolumn(col) >= 0
    I = cf.sum_intensity
    n = 2 if pair_type in PAIR_TYPES else 4
    logger.info('%s: %d found, %.1f%% of the peaks, %.1f%% of the intensity',
                pair_type, m.sum() // n, 100. * m.mean(),
                100. * I[m].sum() / max(I.sum(), 1e-30))


def _check_omega_chunks(opts, use2Dpeaks):
    if opts.omega_chunks not in ('scans', 'frames'):
        raise ValueError("omega_chunks must be 'scans' or 'frames', got %r"
                         % (opts.omega_chunks,))
    if opts.omega_chunks == 'frames' and not use2Dpeaks:
        raise ValueError("omega_chunks = 'frames' needs 2D peaks (one omega "
                         "frame per peak): use 'scans' with 4D peaks")


def _match_pair_type(pair_type, FPIndexer, opts, use_chunks):
    """ Match one pair type ('omega', 'eta' or 'horizontal') """
    logger.info('=' * 60)
    logger.info('PAIRING  [%s]', pair_type)
    logger.info('=' * 60)
    if not use_chunks:
        FPIndexer.match_friedel_pairs(pair_type=pair_type,
                                      drop_unpaired=False, doplot=False,
                                      timeout=opts.timeout)
        return
    if pair_type == 'omega':
        chunk_type = opts.omega_chunks
    else:
        chunk_type = CHUNK_TYPES[pair_type]
    extended = bool(opts.extended_bin_search) and chunk_type != 'frames'
    logger.info('chunks: %s, extended_bin_search=%s', chunk_type, extended)
    FPIndexer.match_friedel_pairs_by_chunks(
        chunk_type=chunk_type,
        extended_bin_search=extended,
        drop_unpaired=False,
        reset_psub=False,
        doplot=False,
        n_workers=opts.n_workers,
        timeout=opts.timeout,
        max_time=opts.max_time)


def plot_source_maps(maps, bins, title='', dty_unit=1.):
    """
    2D histograms of source positions, as in match_friedel_pairs_DEMO.ipynb
    (plot_sxy_maps). maps: list of (label, (sx, sy)), cf-length arrays (NaN =
    not located). bins: bin edges in dty units, relative to the rotation
    axis. dty_unit: length of one dty unit in micron, for the axis labels.
    """
    unit = fp.dty_unit_name(dty_unit)
    n = len(maps)
    fig, axes = plt.subplots(1, n, figsize=(4.5 * n, 4.5), squeeze=False,
                             layout='constrained')
    for ax, (lab, (sx, sy)) in zip(axes[0], maps):
        ok = np.isfinite(sx) & np.isfinite(sy)
        h = np.histogram2d(sx[ok], sy[ok], bins=bins)[0]
        vmax = np.percentile(h[h > 0], 99) if (h > 0).any() else None
        # h[i, j]: sx bin i, sy bin j -> transpose: sx right, sy up (as
        # fit_geometry_fpairs_utils.plot_maps and TensorMap.plot)
        im = ax.pcolormesh(bins, bins, h.T, vmax=vmax, rasterized=True)
        ax.set_aspect(1)
        ax.set(title='{} ({} peaks)'.format(lab, ok.sum()),
               xlabel='sx ({})'.format(unit), ylabel='sy ({})'.format(unit))
        plt.colorbar(im, ax=ax, shrink=0.7)
    fig.suptitle(title)
    return fig


def _write_peaks(cf, hdffile):
    """
    Write the peaks to hdffile (group 'peaks'). With pf3dxrd installed, use its
    compact writer (pf3dxrd.utils.colf_to_hdf, save_mode 'minimal': int16 /
    int32 / int64 integer columns, float columns of the raw peaks only;
    geometry columns such as tth, eta, g-vectors, sx, sy are recomputed at
    loading). Otherwise ImageD11.columnfile.colfile_to_hdf (all columns,
    64 bit).
    """
    try:
        from pf3dxrd.utils import colf_to_hdf
    except ImportError:
        colf_to_hdf = None
    if colf_to_hdf is not None:
        logger.info('saving with pf3dxrd.utils.colf_to_hdf (minimal)')
        colf_to_hdf(cf, hdffile, save_mode='minimal', name='peaks')
    else:
        ImageD11.columnfile.colfile_to_hdf(cf, hdffile, name='peaks')


def _locate(cf, ds, pair_type, dty_unit):
    """ source positions of one pair type (writes cf.sx, cf.sy) """
    pairs = fp.get_pairs(cf, pair_type)
    if pair_type == 'omega':
        return fp.locate_pairs_parallax(cf, pairs, ds, dty_unit=dty_unit)
    return fp.locate_pairs_dty_omega(cf, pairs, ds)


# =============================================================================
#  Main pipeline
# =============================================================================

def match_fpairs_s3dxrd(dsfile, parfile=None, pairing_options_file=None,
                        use2Dpeaks=True, opts=None):
    """
    Friedel pair matching pipeline for scanning-3DXRD datasets.

    Parameters
    ----------
    dsfile               : str, ImageD11 dataset .h5 file
    parfile              : str, parameter file (optional, default ds.parfile)
    pairing_options_file : str, JSON options file (optional, see Options)
    use2Dpeaks           : bool, 2D peaks (True) or 4D peaks (False)
    opts                 : Options (optional): used instead of
                           pairing_options_file

    Returns the path of the paired columnfile.
    """
    t0 = time.time()
    log_path = _log_path(dsfile)
    with log_to_file(log_path):
        try:
            logger.info('match_fpairs_s3dxrd started')
            logger.info('ImageD11    : %s (%s)', os.path.dirname(ImageD11.__file__),
                        getattr(ImageD11, '__version__', '?'))
            logger.info('python      : %s', sys.executable)
            logger.info('dsfile      : %s', dsfile)
            logger.info('parfile     : %s', parfile)
            logger.info('options     : %s', pairing_options_file)
            logger.info('use2Dpeaks  : %s', use2Dpeaks)
            logger.info('log file    : %s', log_path)
            if opts is None:
                if pairing_options_file is not None:
                    opts = Options.load(pairing_options_file)
                else:
                    opts = Options()
                    logger.info('Default pairing options')
            prefix = os.path.join(_out_dir(dsfile), _dsname(dsfile))
            with MemoryProfile(prefix, enabled=opts.slurm_memory_profile,
                               logger=logger, title=_dsname(dsfile)) as mp:
                return _pipeline(dsfile, parfile, pairing_options_file,
                                 use2Dpeaks, opts, log_path, mp)
        except Exception:
            logger.exception('Pipeline failed')
            raise
        finally:
            logger.info('Total elapsed time: %s', _format_time(time.time() - t0))


def _pipeline(dsfile, parfile, pairing_options_file, use2Dpeaks, opts,
              log_path, mp):

    logger.info('%s', opts)
    pair_types = opts.pair_types()
    _check_omega_chunks(opts, use2Dpeaks)

    # -- dataset and peaks ---------------------------------------------------------
    mp.step('load peaks')
    logger.info('Loading dataset...')
    ds = ImageD11.sinograms.dataset.load(dsfile)
    logger.info('Loading %s peaks...', '2D' if use2Dpeaks else '4D')
    cf = ds.get_cf_2d() if use2Dpeaks else ds.get_cf_4d()
    cf.parameters.loadparameters(parfile if parfile is not None else ds.parfile)
    cf.updateGeometry()
    logger.info('Columnfile: %d peaks', cf.nrows)

    dty_unit = opts.dty_unit
    if dty_unit is None:
        dty_unit = fp.guess_dty_unit_from_ds(ds)
    logger.info('dty unit: %g um (%s)', dty_unit, fp.dty_unit_name(dty_unit))

    use_chunks = 'dty' in cf.titles
    if not use_chunks:
        logger.warning('No dty column: global pairing (slow on large datasets)')

    # -- indexer --------------------------------------------------------------------
    FPIndexer = fp.FriedelPairIndexer(
        cf, ds,
        tol_ang_g=opts.tol_ang_g,
        tol_dg_rel=opts.tol_dg_rel,
        tol_eta=opts.tol_eta,
        tol_logI=Options._inf(opts.tol_logI),
        k_neighbours=opts.k_neighbours,
        intensity_weight=opts.intensity_weight,
        assignment=opts.assignment,
        max_component_size=opts.max_component_size,
        autoscale=opts.autoscale)
    logger.info('%s', FPIndexer)

    half = cf.omega.max() - cf.omega.min() < 181
    if use_chunks:
        mp.step('peak subsets')
        FPIndexer.set_peak_subsets(n_eta_bins=opts.n_eta_bins, y0=opts.y0)
        half = FPIndexer.PeakSubsets.is_half_acquisition
        logger.info('y0 = %s', ds.y0)
    if half and 'omega' in pair_types:
        logger.warning('180 deg acquisition: no omega pairs, skipped')
        pair_types = [p for p in pair_types if p != 'omega']

    # -- dty symmetry check (alignment, y0) ------------------------------------
    if use_chunks and not half:
        mp.step('dty symmetry')
        try:
            FPIndexer.sort_peak_subsets(pair_type='omega')
            fig, _ = FPIndexer.PeakSubsets.check_dty_symmetry()
            _save_figure(fig, _figure_path(dsfile, 'dty_symmetry'))
        except Exception as e:
            logger.warning('check_dty_symmetry failed: %s', e)

    # -- pairing --------------------------------------------------------------------
    for pt in pair_types:
        t1 = time.time()
        mp.step('pairing ' + pt)
        _match_pair_type(pt, FPIndexer, opts, use_chunks)
        _pair_summary(cf, pt)
        logger.info('%s pairs: %s', pt, _format_time(time.time() - t1))
        mp.step('distances ' + pt)
        try:
            fig, _ = fp.plot_pair_distances(cf, pair_type=pt)
            _save_figure(fig, _figure_path(dsfile, '{}_pair_distances'.format(pt)))
        except Exception as e:
            logger.warning('plot_pair_distances [%s] failed: %s', pt, e)

    # -- quadruplets ------------------------------------------------------------------
    if len(pair_types) >= 2:
        mp.step('quadruplets')
        try:
            FPIndexer.match_quadruplets()
            _pair_summary(cf, 'quadruplet')
        except Exception as e:
            logger.warning('match_quadruplets failed: %s', e)

    # pair type of the geometry update: first one matched, omega > eta >
    # horizontal (as update_geometry_fpairs), among those with pairs
    found = [pt for pt in fp.GEOMETRY_PAIR_TYPES if pt in pair_types
             and (cf.getcolumn(pt + '_pair_id') >= 0).any()]
    geo_type = found[0] if found else None

    # -- source maps (raw geometry: before the update) ---------------------------
    if opts.doplots and use_chunks and found:
        mp.step('source maps')
        try:
            maps = []
            for pt in found:
                sx, sy = _locate(cf, ds, pt, dty_unit)
                maps.append(('{} pairs'.format(pt), (sx.copy(), sy.copy())))
            fig = plot_source_maps(maps, ds.ybinedges - ds.y0,
                                   title='{}: source positions ({} peaks)'.format(
                                       _dsname(dsfile), '2D' if use2Dpeaks else '4D'),
                                   dty_unit=dty_unit)
            _save_figure(fig, _figure_path(dsfile, 'source_maps'))
        except Exception as e:
            logger.warning('Source maps failed: %s', e)
        maps = None             # copies of sx, sy for each pair type

    # pairing done: free the indexer caches (row orders of PeakSubsets,
    # chunk outputs) before the memory peak of the geometry update
    FPIndexer.PeakSubsets = None
    FPIndexer.outputs = []

    # -- geometry update ----------------------------------------------------------------
    if geo_type is None:
        logger.warning('No pairs found: geometry not updated')
    elif opts.update_geometry and use_chunks:
        logger.info('=' * 60)
        logger.info('GEOMETRY UPDATE  [%s pairs]', geo_type)
        logger.info('=' * 60)
        tol_pair = Options._inf(opts.tol_pair)
        mp.step('geometry update')
        used, resid = fp.update_geometry_fpairs(
            cf, ds, pair_type=geo_type, y0=ds.y0, dty_unit=dty_unit,
            tol_pair=tol_pair, doplot=False)
        r = resid[np.isfinite(resid)]
        if len(r):
            logger.info('pair residual: median %.4g deg, 99th percentile '
                        '%.4g deg (tol_pair = %s)', np.median(r),
                        np.percentile(r, 99), opts.tol_pair)
        if opts.doplots:
            mp.step('geometry plot')
            try:
                fig, _ = fp.plot_geometry_update(cf, resid, tol_pair=tol_pair)
                fig.suptitle('{}: geometry update, {} pairs'.format(
                    _dsname(dsfile), used), y=1.02)
                _save_figure(fig, _figure_path(dsfile, 'geometry_update'))
            except Exception as e:
                logger.warning('plot_geometry_update failed: %s', e)
    elif use_chunks:
        # sx, sy: source positions from the same pair type as the update would use
        _locate(cf, ds, geo_type, dty_unit)
        logger.info('Geometry not updated (update_geometry = False); sx, sy '
                    'from %s pairs', geo_type)

    # -- unpaired peaks ------------------------------------------------------------------
    if opts.drop_unpaired:
        paired = np.zeros(cf.nrows, dtype=bool)
        for pt in pair_types:
            paired |= cf.getcolumn(pt + '_pair_id') >= 0
        logger.info('drop_unpaired: %d of %d peaks kept', paired.sum(), cf.nrows)
        cf.filter(paired)

    # -- save --------------------------------------------------------------------------------
    mp.step('save')
    colfile = _paired_colfile_path(dsfile, ds, use2Dpeaks, opts.drop_unpaired)
    # write a temporary file, then rename: the peak file is replaced only once
    # the new one is complete
    tmpfile = colfile + '.tmp'
    if os.path.exists(tmpfile):
        os.remove(tmpfile)
    _write_peaks(cf, tmpfile)
    getattr(os, 'replace', os.rename)(tmpfile, colfile)   # python 2: no os.replace
    logger.info('Columnfile saved: %s', colfile)
    return colfile


# =============================================================================
#  Command line
# =============================================================================

def _parse_bool(v):
    """ argparse: 'True'/'False'/'1'/'0'/'yes'/'no' -> bool """
    if isinstance(v, bool):
        return v
    if v.lower() in ('true', '1', 'yes'):
        return True
    if v.lower() in ('false', '0', 'no'):
        return False
    raise argparse.ArgumentTypeError('Boolean value expected, got: {}'.format(v))


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Match Friedel pairs in a scanning-3DXRD dataset.')
    parser.add_argument('-dsfile', required=True,
                        help='dataset .h5 file')
    parser.add_argument('-parfile', default=None,
                        help='parameter file (default: ds.parfile)')
    parser.add_argument('-pairing_options', default=None,
                        help='JSON options file (default: Options())')
    parser.add_argument('-use2Dpeaks', default=True, type=_parse_bool,
                        help='2D peaks (True, default) or 4D peaks (False)')
    parser.add_argument('-usecluster', default=False, type=_parse_bool,
                        help='True: write a slurm script and submit it with '
                             'sbatch. Default False: run here')
    args = parser.parse_args(argv)

    if args.usecluster:
        # options read now for the slurm settings (warnings on the terminal)
        logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
        opts = (Options.load(args.pairing_options) if args.pairing_options
                else Options())
        _check_omega_chunks(opts, args.use2Dpeaks)
        submit_to_slurm(args.dsfile, args.parfile, args.pairing_options,
                        args.use2Dpeaks, opts)
    else:
        match_fpairs_s3dxrd(args.dsfile, args.parfile, args.pairing_options,
                            args.use2Dpeaks)


if __name__ == '__main__':
    main()
