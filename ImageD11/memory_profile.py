"""
memory_profile.py
=================
Record the memory used by a job over time, step by step, to find its memory
peak and size a slurm job (--mem) before it gets OOM-killed. Linux only (it
reads /proc); elsewhere it warns and does nothing.

What is measured
----------------
A small separate process (the sampler) reads, every dt seconds (default
0.5 s):
- the PSS (proportional set size) of the job process and of all its child
  processes (multiprocessing workers...). PSS shares the pages that forked
  workers have in common between them, so the sum is the real memory of the
  job, without counting the shared columnfile once per worker;
- the PSS of the job process alone;
- the memory of the cgroup of the job, when it can be read
  (/sys/fs/cgroup, v1 or v2), and its limit. Under slurm this is the
  memory of the job as counted by the OOM killer; it also counts the page
  cache (files read or written). Outside slurm it is the cgroup of the
  session (container, desktop...).
The sampler is a separate process, not a thread, so that fork() in the job
(multiprocessing) is safe. It stops by itself when the job process ends, and
writes as it goes: the data are kept even if the job is killed (OOM, scancel,
time limit).

Files written (prefix: any path without extension, e.g.
<analysis folder>/my_job):
    <prefix>_memory_samples.txt   time, PSS total, PSS main, cgroup (bytes);
                                  cgroup limit on the first line
    <prefix>_memory_steps.txt     time and name of the start of each step
    <prefix>_memory_profile.svg   figure: memory against time, steps shaded
                                  (when the profile is stopped normally)

Usage 1: in python code (steps named by the code)
-------------------------------------------------
    from ImageD11.memory_profile import MemoryProfile

    with MemoryProfile('/path/to/out/my_job', logger=logger) as mp:
        mp.step('load peaks')
        cf = ds.get_cf_4d()
        mp.step('indexing')
        ...
        mp.step('save')
        ...

On leaving the block (even on an exception) the sampler is stopped, the
figure is saved and the peak memory of each step is logged (logger.info, or
print without a logger):

    step                        start s   dur. s  PSS total     cgroup
    load peaks                      0.0      0.4       0.22       1.62
    indexing                        0.4     12.1       3.95       5.10
    ...
    whole run                               17.8       3.95       5.10

MemoryProfile(prefix, enabled=False) does nothing and keeps the same calls:
use it to switch the profile with an option, with no 'if' in the code:

    with MemoryProfile(prefix, enabled=opts.memory_profile) as mp:
        mp.step('...')

Without 'with': mp = MemoryProfile(prefix); mp.start(); mp.step(...);
mp.stop().

Steps shorter than dt have no sample ('-' in the table). Measurements are
only taken every dt seconds: a short spike between two samples is missed.

Usage 2: wrap any command (no change to the code of the job)
------------------------------------------------------------
    python -m ImageD11.memory_profile -o /path/to/out/my_job [-dt 0.5] -- \\
        python run_pbp_recon.py arg1 arg2 ...

The command is run, its memory recorded (no steps: one curve for the whole
run) and the figure saved when it ends; the exit status of the command is
returned. In a slurm batch script, put it in front of the python line:

    python -m ImageD11.memory_profile -o $OUT/my_job -- python my_script.py ...

Usage 3: plot the files of a run that was killed
------------------------------------------------
    python -m ImageD11.memory_profile -plot /path/to/out/my_job

or in python:

    from ImageD11.memory_profile import plot_memory_profile
    fig, table = plot_memory_profile('/path/to/out/my_job')
    print(table)
"""

from __future__ import print_function, division

import os
import sys
import time
import logging
import argparse
import subprocess

import numpy as np

logger = logging.getLogger(__name__)

SAMPLES_SUFFIX = '_memory_samples.txt'
STEPS_SUFFIX = '_memory_steps.txt'
FIGURE_SUFFIX = '_memory_profile.svg'


# Sampler, run with "python -c _SAMPLER pid out dt". One line every dt s:
#     time  PSS of pid and its children  PSS of pid  cgroup (bytes, -1: none)
# and the cgroup limit on the first line (-1: none). Stops when pid ends.
_SAMPLER = r'''
import os, sys, time
pid, out, dt = int(sys.argv[1]), sys.argv[2], float(sys.argv[3])
def read(path):
    try:
        with open(path) as f:
            return f.read()
    except (IOError, OSError):
        return None
def pss(p):
    s = read('/proc/%d/smaps_rollup' % p)
    if s is not None:
        for line in s.splitlines():
            if line.startswith('Pss:'):
                return int(line.split()[1]) * 1024
    s = read('/proc/%d/statm' % p)           # old kernels: RSS
    return int(s.split()[1]) * os.sysconf('SC_PAGE_SIZE') if s else 0
def tree(root):
    kids = {}
    for d in os.listdir('/proc'):
        if d.isdigit():
            s = read('/proc/%s/stat' % d)
            if s:
                ppid = int(s[s.rfind(')') + 2:].split()[1])
                kids.setdefault(ppid, []).append(int(d))
    todo, found = [root], []
    while todo:
        p = todo.pop()
        found.append(p)
        todo.extend(q for q in kids.get(p, ()) if q != os.getpid())
    return found
def cgroup_files(p):
    s = read('/proc/%d/cgroup' % p) or ''
    for line in s.splitlines():
        h, ctrl, path = line.split(':', 2)
        if h == '0':                                   # cgroup v2
            d = '/sys/fs/cgroup' + path
            cur, lim = 'memory.current', 'memory.max'
        elif 'memory' in ctrl.split(','):              # cgroup v1
            d = '/sys/fs/cgroup/memory' + path
            cur, lim = 'memory.usage_in_bytes', 'memory.limit_in_bytes'
        else:
            continue
        if not os.path.exists(os.path.join(d, cur)):
            continue
        limit, e = -1, d                    # smallest limit of the parents
        while e.startswith('/sys/fs/cgroup') and len(e) > len('/sys/fs/cgroup'):
            v = (read(os.path.join(e, lim)) or '').strip()
            if v.isdigit() and int(v) < 2 ** 60:
                limit = int(v) if limit < 0 else min(limit, int(v))
            e = os.path.dirname(e)
        return os.path.join(d, cur), limit
    return None, -1
cg, limit = cgroup_files(pid)
with open(out, 'w') as f:
    f.write('# time pss_total pss_main cgroup (bytes); cgroup_limit %d\n' % limit)
    while os.path.exists('/proc/%d' % pid):
        t = time.time()
        ps = tree(pid)
        main = pss(pid)
        tot = main + sum(pss(p) for p in ps[1:])
        c = read(cg) if cg else None
        f.write('%.2f %d %d %d\n' % (t, tot, main, int(c) if c else -1))
        f.flush()
        time.sleep(dt)
'''


def _supported():
    return os.path.exists('/proc/self/stat')


class MemoryProfile(object):
    """
    Memory used by this process and its children, step by step: see the
    module docstring.

    Parameters
    ----------
    prefix  : str, path of the output files without extension
              (<prefix>_memory_samples.txt, _memory_steps.txt,
              _memory_profile.svg)
    enabled : bool, False: every method does nothing
    dt      : float, seconds between two samples
    logger  : logging.Logger for the table and messages (None: print)
    title   : str, figure title (default: name of prefix)
    plot    : bool, save the figure when stopped
    pid     : int, process to follow (default: this one)
    """

    def __init__(self, prefix, enabled=True, dt=0.5, logger=None, title=None,
                 plot=True, pid=None):
        self.prefix = prefix
        self.enabled = bool(enabled) and _supported()
        if enabled and not self.enabled:
            self._log('memory profile: /proc not found (Linux only), disabled',
                      warning=True)
        self.dt = dt
        self.logger = logger
        self.title = title if title is not None else os.path.basename(prefix)
        self.plot = plot
        self.pid = os.getpid() if pid is None else pid
        self.samples_path = prefix + SAMPLES_SUFFIX
        self.steps_path = prefix + STEPS_SUFFIX
        self.figure_path = prefix + FIGURE_SUFFIX
        self.proc = None
        self.table = None

    def _log(self, msg, warning=False):
        lg = self.logger
        if lg is None:
            print(msg)
        elif warning:
            lg.warning(msg)
        else:
            lg.info(msg)

    def start(self):
        """ start the sampler """
        if not self.enabled or self.proc is not None:
            return self
        d = os.path.dirname(os.path.abspath(self.prefix))
        if not os.path.isdir(d):
            os.makedirs(d)
        with open(self.steps_path, 'w') as f:
            f.write('# time step\n')
        self.proc = subprocess.Popen(
            [sys.executable, '-c', _SAMPLER, str(self.pid), self.samples_path,
             str(self.dt)])
        self._log('memory profile: sampling every %g s into %s' % (
            self.dt, self.samples_path))
        return self

    def step(self, name):
        """ mark the start of a step (ends the previous one) """
        if not self.enabled:
            return
        with open(self.steps_path, 'a') as f:
            f.write('{:.2f} {}\n'.format(time.time(), name))

    def stop(self):
        """ stop the sampler, log the table of peaks per step and save the
        figure. Returns the table (str), or None """
        if not self.enabled or self.proc is None:
            return None
        self.step('end')
        if self.pid != os.getpid():
            # followed process ended: the sampler stops by itself
            t_end = time.time() + 2 * self.dt + 5
            while self.proc.poll() is None and time.time() < t_end:
                time.sleep(0.05)
        if self.proc.poll() is None:
            self.proc.terminate()
        self.proc.wait()
        self.proc = None
        if not os.path.exists(self.samples_path):
            self._log('memory profile: no samples (run shorter than the '
                      'sampler start-up)', warning=True)
            return None
        try:
            if self.plot:
                import matplotlib.pyplot as plt
                fig, self.table = plot_memory_profile(self.prefix, self.title)
                fig.savefig(self.figure_path, bbox_inches='tight')
                plt.close(fig)
            else:
                self.table = memory_table(self.prefix)
            self._log('memory profile (peak of each step, GB):\n' + self.table)
            if self.plot:
                self._log('memory profile figure: ' + self.figure_path)
        except Exception as e:
            self._log('memory profile failed: %s' % e, warning=True)
        return self.table

    def __enter__(self):
        return self.start()

    def __exit__(self, *exc):
        self.stop()
        return False


def read_memory_profile(prefix):
    """
    Data of a run: (samples, limit, steps)
    samples : (n, 4) array: time (s since epoch), PSS total, PSS main,
              cgroup (bytes; -1 if not read)
    limit   : cgroup memory limit (bytes), -1 if none
    steps   : list of (time, name)
    """
    path = prefix + SAMPLES_SUFFIX
    with open(path) as f:
        head = f.readline()
        rows = [line.split() for line in f]
    limit = int(head.split('cgroup_limit')[1]) if 'cgroup_limit' in head else -1
    # the last line can be cut if the sampler was killed while writing it
    s = np.array([r for r in rows if len(r) == 4], dtype=float).reshape(-1, 4)
    steps = []
    if os.path.exists(prefix + STEPS_SUFFIX):
        with open(prefix + STEPS_SUFFIX) as f:
            for line in f:
                if line.strip() and not line.startswith('#'):
                    t, name = line.rstrip('\n').split(' ', 1)
                    steps.append((float(t), name))
    return s, limit, steps


def _steps_table(s, steps):
    """ (t, GB arrays, step bounds [(start, name)], has_cgroup, rows) """
    if len(s) == 0:
        raise ValueError('no memory samples')
    t0 = steps[0][0] if steps else s[0, 0]
    t = s[:, 0] - t0
    gb = s[:, 1:] / 1e9
    has_cg = bool((s[:, 3] >= 0).any())
    bounds = [(st - t0, name) for st, name in steps]
    if not bounds:
        bounds = [(t[0], 'run')]
    if bounds[-1][1] != 'end':
        bounds.append((max(t[-1], bounds[-1][0]), 'end (stopped)'))

    def fmt(v):
        return '{:.2f}'.format(v) if np.isfinite(v) else '-'
    rows = ['{:<26s} {:>8s} {:>8s} {:>10s} {:>10s}'.format(
        'step', 'start s', 'dur. s', 'PSS total', 'cgroup')]
    for (a, name), (b, _) in zip(bounds[:-1], bounds[1:]):
        m = (t >= a) & (t < b)
        pk = gb[m, 0].max() if m.any() else np.nan
        pc = gb[m, 2].max() if (m.any() and has_cg) else np.nan
        rows.append('{:<26s} {:8.1f} {:8.1f} {:>10s} {:>10s}'.format(
            name, a, b - a, fmt(pk), fmt(pc)))
    rows.append('{:<26s} {:8s} {:8.1f} {:>10s} {:>10s}'.format(
        'whole run', '', t[-1] - t[0], fmt(gb[:, 0].max()),
        fmt(gb[:, 2].max() if has_cg else np.nan)))
    return t, gb, bounds, has_cg, '\n'.join(rows)


def memory_table(prefix):
    """ text table of the peak memory (GB) of each step """
    s, _, steps = read_memory_profile(prefix)
    return _steps_table(s, steps)[-1]


def plot_memory_profile(prefix, title=None):
    """
    Figure of the memory against time, steps shaded, and the text table of
    the peak of each step (GB). Works on the files of a run that was killed.
    Returns (fig, table)
    """
    import matplotlib.pyplot as plt     # not at import: needs a backend
    s, limit, steps = read_memory_profile(prefix)
    t, gb, bounds, has_cg, table = _steps_table(s, steps)
    fig, ax = plt.subplots(figsize=(12, 4.5))
    ax.plot(t, gb[:, 0], color='tab:blue', label='PSS, process + children')
    ax.plot(t, gb[:, 1], color='tab:blue', ls=':', label='PSS, process')
    if has_cg:
        ax.plot(t, np.where(s[:, 3] >= 0, gb[:, 2], np.nan), color='tab:red',
                label='cgroup (slurm job: counted for OOM)')
    if limit > 0:
        ax.axhline(limit / 1e9, color='tab:red', ls='--',
                   label='cgroup limit {:.0f} GB'.format(limit / 1e9))
    ymax = max(np.nanmax(gb), limit / 1e9 if limit > 0 else 0) * 1.05
    for k, ((a, name), (b, _)) in enumerate(zip(bounds[:-1], bounds[1:])):
        if k % 2 == 0:
            ax.axvspan(a, b, color='0.93', zorder=0)
        ax.text(0.5 * (a + b), 0.02 * ymax, name, rotation=90, ha='center',
                va='bottom', fontsize=7, color='0.35')
    ax.set(xlabel='time (s)', ylabel='memory (GB)', ylim=(0, ymax),
           title='{} memory profile'.format(
               title if title is not None else os.path.basename(prefix)))
    ax.legend(loc='upper left', fontsize=8)
    fig.tight_layout()
    return fig, table


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog='python -m ImageD11.memory_profile',
        description='Record the memory of a command (see the module '
                    'docstring), or plot a recorded profile.')
    parser.add_argument('-o', dest='prefix',
                        help='output prefix of the profile files')
    parser.add_argument('-dt', type=float, default=0.5,
                        help='seconds between two samples (default 0.5)')
    parser.add_argument('-plot', dest='plot_prefix', default=None,
                        help='plot the files of an existing profile')
    parser.add_argument('command', nargs=argparse.REMAINDER,
                        help='-- command and its arguments')
    args = parser.parse_args(argv)
    if args.plot_prefix:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, table = plot_memory_profile(args.plot_prefix)
        fig.savefig(args.plot_prefix + FIGURE_SUFFIX, bbox_inches='tight')
        plt.close(fig)
        print(table)
        print('figure: ' + args.plot_prefix + FIGURE_SUFFIX)
        return 0
    cmd = args.command[1:] if args.command[:1] == ['--'] else args.command
    if not cmd or not args.prefix:
        parser.error('give -o PREFIX -- COMMAND ..., or -plot PREFIX')
    proc = subprocess.Popen(cmd)
    import matplotlib
    matplotlib.use('Agg')
    mp = MemoryProfile(args.prefix, dt=args.dt, pid=proc.pid,
                       title=' '.join(os.path.basename(c) for c in cmd[:2]))
    mp.start()
    try:
        status = proc.wait()
    finally:
        mp.stop()
    return status


if __name__ == '__main__':
    sys.exit(main())
