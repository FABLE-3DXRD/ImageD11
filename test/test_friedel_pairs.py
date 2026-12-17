"""
Friedel pair matching on a simulated scanning-3DXRD peaks_2d (cf_2d) table.

Forward model: point grains off the rotation axis, a beam of finite width,
dty steps symmetric about y0 = 0 and omega frames over 360 degrees. Each
reflection is recorded once per dty row where the grain is in the beam (not
merged over y), on the omega frame containing it. The detector position uses
the true grain position; the geometry is then computed as for measured data
(grain assumed on the axis), so pairs carry realistic g and eta residuals.

Truth: a vertical (omega) pair is -hkl at eta -> 180 - eta, a diagonal (eta)
pair is -hkl at eta -> 180 + eta and a horizontal pair is the same hkl at
eta -> -eta (true eta of the ray, from the forward model).
"""
from __future__ import print_function, division
import os
import sys
import shutil
import tempfile
import logging

import numpy as np
import pytest

from ImageD11 import transform, columnfile, parameters
from ImageD11.sinograms import dataset
from ImageD11 import friedel_pairs as fp

YSTEP = 5.0         # micron
NY = 81             # dty = -200 .. 200
OSTEP = 0.25        # degree
NO = 1440           # 360 degrees
HALF_BEAM = 6.0     # micron: a grain is seen on 2 or 3 dty rows

PARS = dict(distance=150000., y_center=1024., z_center=1024., y_size=75.,
            z_size=75., tilt_x=0., tilt_y=0., tilt_z=0., o11=1, o12=0,
            o21=0, o22=-1, wavelength=0.2846, wedge=0., chi=0., t_x=0.,
            t_y=0., t_z=0., omegasign=1.)
DETECTOR = {k: v for k, v in PARS.items() if k not in ('t_x', 't_y', 't_z')}


def _wrap(a):
    return (a + 180.0) % 360.0 - 180.0


def _fcc_hkls(dsmax, a):
    r = np.arange(-6, 7)
    h = np.array(np.meshgrid(r, r, r, indexing='ij')).reshape(3, -1)
    par = h % 2
    fcc = (par[0] == par[1]) & (par[1] == par[2])
    ds = np.sqrt((h * h).sum(axis=0)) / a
    return h[:, fcc & (ds > 0) & (ds < dsmax)]


def simulate_cf2d(seed=42, ngrains=5, a=4.05, dsmax=1.6):
    rng = np.random.RandomState(seed)
    hkl = _fcc_hkls(dsmax, a)
    cols = {k: [] for k in ('sc', 'fc', 'omega', 'dty', 'sum_intensity',
                            'h', 'k', 'l', 'grain', 'eta_true',
                            'sx_true', 'sy_true')}
    ygrid = (np.arange(NY) - NY // 2) * YSTEP
    for gid in range(ngrains):
        U = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        g = np.dot(U / a, hkl)
        sx, sy = rng.uniform(-120, 120, 2)
        Ihkl = 1e4 * np.exp(rng.normal(scale=1.0, size=hkl.shape[1]))
        # Friedel's law: I(hkl) == I(-hkl)
        key = [tuple(sorted([tuple(v), tuple(-v)])) for v in hkl.T]
        first = {}
        for i, k in enumerate(key):
            Ihkl[i] = first.setdefault(k, Ihkl[i])
        tth, etas, omegas = transform.uncompute_g_vectors(g, PARS['wavelength'])
        for eta, om in zip(etas, omegas):
            ok = np.isfinite(om) & np.isfinite(eta) & (np.abs(eta) > 1)
            ok &= (np.abs(np.abs(eta) - 180) > 1)
            w = om[ok] % 360
            wf = (np.floor(w / OSTEP) + 0.5) * OSTEP     # frame centre
            sw, cw = np.sin(np.radians(w)), np.cos(np.radians(w))
            lx = sx * cw - sy * sw
            dty_c = -sx * sw - sy * cw                   # y0 = 0
            for yi, dty in enumerate(ygrid):
                ly = dty - dty_c
                inb = np.abs(ly) < HALF_BEAM
                if not inb.any():
                    continue
                n = inb.sum()
                # ray from the grain position; translations must be scalars
                fc, sc = np.array([transform.compute_xyz_from_tth_eta(
                    np.array([t2]), np.array([e]), np.zeros(1),
                    t_x=x, t_y=y, t_z=0., **DETECTOR)
                    for t2, e, x, y in zip(tth[ok][inb], eta[ok][inb],
                                           lx[inb], ly[inb])])[:, :, 0].T
                prof = np.exp(-0.5 * (ly[inb] / (HALF_BEAM / 2)) ** 2)
                cols['sc'].append(sc + rng.normal(scale=0.1, size=n))
                cols['fc'].append(fc + rng.normal(scale=0.1, size=n))
                cols['omega'].append(wf[inb])
                cols['dty'].append(np.full(n, dty))
                cols['sum_intensity'].append(
                    Ihkl[ok][inb] * prof * rng.uniform(0.9, 1.1, n))
                for j, c in enumerate('hkl'):
                    cols[c].append(hkl[j][ok][inb])
                cols['grain'].append(np.full(n, gid))
                cols['sx_true'].append(np.full(n, sx))
                cols['sy_true'].append(np.full(n, sy))
                cols['eta_true'].append(eta[ok][inb])
    d = {k: np.concatenate(v) for k, v in cols.items()}
    on = (d['sc'] > 0) & (d['sc'] < 2048) & (d['fc'] > 0) & (d['fc'] < 2048)
    cf = columnfile.colfile_from_dict({k: v[on] for k, v in d.items()})
    cf.parameters = parameters.parameters(**PARS)
    cf.updateGeometry()
    return cf


def make_dataset(folder):
    ds = dataset.DataSet(dataroot=folder, analysisroot=folder,
                         sample='sim', dset='friedel')
    ygrid = (np.arange(NY) - NY // 2) * YSTEP
    ds.dty = np.repeat(ygrid[:, None], NO, axis=1)
    ds.omega = np.repeat(((np.arange(NO) + 0.5) * OSTEP)[None, :], NY, axis=0)
    ds.shape = ds.dty.shape
    ds.guessbins()
    return ds


EXPECTED = {   # pair_type -> (same hkl?, partner true eta from eta)
    'omega': (False, lambda e: 180 - e),
    'eta': (False, lambda e: 180 + e),
    'horizontal': (True, lambda e: -e),
}


def pair_quality(cf, pair_type):
    """(n_correct, n_wrong) pairs against the forward-model truth."""
    same, f = EXPECTED[pair_type]
    i1, i2 = fp.get_pairs(cf, pair_type)
    s = 1 if same else -1
    hkl_ok = ((cf.h[i1] == s * cf.h[i2]) & (cf.k[i1] == s * cf.k[i2]) &
              (cf.l[i1] == s * cf.l[i2]) & (cf.grain[i1] == cf.grain[i2]))
    eta_ok = np.abs(_wrap(cf.eta_true[i2] - f(cf.eta_true[i1]))) < 0.5
    good = hkl_ok & eta_ok
    return int(good.sum()), int((~good).sum())


def n_possible(cf, pair_type):
    """Rows whose true partner reflection is also present (upper bound)."""
    same, f = EXPECTED[pair_type]
    s = 1 if same else -1
    have = set(zip(cf.grain, cf.h, cf.k, cf.l, np.round(_wrap(cf.eta_true), 3)))
    want = zip(cf.grain, s * cf.h, s * cf.k, s * cf.l,
               np.round(_wrap(f(cf.eta_true)), 3))
    return sum(w in have for w in want)


@pytest.fixture(scope='module')
def sim():
    return simulate_cf2d()


@pytest.fixture
def folder():
    d = tempfile.mkdtemp()
    yield d
    shutil.rmtree(d)


def _quiet(func, *args, **kwds):
    logging.getLogger('ImageD11').setLevel(logging.WARNING)
    stdout = sys.stdout
    sys.stdout = open(os.devnull, 'w')
    try:
        return func(*args, **kwds)
    finally:
        sys.stdout.close()
        sys.stdout = stdout


def _indexer(cf, ds):
    fpi = fp.FriedelPairIndexer(cf, ds, tol_gv=0.02, tol_eta=0.5)
    fpi.logger.setLevel(logging.WARNING)
    return fpi


@pytest.mark.parametrize('pair_type', sorted(EXPECTED))
def test_global(sim, folder, pair_type):
    cf = sim.copy()
    fpi = _indexer(cf, make_dataset(folder))
    _quiet(fpi.match_friedel_pairs, pair_type=pair_type, doplot=False)
    good, wrong = pair_quality(cf, pair_type)
    npos = n_possible(cf, pair_type)
    print(pair_type, 'global', good, wrong, npos // 2)
    assert wrong == 0
    assert good > 0.85 * npos / 2


def test_autoscale(sim, folder):
    # unbalanced tolerances (loose angle, tight norm): ranking by tolerance
    # units picks wrong omega mates; scaling by the pilot dispersion does not
    res = {}
    for auto in (False, True):
        cf = sim.copy()
        fpi = fp.FriedelPairIndexer(cf, make_dataset(folder), tol_eta=0.5,
                                    tol_ang_g=3.0, tol_dg_rel=0.003,
                                    autoscale=auto)
        fpi.logger.setLevel(logging.WARNING)
        _quiet(fpi.match_friedel_pairs, pair_type='omega', doplot=False)
        res[auto] = pair_quality(cf, 'omega')
        if auto:
            assert fpi.scales['ang_g'] < 3.0
    print('autoscale', res)
    assert res[False][1] > 0
    assert res[True][1] == 0
    assert res[True][0] >= res[False][0]


CHUNKS = [('omega', 'scans'),
          ('omega', 'frames'),
          ('eta', 'eta_bins'),
          ('horizontal', 'minus_eta_bins')]


@pytest.mark.parametrize('pair_type,chunk_type', CHUNKS)
def test_chunks(sim, folder, pair_type, chunk_type):
    cf = sim.copy()
    fpi = _indexer(cf, make_dataset(folder))
    _quiet(fpi.match_friedel_pairs_by_chunks, chunk_type=chunk_type,
           n_eta_bins=360, n_workers=1, doplot=False)
    good, wrong = pair_quality(cf, pair_type)
    npos = n_possible(cf, pair_type)
    print(pair_type, chunk_type, good, wrong, npos // 2)
    assert wrong == 0
    if pair_type == 'omega':
        # same chord seen from both sides: dty2 = 2 y0 - dty1 (y0 = 0)
        i1, i2 = fp.get_pairs(cf, pair_type)
        assert np.all(np.abs(cf.dty[i1] + cf.dty[i2]) < YSTEP / 2)
    assert good > 0.85 * npos / 2


def test_greedy_match():
    # edges by increasing distance: (4,4) (1,0) (2,3) accepted; (0,0) and
    # (2,2) rejected (peaks taken); (3,2) then (0,1) accepted.
    entries = [(0, 0, 1.0), (1, 0, 0.5), (0, 1, 2.0), (2, 2, 1.0),
               (3, 2, 1.0), (2, 3, 0.5), (4, 4, 0.0)]
    r, c, d = [np.array(x) for x in zip(*entries)]
    rows, cols = fp._greedy_match(r, c, d)
    assert sorted(zip(rows.tolist(), cols.tolist())) == \
        [(0, 1), (1, 0), (2, 3), (3, 2), (4, 4)]
    # same result as the sequential loop, with many ties
    rng = np.random.RandomState(0)
    for _ in range(20):
        e = np.unique(rng.randint(0, 200, (1500, 2)), axis=0)
        r, c = e[:, 0], e[:, 1]
        d = rng.randint(0, 30, len(r)).astype(float)
        used_r, used_c, ref = set(), set(), set()
        for i in np.lexsort((c, r, d)):
            if r[i] not in used_r and c[i] not in used_c:
                used_r.add(r[i]); used_c.add(c[i]); ref.add((r[i], c[i]))
        rows, cols = fp._greedy_match(r, c, d)
        assert set(zip(rows, cols)) == ref


LOCATE = {'omega': fp.locate_pairs_parallax,
          'eta': fp.locate_pairs_dty_omega,
          'horizontal': fp.locate_pairs_dty_omega}


@pytest.mark.parametrize('pair_type', sorted(LOCATE))
def test_locate_pairs(sim, folder, pair_type):
    # relocated (sx, sy) must match the forward-model grain positions
    cf = sim.copy()
    ds = make_dataset(folder)
    ds.y0 = 0.0
    fpi = _indexer(cf, ds)
    _quiet(fpi.match_friedel_pairs, pair_type=pair_type, doplot=False)
    i1, i2 = fp.get_pairs(cf, pair_type)
    sx, sy = LOCATE[pair_type](cf, (i1, i2), ds=ds, y0=0.0)
    assert len(i1) > 0
    # single pairs are noisy (pixel noise, dty steps): check the per-grain
    # median, which a sign or frame error moves by twice the grain position
    for g in np.unique(cf.grain[i1]):
        m = cf.grain[i1] == g
        dx = np.median(sx[i1][m] - cf.sx_true[i1][m])
        dy = np.median(sy[i1][m] - cf.sy_true[i1][m])
        print(pair_type, 'grain', g, 'median offset', dx, dy)
        assert abs(dx) < YSTEP and abs(dy) < YSTEP


def _quadruplet_ok(cf, q):
    """bool (M,): the 4 peaks are [p, omega, eta, horizontal mate of p]"""
    h = np.stack([cf.h, cf.k, cf.l], axis=1)
    ok = (cf.grain[q] == cf.grain[q[:, :1]]).all(axis=1)
    for c, s in ((1, -1), (2, -1), (3, 1)):
        ok &= (h[q[:, c]] == s * h[q[:, 0]]).all(axis=1)
    e = cf.eta_true
    for c, pt in ((1, 'omega'), (2, 'eta'), (3, 'horizontal')):
        ok &= np.abs(_wrap(e[q[:, c]] - EXPECTED[pt][1](e[q[:, 0]]))) < 0.5
    return ok


def test_quadruplets(sim, folder):
    cf = sim.copy()
    fpi = _indexer(cf, make_dataset(folder))
    for pt in ('omega', 'eta'):
        _quiet(fpi.match_friedel_pairs, pair_type=pt, doplot=False)
    q2 = fpi.match_quadruplets()
    _quiet(fpi.match_friedel_pairs, pair_type='horizontal', doplot=False)
    q3 = fpi.match_quadruplets()
    print('quadruplets: omega + eta', len(q2), ', all types', len(q3))
    assert len(q2) > 0 and _quadruplet_ok(cf, q2).all()
    assert len(q3) > len(q2) and _quadruplet_ok(cf, q3).all()
    # disjoint, and each quadruplet_id written 4 times on its peaks
    assert len(np.unique(q3)) == q3.size
    qid = cf.quadruplet_id
    assert (qid[q3] == np.arange(len(q3))[:, None]).all()
    assert (qid > -1).sum() == q3.size


def test_optimal_match():
    # greedy takes (0,0) first and leaves row 1 unpaired; the optimal
    # assignment pairs both rows. (2,2) is a single-edge component.
    r = np.array([0, 0, 1, 2])
    c = np.array([0, 1, 0, 2])
    d = np.array([1.0, 1.1, 1.05, 0.3])
    rows, cols = fp._greedy_match(r, c, d)
    assert sorted(zip(rows.tolist(), cols.tolist())) == [(0, 0), (2, 2)]
    rows, cols, n_fallback = fp._optimal_match(r, c, d)
    assert sorted(zip(rows.tolist(), cols.tolist())) == [(0, 1), (1, 0), (2, 2)]
    assert n_fallback == 0
    # the 4-peak group exceeds max_component_size=3: greedy fallback
    rows, cols, n_fallback = fp._optimal_match(r, c, d, max_component_size=3)
    assert sorted(zip(rows.tolist(), cols.tolist())) == [(0, 0), (2, 2)]
    assert n_fallback == 1
@pytest.mark.parametrize('use_dty', [True, False])
def test_locate_quadruplets(sim, folder, use_dty):
    # use_dty=False: rays only, as for box beam
    cf = sim.copy()
    ds = make_dataset(folder)
    ds.y0 = 0.0
    fpi = _indexer(cf, ds)
    for pt in ('omega', 'eta', 'horizontal'):
        _quiet(fpi.match_friedel_pairs, pair_type=pt, doplot=False)
    q = fpi.match_quadruplets()
    t, resid = fp.locate_quadruplets(cf, q, ds=ds, use_dty=use_dty)
    assert len(q) > 0 and np.isfinite(t).all() and np.isfinite(resid).all()
    assert np.allclose(cf.sx[q], t[:, :1]) and np.allclose(cf.sz[q], t[:, 2:])
    g = cf.grain[q[:, 0]]
    for k in np.unique(g):
        m = g == k
        dx = np.median(t[m, 0] - cf.sx_true[q[m, 0]])
        dy = np.median(t[m, 1] - cf.sy_true[q[m, 0]])
        print('quadruplets', use_dty, 'grain', k, 'median offset', dx, dy)
        assert abs(dx) < YSTEP / 2 and abs(dy) < YSTEP / 2
        assert abs(np.median(t[m, 2])) < YSTEP / 2    # grains at z = 0


@pytest.mark.parametrize('pair_type', sorted(EXPECTED))
def test_update_geometry_fpairs(sim, folder, pair_type):
    # corrected d* must be closer to the truth |hkl|/a than the raw one
    cf = sim.copy()
    ds = make_dataset(folder)
    ds.y0 = 0.0
    fpi = _indexer(cf, ds)
    _quiet(fpi.match_friedel_pairs, pair_type=pair_type, doplot=False,
           drop_unpaired=False)
    paired = cf.getcolumn(pair_type + '_pair_id') >= 0
    ds_true = np.sqrt(cf.h ** 2 + cf.k ** 2 + cf.l ** 2) / 4.05
    raw = np.abs(cf.ds - ds_true) / ds_true
    used, resid = cf.updateGeometry_fpairs(ds=ds, dty_unit=1.)
    assert used == pair_type
    assert np.isfinite(resid[paired]).all() and np.isnan(resid[~paired]).all()
    new = np.abs(cf.ds - ds_true) / ds_true
    print(pair_type, 'median |dd/d|', np.median(raw[paired]),
          '->', np.median(new[paired]))
    assert np.median(new[paired]) < 0.3 * np.median(raw[paired])
    # unpaired peaks keep the raw geometry, sx/sy only on the pairs
    assert np.allclose(new[~paired], raw[~paired])
    assert np.isfinite(cf.sx[paired]).all() and np.isnan(cf.sx[~paired]).all()
    with pytest.raises(ValueError):
        fp.update_geometry_fpairs(cf, ds, pair_type='quadruplet')


def test_update_geometry_quadruplets(sim, folder):
    # quadruplet order rebuilt from cf; d* closer to the truth; sx, sy, sz
    cf = sim.copy()
    ds = make_dataset(folder)
    ds.y0 = 0.0
    fpi = _indexer(cf, ds)
    for pt in ('omega', 'eta', 'horizontal'):
        _quiet(fpi.match_friedel_pairs, pair_type=pt, doplot=False)
    q = fpi.match_quadruplets()
    assert np.array_equal(fp.get_quadruplets(cf), q)
    m = cf.quadruplet_id >= 0
    ds_true = np.sqrt(cf.h ** 2 + cf.k ** 2 + cf.l ** 2) / 4.05
    raw = np.abs(cf.ds - ds_true) / ds_true
    used, resid = fp.update_geometry_fpairs(cf, ds, pair_type='quadruplets',
                                            dty_unit=1.)
    assert used == 'quadruplets'
    assert np.isfinite(resid[m]).all() and np.isnan(resid[~m]).all()
    new = np.abs(cf.ds - ds_true) / ds_true
    print('quadruplets median |dd/d|', np.median(raw[m]), '->',
          np.median(new[m]))
    assert np.median(new[m]) < 0.3 * np.median(raw[m])
    assert np.allclose(new[~m], raw[~m])
    assert np.isfinite(cf.sz[m]).all() and np.isnan(cf.sx[~m]).all()


def test_chunks_keep_row_order(sim, folder):
    # chunk pairing does not reorder cf, and the row orders of the chunks
    # are computed once: omega -> eta -> omega gives the same omega pairs
    cf = sim.copy()
    uid = np.arange(cf.nrows)
    cf.addcolumn(uid.copy(), 'uid')
    fpi = _indexer(cf, make_dataset(folder))
    res = []
    for chunk_type in ('scans', 'eta_bins', 'scans'):
        _quiet(fpi.match_friedel_pairs_by_chunks, chunk_type=chunk_type,
               n_workers=1, doplot=False)
        assert np.all(cf.uid == uid)
        if chunk_type == 'scans':
            res.append(cf.omega_pair_id.copy())
    assert sorted(fpi.PeakSubsets._orders) == ['dty_omega', 'eta']
    assert np.all(res[0] == res[1])
    good, wrong = pair_quality(cf, 'eta')
    assert wrong == 0 and good > 0


def test_chunks_max_time(sim, folder):
    # max_time = 0: every chunk is skipped, no pair, cf unchanged otherwise
    cf = sim.copy()
    fpi = _indexer(cf, make_dataset(folder))
    _quiet(fpi.match_friedel_pairs_by_chunks, chunk_type='eta_bins',
           n_workers=1, doplot=False, max_time=0.)
    assert (cf.eta_pair_id >= 0).sum() == 0
    assert all(o['skipped'] for o in fpi.outputs)
