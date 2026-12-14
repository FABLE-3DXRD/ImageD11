"""
Helpers for the notebook fit_geometry_fpairs.ipynb: refine the detector
geometry (parameter file) and y0 of a scanning-3DXRD dataset with Friedel
pairs.

Model
-----
For each pair, the source position is computed from the current geometry,
then the g-vectors of the two peaks are computed from that source. For a
true pair and the right geometry:
    omega and eta pairs:  g_1 + g_2 = 0      (hkl and -hkl)
    horizontal pairs:     g_1 - g_2 = 0      (same hkl)
The residual of a pair is this 3-vector divided by |g| (about an angle in
radians). The geometry is refined by least squares on the residuals of all
pairs (scipy.optimize.least_squares, robust loss), which fits all the
parameters at once and gives their uncertainties and correlations.

Source of each pair (scanning-3DXRD, beam along x through the lab origin):
    eta, horizontal : from dty and omega (locate_pairs_dty_omega): depends on
                      y0 only, not on the detector
    omega           : from the 2theta parallax (locate_pairs_parallax):
                      depends on the detector, not on y0
The source of peak i is at lab (lx_i, 0, 0), lx = sx cos(w) - sy sin(w),
w = omega * omegasign.

Sensitivities (see reports/relocation_real_data.md):
    omega pairs      : z_center, tilt_y (up/down symmetry of the two spots)
    eta pairs        : y_center, z_center (point symmetry), y0 weakly
    horizontal pairs : y_center (left/right symmetry), y0 strongly
"""
from __future__ import print_function, division

import os
import json

import numpy as np

from ImageD11 import transform, parameters
from ImageD11 import friedel_pairs as fp

# parameters that can be refined, and their typical scale (one unit of the
# scaled fit variable): pixel for the centre, radian for the tilts, dty unit
# for y0. distance, wavelength, wedge and chi come from the calibrant and are
# never refined here. The beam is at lab z = 0 by convention.
PARAM_SCALES = {
    'y_center': 1.,
    'z_center': 1.,
    'tilt_x': 1e-3,
    'tilt_y': 1e-3,
    'tilt_z': 1e-3,
    'y0': 1.,
}

PAIR_TYPES = ('omega', 'eta', 'horizontal')


# --------------------------------------------------------------------------
#  Setup helpers
# --------------------------------------------------------------------------
def guess_tol_dg_rel(ds, pars, y0, dty_unit, margin=1.5, floor=1e-3):
    """
    Relative tolerance on |g| for pairing: two peaks of a pair are seen
    from sources up to 2 R apart along the beam (R: largest |dty - y0|, the
    sample radius), which changes 2theta, hence |g|, by about 2 R / L.

    Returns max(margin * 2 R / L, floor).
    """
    R = np.max(np.abs(np.asarray(ds.ybincens) - y0)) * dty_unit
    return max(margin * 2. * R / pars.get('distance'), floor)


def is_half_acquisition(cf):
    """
    True for a 180 deg omega range (same test as friedel_pairs.PeakSubsets):
    no omega pairs (they are 180 deg apart) and no quadruplets.
    """
    return bool(cf.omega.max() - cf.omega.min() < 181)


def scan_intensity(cf, ds):
    """ total intensity of the peaks of each dty scan (ds.ybincens order) """
    edges = np.asarray(ds.ybinedges)
    yi = np.clip(np.searchsorted(edges, cf.dty) - 1, 0, len(edges) - 2)
    return np.bincount(yi, cf.sum_intensity, minlength=len(edges) - 1)


def fit_y0_dty_symmetry(cf, ds, y0_guess, half_range=None, n_steps=401,
                        doplot=True):
    """
    y0 from the symmetry of the scans (360 deg acquisition): mirror scans
    y0 + d and y0 - d see the same diffraction (omega pairs), so they have
    the same total intensity. For each trial y0, the intensity profile I(dty)
    is interpolated at y0 + d and y0 - d (d on the dty step grid), and the
    loss is
        mean_d [ (I(y0 + d) - I(y0 - d)) / (I(y0 + d) + I(y0 - d)) ]^2
    over the d where both sides are inside the scanned range.
    For a 180 deg acquisition, mirror scans no longer see the same
    reflections; the profile is only symmetric for a roughly cylindrical
    sample (I(dty) ~ chord length), so this y0 is approximate.

    half_range : trial y0 within y0_guess +- half_range (default: a quarter
                 of the dty range, so that a y0_guess far off is still found)
    Returns y0 (minimum of the loss, refined by a parabola), and the
    (trial y0, loss) arrays.
    """
    y = np.asarray(ds.ybincens, dtype=float)
    I = scan_intensity(cf, ds)
    real = getattr(ds, 'ybin_real_mask', None)    # drop the bins padded by correct_bins_for_half_scan
    if real is not None and len(real) == len(y):
        y, I = y[real], I[real]
    step = np.median(np.diff(y))
    n_min = max(3, len(y) // 8)                    # trials with too few mirror scans are ignored
    if half_range is None:
        half_range = 0.25 * (y[-1] - y[0])
    trials = y0_guess + np.linspace(-half_range, half_range, n_steps)
    d = np.arange(1, len(y)) * step
    loss = np.full(len(trials), np.nan)
    for k, t in enumerate(trials):
        dd = d[(t + d <= y[-1]) & (t - d >= y[0])]
        if len(dd) < n_min:
            continue
        hi = np.interp(t + dd, y, I)
        lo = np.interp(t - dd, y, I)
        s = hi + lo
        ok = s > 0
        loss[k] = np.mean(((hi[ok] - lo[ok]) / s[ok]) ** 2)
    k = np.nanargmin(loss)
    y0 = trials[k]
    if 0 < k < len(trials) - 1:      # parabola through the 3 lowest points
        a, b, c = loss[k - 1], loss[k], loss[k + 1]
        den = a - 2 * b + c
        if den > 0:
            y0 = trials[k] + 0.5 * (a - c) / den * (trials[1] - trials[0])
    if doplot:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(12, 4), layout='constrained')
        ax[0].plot(trials, loss, '-')
        ax[0].axvline(y0_guess, color='k', ls=':', label='start %.3f' % y0_guess)
        ax[0].axvline(y0, color='r', ls='--', label='fit %.3f' % y0)
        ax[0].set(xlabel='trial y0', ylabel='symmetry loss', yscale='log',
                  title='y0 from mirror scan intensities')
        ax[0].legend()
        ax[1].plot(y - y0, I, '.-', label='I(dty)')
        ax[1].plot(-(y - y0), I, '.-', label='mirrored about y0')
        ax[1].set(xlabel='dty - y0 (fitted)', ylabel='total intensity per scan')
        ax[1].legend()
    return y0, trials, loss


def fit_y0_quadruplets(cf, quads, y0_guess, n_iter=5, clip=3.):
    """
    y0 from the quadruplets, with dty and omega only (independent of the
    detector geometry). The 4 peaks of a quadruplet come from the same
    source. Each of its 2 eta pairs and 2 horizontal pairs locates it with
    the dty system:
        (sin w_i, cos w_i).s = y0 - dty_i   ->   s_k(y0) = a_k + y0 * v_k
    which is affine in y0. v_k is small for eta pairs and large for
    horizontal pairs (~1/sin(domega/2 - 90)), so a wrong y0 moves the 4
    estimates apart. y0 minimises the scatter of the 4 estimates about
    their mean, over all quadruplets: a linear least-squares problem.
    Quadruplets with a scatter above clip x the median are dropped, and the
    fit repeated (n_iter times).

    quads : (M, 4) array from FriedelPairIndexer.match_quadruplets(), columns
            [p, omega mate, eta mate, horizontal mate]
    Returns y0, sigma(y0), number of quadruplets used, and the scatter of
    each quadruplet (dty units, NaN where not located) at the fitted y0.
    """
    q = np.asarray(quads)
    w = np.radians(cf.omega[q] * float(cf.parameters.get('omegasign')))
    sw, cw = np.sin(w), np.cos(w)
    dty = cf.dty[q]
    # peaks (0, 2), (1, 3): eta pairs; (0, 3), (1, 2): horizontal pairs
    A, V = [], []
    for i, j in ((0, 2), (1, 3), (0, 3), (1, 2)):
        det = sw[:, i] * cw[:, j] - cw[:, i] * sw[:, j]
        det = np.where(np.abs(det) > 0.05, det, np.nan)
        # s = M^-1 (y0 - dty): a = -M^-1 dty, v = M^-1 (1, 1)
        ax = (-dty[:, i] * cw[:, j] + cw[:, i] * dty[:, j]) / det
        ay = (-sw[:, i] * dty[:, j] + dty[:, i] * sw[:, j]) / det
        vx = (cw[:, j] - cw[:, i]) / det
        vy = (sw[:, i] - sw[:, j]) / det
        A.append(np.stack((ax, ay), axis=1))
        V.append(np.stack((vx, vy), axis=1))
    A, V = np.stack(A, axis=1), np.stack(V, axis=1)        # (M, 4, 2)
    ok = np.isfinite(A).all(axis=(1, 2)) & np.isfinite(V).all(axis=(1, 2))
    # deviations from the quadruplet mean: a' + y0 v'
    Ad = A - A.mean(axis=1)[:, None]
    Vd = V - V.mean(axis=1)[:, None]

    def scatter(y0):
        d = Ad + y0 * Vd
        return np.sqrt((d * d).sum(axis=2).mean(axis=1))

    use = ok.copy()
    y0 = y0_guess
    for _ in range(n_iter):
        a, v = Ad[use].ravel(), Vd[use].ravel()
        y0 = -np.dot(a, v) / np.dot(v, v)
        sc = scatter(y0)
        use = ok & (sc < clip * np.median(sc[ok]))
    a, v = Ad[use].ravel(), Vd[use].ravel()
    y0 = -np.dot(a, v) / np.dot(v, v)
    res = a + y0 * v
    sigma = np.sqrt(np.dot(res, res) / max(len(res) - 1, 1) / np.dot(v, v))
    sc = np.where(ok, scatter(y0), np.nan)
    return y0, sigma, int(use.sum()), sc


def fit_y0_sharpness(cf, ds, y0_guess, pair_type='eta', half_range=None, bin_size=None,
                     n_coarse=41, n_fine=41, n_shifts=3, max_pairs=200000, seed=0,
                     doplot=True):
    """
    y0 from the sharpness of the source map of one pair type (eta pairs by
    default), as the rotation centre in tomography. The source of a pair
    located from dty and omega moves by about dy0 when y0 is off by dy0, in a
    direction that turns with omega: a wrong y0 blurs each point of the map
    into an arc of radius ~dy0. y0 is the minimum of the map entropy
    (see sharpness), searched on a coarse grid (y0_guess +- half_range),
    then on a fine grid (+- 2 coarse steps around the best one), refined by a
    parabola through the 5 lowest points.
    Independent of the detector geometry (dty and omega only); works for
    180 deg acquisitions (no quadruplets needed).

    half_range : default the larger of 5 dty steps and 10 % of the dty range
    bin_size   : map bins, default a quarter of the dty step
    n_shifts   : the entropy is averaged over n_shifts^2 grids shifted by
                 bin_size / n_shifts (smooths the binning noise)
    max_pairs  : random subset of the pairs (time)
    Returns y0, and the (trial y0, entropy) arrays of the fine grid.
    """
    i1, i2 = fp.get_pairs(cf, pair_type)
    if len(i1) > max_pairs:
        keep = np.sort(np.random.RandomState(seed).choice(len(i1), max_pairs, replace=False))
        i1, i2 = i1[keep], i2[keep]
    yc = np.asarray(ds.ybincens, dtype=float)
    ystep = float(np.median(np.diff(yc)))
    if half_range is None:
        half_range = max(5 * ystep, 0.1 * (yc.max() - yc.min()))
    if bin_size is None:
        bin_size = ystep / 4.
    r = np.max(np.abs(yc - y0_guess)) + half_range + 2 * bin_size
    n = int(np.ceil(r / bin_size))
    bins = np.arange(-n, n + 1) * bin_size
    shifts = np.arange(n_shifts) * bin_size / n_shifts

    def entropy(y0):
        # mean over n_shifts x n_shifts shifted grids: less binning noise
        sx, sy = fp.locate_pairs_dty_omega(cf, (i1, i2), ds, y0=y0)
        sx, sy = sx[i1], sy[i1]
        return np.mean([sharpness(sx + dx, sy + dy, bins)['entropy'] for dx in shifts for dy in shifts])

    tc = y0_guess + np.linspace(-half_range, half_range, n_coarse)
    ec = np.array([entropy(t) for t in tc])
    step = tc[1] - tc[0]
    tbest = tc[np.nanargmin(ec)]
    tf = tbest + np.linspace(-2 * step, 2 * step, n_fine)
    ef = np.array([entropy(t) for t in tf])
    k = int(np.nanargmin(ef))
    y0 = tf[k]
    sel = slice(max(k - 2, 0), min(k + 3, len(tf)))
    if sel.stop - sel.start == 5:
        a, b, c = np.polyfit(tf[sel], ef[sel], 2)
        if a > 0 and abs(-b / (2 * a) - y0) < 2 * (tf[1] - tf[0]):
            y0 = -b / (2 * a)
    if doplot:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(12, 4))
        ax[0].plot(tc, ec, '.-')
        ax[0].axvline(y0_guess, color='k', ls=':', label='start %.3f' % y0_guess)
        ax[0].axvline(y0, color='r', ls='--', label='fit %.4f' % y0)
        ax[0].set(xlabel='trial y0', ylabel='entropy (lower = sharper)',
                  title='%s pair map, coarse' % pair_type)
        ax[0].legend()
        ax[1].plot(tf, ef, '.-')
        ax[1].axvline(y0, color='r', ls='--')
        ax[1].set(xlabel='trial y0', ylabel='entropy', title='fine')
        fig.tight_layout()
    return y0, tf, ef


def pair_summary(cf, pair_types=PAIR_TYPES):
    """ number of pairs (quadruplets) and fraction of paired peaks / intensity, per pair type """
    I = cf.sum_intensity
    print('{:<12s} {:>10s} {:>14s} {:>17s}'.format('pair type', 'number', 'peaks paired', 'intensity paired'))
    rows = [(pt, pt + '_pair_id', 2) for pt in pair_types] + [('quadruplets', 'quadruplet_id', 4)]
    for name, col, n in rows:
        if col not in cf.titles:
            continue
        m = cf.getcolumn(col) >= 0
        print('{:<12s} {:>10d} {:>13.1f}% {:>16.1f}%'.format(
            name, m.sum() // n, 100. * m.mean(), 100. * I[m].sum() / I.sum()))


# --------------------------------------------------------------------------
#  Pair residual model
# --------------------------------------------------------------------------
def _detector_columns(cf):
    if 'sc' in cf.titles and 'fc' in cf.titles:
        return cf.sc, cf.fc
    if 'xc' in cf.titles and 'yc' in cf.titles:
        return cf.xc, cf.yc
    raise ValueError('columnfile misses sc/fc or xc/yc')


def intensity_mask(cf, quantiles):
    """
    bool (cf.nrows,): sum_intensity between the given quantiles (lo, hi) of
    all the peaks, e.g. (0.05, 0.99) drops the 5 % weakest peaks (poorly
    defined centroids) and the 1 % strongest (merged over a wide dty-omega
    range). None or (0, 1): all peaks.
    """
    if quantiles is None or tuple(quantiles) == (0, 1):
        return np.ones(cf.nrows, bool)
    lo, hi = np.quantile(cf.sum_intensity, quantiles)
    return (cf.sum_intensity >= lo) & (cf.sum_intensity <= hi)


class PairData(object):
    """
    detector positions, omega and dty of the two peaks of the pairs of one
    type. Pairs are kept if both peaks are in peak_mask (bool, cf.nrows),
    then max_pairs of them are drawn at random.
    """

    def __init__(self, cf, pair_type, max_pairs=None, seed=0, peak_mask=None):
        i1, i2 = fp.get_pairs(cf, pair_type)
        if peak_mask is not None:
            m = peak_mask[i1] & peak_mask[i2]
            i1, i2 = i1[m], i2[m]
        if max_pairs is not None and len(i1) > max_pairs:
            keep = np.sort(np.random.RandomState(seed).choice(len(i1), max_pairs, replace=False))
            i1, i2 = i1[keep], i2[keep]
        sc, fc = _detector_columns(cf)
        idx = np.concatenate((i1, i2))
        self.pair_type = pair_type
        self.n = len(i1)
        self.i1, self.i2 = i1, i2
        self.sc, self.fc = sc[idx], fc[idx]
        self.omega = cf.omega[idx]
        self.dty = cf.dty[idx]


class GeometryFit(object):
    """
    Least-squares refinement of the geometry parameters and y0 on the
    Friedel pair residuals.

    gf = GeometryFit(cf, pars, y0, dty_unit, peak_mask=intensity_mask(cf, (0.05, 0.99)))
    gf.fit(['y_center', 'z_center', 'tilt_x', 'tilt_y', 'tilt_z'], clip=5.)
    gf.report()
    gf.pars, gf.y0     # refined values
    """

    def __init__(self, cf, pars, y0, dty_unit=1., pair_types=PAIR_TYPES,
                 max_pairs=20000, min_det=0.05, seed=0, peak_mask=None):
        self.pars = pars              # ImageD11 parameters object, updated by fit()
        self.y0 = float(y0)
        self.dty_unit = float(dty_unit)
        self.min_det = min_det
        self.data = [PairData(cf, pt, max_pairs, seed, peak_mask) for pt in pair_types
                     if pt + '_pair_id' in cf.titles]
        self.data = [d for d in self.data if d.n > 0]
        if not self.data:
            raise ValueError('no pairs found in cf for %s' % (pair_types,))
        # pairs used in the fit: source located, and not clipped (see fit)
        self.keep = [np.ones(d.n, bool) for d in self.data]
        self.result = None

    # -- parameters ---------------------------------------------------------
    def values(self, names):
        return np.array([self.y0 if n == 'y0' else float(self.pars.get(n)) for n in names])

    def _set(self, names, vals):
        for n, v in zip(names, vals):
            if n == 'y0':
                self.y0 = float(v)
            else:
                self.pars.set(n, float(v))

    # -- model ----------------------------------------------------------------
    def _pair_residuals(self, d, pdict, y0):
        """ (n, 3) residual of each pair of PairData d, NaN where the source is not found """
        comp = transform.Ctransform(pdict)
        xyz = comp.sf2xyz(d.sc, d.fc)
        n = d.n
        s = pdict.get('omegasign', 1.)
        w = np.radians(d.omega * s)
        cw, sw = np.cos(w), np.sin(w)
        o = np.zeros_like(xyz)
        ok = np.ones(n, bool)
        if d.pair_type == 'omega':
            # parallax: along-beam source from the 2theta asymmetry
            tth = comp.xyz2geometry(xyz, d.omega)[:, 0]
            t1, t2 = np.tan(np.radians(tth[:n])), np.tan(np.radians(tth[n:]))
            dx = pdict['distance'] * (t1 - t2) / (t1 + t2)
            o[:n, 0] = -dx
            o[n:, 0] = dx
        else:
            # dty system: (sin w, cos w).(sx, sy) = y0 - dty, both peaks
            b = (y0 - d.dty) * self.dty_unit
            s1, c1, s2, c2 = sw[:n], cw[:n], sw[n:], cw[n:]
            b1, b2 = b[:n], b[n:]
            det = s1 * c2 - c1 * s2
            ok = np.abs(det) >= self.min_det
            det = np.where(ok, det, np.nan)
            sx = (b1 * c2 - c1 * b2) / det
            sy = (s1 * b2 - b1 * s2) / det
            sx2, sy2 = np.concatenate((sx, sx)), np.concatenate((sy, sy))
            o[:, 0] = sx2 * cw - sy2 * sw
        g = comp.xyz2geometry(xyz - o, d.omega)[:, 3:6]
        g1, g2 = g[:n], g[n:]
        gn = np.sqrt((g1 * g1).sum(axis=1))
        r = (g1 - g2) if d.pair_type == 'horizontal' else (g1 + g2)
        r = r / gn[:, None]
        r[~ok] = np.nan
        return r

    def residuals(self, names=(), vals=()):
        """ list of (n, 3) residual arrays, one per pair type, for the given parameter values """
        pdict = dict(self.pars.parameters)
        y0 = self.y0
        for nme, v in zip(names, vals):
            if nme == 'y0':
                y0 = v
            else:
                pdict[nme] = v
        return [self._pair_residuals(d, pdict, y0) for d in self.data]

    def cost(self, names=(), vals=(), robust=True):
        """ median (robust) or rms pair residual (mrad), per pair type, as a dict """
        out = {}
        for d, r, k in zip(self.data, self.residuals(names, vals), self.keep):
            a = np.sqrt((r * r).sum(axis=1))[k]
            a = a[np.isfinite(a)]
            out[d.pair_type] = 1e3 * (np.median(a) if robust else np.sqrt(np.mean(a * a)))
        return out

    # -- fit -----------------------------------------------------------------
    def fit(self, names, clip=5., n_clip=2, loss='soft_l1', f_scale=None,
            bounds=None, verbose=0):
        """
        Refine the parameters in names (see PARAM_SCALES) on the pairs.

        clip   : after each fit, pairs whose residual |r| is above
                 median + clip x 1.4826 MAD (per pair type) are dropped and
                 the fit is repeated, n_clip times. None: no clipping.
        f_scale: residual (radian) above which the robust loss treats a pair
                 as an outlier; default 3 x the median pair residual at the
                 start.
        bounds : dict name -> (lo, hi) in physical units.
        Updates self.pars / self.y0 and self.keep, keeps the result in
        self.result.
        """
        bad = [n for n in names if n not in PARAM_SCALES]
        if bad:
            raise ValueError('cannot refine %s: only %s (distance, wavelength, '
                             'wedge and chi come from the calibrant)'
                             % (bad, sorted(PARAM_SCALES)))
        p_start = self.values(names)
        self.keep = [np.isfinite(r).all(axis=1) for r in self.residuals()]
        cost_start = self.cost()
        for i in range(n_clip + 1 if clip is not None else 1):
            self._fit(names, loss, f_scale, bounds, verbose)
            if clip is None or i == n_clip:
                break
            for j, r in enumerate(self.residuals()):
                a = np.sqrt((r * r).sum(axis=1))
                med = np.nanmedian(a[self.keep[j]])
                mad = np.nanmedian(np.abs(a[self.keep[j]] - med))
                self.keep[j] = np.isfinite(a) & (a <= med + clip * 1.4826 * mad)
        self.result['start'] = p_start
        self.result['cost_start'] = cost_start
        self.result['cost_end'] = self.cost()
        self.result['kept'] = dict((d.pair_type, (int(k.sum()), d.n))
                                   for d, k in zip(self.data, self.keep))
        return self.result

    def _fit(self, names, loss, f_scale, bounds, verbose):
        from scipy.optimize import least_squares
        names = list(names)
        p0 = self.values(names)
        scale = np.array([PARAM_SCALES[n] for n in names])
        keep = self.keep

        def fun(x):
            res = self.residuals(names, p0 + x * scale)
            out = np.concatenate([r[k].ravel() for r, k in zip(res, keep)])
            return np.where(np.isfinite(out), out, 1.)   # a source lost during the fit: large residual

        r0 = fun(np.zeros(len(names)))
        if f_scale is None:
            f_scale = 3 * np.median(np.abs(r0))
        lb, ub = -np.inf * np.ones(len(names)), np.inf * np.ones(len(names))
        for i, n in enumerate(names):
            if bounds and n in bounds:
                lb[i] = (bounds[n][0] - p0[i]) / scale[i]
                ub[i] = (bounds[n][1] - p0[i]) / scale[i]
        res = least_squares(fun, np.zeros(len(names)), loss=loss, f_scale=f_scale,
                            bounds=(lb, ub), x_scale=1., verbose=verbose)
        p = p0 + res.x * scale
        # uncertainties from the Jacobian, inliers only (|r| < 3 f_scale)
        inl = np.abs(res.fun) < 3 * f_scale
        J = res.jac[inl] / scale[None, :]
        dof = max(inl.sum() - len(names), 1)
        s2 = np.sum(res.fun[inl] ** 2) / dof
        try:
            cov = np.linalg.inv(J.T.dot(J)) * s2
            err = np.sqrt(np.diag(cov))
            corr = cov / np.outer(err, err)
        except np.linalg.LinAlgError:
            err = np.full(len(names), np.nan)
            corr = np.full((len(names), len(names)), np.nan)
        self.result = dict(names=names, start=p0, values=p, errors=err,
                           corr=corr, f_scale=f_scale, n_res=len(r0),
                           n_inliers=int(inl.sum()), success=res.success,
                           message=res.message)
        self._set(names, p)
        return self.result

    def report(self):
        """ print the last fit: start, refined value, change, uncertainty, correlations """
        r = self.result
        if r is None:
            print('no fit yet')
            return
        if 'kept' in r:
            print('pairs used: ' + ', '.join('%s %d / %d' % (pt, k, n) for pt, (k, n) in r['kept'].items()))
        print('{} residuals, {} inliers ({:.1f} %), robust scale {:.4g} mrad'.format(
            r['n_res'], r['n_inliers'], 100. * r['n_inliers'] / r['n_res'], 1e3 * r['f_scale']))
        print('{:<10s} {:>16s} {:>16s} {:>12s} {:>10s}'.format('parameter', 'start', 'refined', 'change', 'sigma'))
        for n, a, b, e in zip(r['names'], r['start'], r['values'], r['errors']):
            print('{:<10s} {:>16.9g} {:>16.9g} {:>12.4g} {:>10.3g}'.format(n, a, b, b - a, e))
        if 'cost_start' in r:
            print('median pair residual (mrad), start -> refined:')
            for pt in r['cost_start']:
                print('  {:<12s} {:.5g} -> {:.5g}'.format(pt, r['cost_start'][pt], r['cost_end'][pt]))
        if len(r['names']) > 1:
            print('correlations:')
            print(' ' * 10 + ''.join('{:>10s}'.format(n) for n in r['names']))
            for n, row in zip(r['names'], r['corr']):
                print('{:<10s}'.format(n) + ''.join('{:>10.2f}'.format(c) for c in row))

    def sensitivity(self, names, deltas=None):
        """
        Change of the median pair residual (mrad) of each pair type for a
        step of one PARAM_SCALES unit in each parameter: which pair type
        constrains which parameter. Returns {name: {pair_type: change}}.
        """
        base = self.cost()
        out = {}
        for n in names:
            v = self.values([n])[0]
            step = PARAM_SCALES[n] if deltas is None else deltas[n]
            c = self.cost([n], [v + step])
            out[n] = dict((pt, c[pt] - base[pt]) for pt in base)
        return out

    def profile(self, name, half_range, n=21):
        """ 1D scan of the median pair residual of each pair type around the current value """
        v = self.values([name])[0]
        x = v + np.linspace(-half_range, half_range, n)
        c = [self.cost([name], [xi]) for xi in x]
        return x, dict((pt, np.array([ci[pt] for ci in c])) for pt in c[0])


def plot_profiles(gf, names, half_ranges, n=21):
    """
    1D profiles of the median pair residual around the current values (one
    panel per parameter), each parameter moved alone over +- half_ranges[name]
    in n steps. Display only: the least-squares fit does not use these steps.
    """
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(names), figsize=(4 * len(names), 3.5),
                             layout='constrained', squeeze=False)
    for ax, nme in zip(axes[0], names):
        x, c = gf.profile(nme, half_ranges[nme], n)
        for pt, y in c.items():
            ax.plot(x, y, '.-', label=pt)
        ax.axvline(gf.values([nme])[0], color='k', ls=':')
        ax.set(xlabel=nme, ylabel='median pair residual (mrad)')
    axes[0][0].legend()
    return fig, axes


def residual_norms(gf):
    """ {pair_type: |residual| (mrad) of the pairs used in the fit} at the current parameters """
    out = {}
    for d, r, k in zip(gf.data, gf.residuals(), gf.keep):
        a = 1e3 * np.sqrt((r * r).sum(axis=1))[k]
        out[d.pair_type] = a[np.isfinite(a)]
    return out


def plot_residuals(res_list, titles, linestyles=('--', '-', ':', '-.')):
    """
    Histograms of the pair residuals (mrad) on one plot: one colour per pair
    type, one line style per entry of res_list (dicts from residual_norms,
    e.g. dashed before / solid after the fit). Logarithmic bins.
    """
    import matplotlib.pyplot as plt
    a = np.concatenate([v for res in res_list for v in res.values()])
    a = a[a > 0]
    bins = np.logspace(np.log10(np.percentile(a, 0.1)), np.log10(np.percentile(a, 99.9)), 100)
    colors = dict((pt, 'C%d' % i) for i, pt in enumerate(PAIR_TYPES))
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for res, title, ls in zip(res_list, titles, linestyles):
        for pt, v in res.items():
            h, e = np.histogram(v, bins=bins)
            ax.plot(np.sqrt(e[1:] * e[:-1]), h, ls=ls, color=colors.get(pt),
                    label='%s, %s (median %.4g)' % (pt, title, np.median(v)))
    ax.set(xscale='log', xlabel='pair residual |g1 -+ g2| / |g| (mrad)', ylabel='pairs')
    ax.legend(fontsize=9)
    fig.tight_layout()
    return fig, ax


def plot_correlations(gf):
    """
    Correlation matrix of the last fit (gf.result) as a heatmap: red for
    positive, blue for negative, white for no correlation (RdBu_r). The
    colour scale is symmetric, +- the largest off-diagonal |correlation|,
    so that the off-diagonal terms use the whole scale (the diagonal, 1,
    is saturated). Values are written in the cells.
    """
    import matplotlib.pyplot as plt
    r = gf.result
    names, corr = r['names'], np.asarray(r['corr'])
    n = len(names)
    fig, ax = plt.subplots(figsize=(1.1 * n + 2, 1.1 * n + 1))
    off = np.abs(corr[~np.eye(n, dtype=bool)])
    off = off[np.isfinite(off)]
    vmax = off.max() if len(off) and off.max() > 0 else 1.
    im = ax.imshow(corr, cmap='RdBu_r', vmin=-vmax, vmax=vmax)
    for i in range(n):
        for j in range(n):
            if np.isfinite(corr[i, j]):
                ax.text(j, i, '%.2f' % corr[i, j], ha='center', va='center',
                        color='white' if abs(corr[i, j]) > 0.6 * vmax else 'black', fontsize=9)
    ax.set_xticks(range(n))
    ax.set_xticklabels(names, rotation=45, ha='right')
    ax.set_yticks(range(n))
    ax.set_yticklabels(names)
    ax.set_title('parameter correlations (scale +- %.2f)' % vmax)
    fig.colorbar(im, ax=ax, shrink=0.8)
    fig.tight_layout()
    return fig, ax


# --------------------------------------------------------------------------
#  Source maps and sharpness (check)
# --------------------------------------------------------------------------
def locate_all(cf, ds, y0, dty_unit, pair_types=PAIR_TYPES):
    """
    (sx, sy) of the pairs of each type with the geometry in cf.parameters
    (cf.updateGeometry() must have been run with it). Returns
    {pair_type: (sx, sy)} for the first peak of each pair, in dty units.
    cf columns sx, sy are overwritten.
    """
    out = {}
    for pt in pair_types:
        if pt + '_pair_id' not in cf.titles:
            continue
        i1, i2 = fp.get_pairs(cf, pt)
        if pt == 'omega':
            sx, sy = fp.locate_pairs_parallax(cf, (i1, i2), ds, dty_unit=dty_unit)
        else:
            sx, sy = fp.locate_pairs_dty_omega(cf, (i1, i2), ds, y0=y0)
        out[pt] = (sx[i1].copy(), sy[i1].copy())
    return out


def sharpness(sx, sy, bins):
    """
    Sharpness of a source map, from its 2D histogram p (normalised to 1):
    'energy' = sum(p^2) * n_bins (1 for a flat map, larger when sharper) and
    'entropy' = -sum(p ln p) (smaller when sharper). The standard deviation
    of the counts used so far is a monotonic function of sum(p^2) for a
    fixed binning, so it ranks maps the same way as 'energy'.
    """
    ok = np.isfinite(sx) & np.isfinite(sy)
    h = np.histogram2d(sx[ok], sy[ok], bins=bins)[0]
    p = h / max(h.sum(), 1)
    nz = p[p > 0]
    return {'energy': (p * p).sum() * p.size, 'entropy': -(nz * np.log(nz)).sum()}


def plot_maps(maps_list, labels, bins, title='', cmap='viridis', unit='dty units'):
    """
    grid of (sx, sy) maps: rows = geometry (labels), columns = pair types.
    unit: axis label unit (e.g. fp.dty_unit_name(dty_unit)).
    """
    import matplotlib.pyplot as plt
    pts = [pt for pt in PAIR_TYPES if pt in maps_list[0]]
    fig, axes = plt.subplots(len(maps_list), len(pts), figsize=(4 * len(pts), 4 * len(maps_list)),
                             layout='constrained', squeeze=False)
    for row, (maps, lab) in enumerate(zip(maps_list, labels)):
        for col, pt in enumerate(pts):
            sx, sy = maps[pt]
            ok = np.isfinite(sx) & np.isfinite(sy)
            h = np.histogram2d(sx[ok], sy[ok], bins=bins)[0]
            ax = axes[row][col]
            ax.pcolormesh(bins, bins, h.T, cmap=cmap, vmax=np.percentile(h[h > 0], 99) if (h > 0).any() else 1)
            s = sharpness(sx, sy, bins)
            ax.set(aspect='equal', xlabel='sx (%s)' % unit, ylabel='sy (%s)' % unit,
                   title='{} | {}\nenergy {:.1f} (higher = sharper)\nentropy {:.2f} (lower = sharper)'.format(
                       lab, pt, s['energy'], s['entropy']))
    fig.suptitle(title)
    return fig, axes


# --------------------------------------------------------------------------
#  Save
# --------------------------------------------------------------------------
def save_pars_json(pars, parfile_start, folder, geometry_name='geometry_fpairs.par',
                   json_name='pars.json'):
    """
    Write the refined geometry and a pars.json in folder (the dataset folder):

    - folder/geometry_fpairs.par: the geometry parameters of pars (cell and
      phase parameters removed);
    - folder/pars.json: {"geometry": {"file": "geometry_fpairs.par"},
      "phases": ...}. The phases are those of parfile_start (absolute paths)
      if it is a json file; if it is a .par file with cell parameters, one
      phase "phase" pointing to it; otherwise none.

    An existing json file is never renamed or changed if it is
    parfile_start (it may be shared by other datasets): the new one is then
    written as <json_name>_fpairs.json. Otherwise folder/json_name is
    (over)written.
    Returns the path of the json file (to set ds.parfile).
    """
    geometry, _ = parameters.AnalysisSchema.split_parameters_objs(pars)
    if 'filename' in geometry.parameters:
        del geometry.parameters['filename']
    geometry_path = os.path.join(folder, geometry_name)
    geometry.saveparameters(geometry_path)

    phases = {}
    if parfile_start.endswith('json'):
        with open(parfile_start) as f:
            old = json.load(f)
        for name, entry in old.get('phases', {}).items():
            phases[name] = {'file': os.path.normpath(parameters.rel_to_absolute(entry['file'], parfile_start))}
    else:
        _, ph = parameters.AnalysisSchema.split_parameters_objs(parameters.parameters.from_file(parfile_start))
        if any('cell' in k for k in ph.parameters):
            phases['phase'] = {'file': os.path.abspath(parfile_start)}

    json_path = os.path.join(folder, json_name)
    if os.path.realpath(json_path) == os.path.realpath(parfile_start):
        json_path = os.path.splitext(json_path)[0] + '_fpairs.json'
    with open(json_path, 'w') as f:
        f.write(json.dumps({'geometry': {'file': geometry_name}, 'phases': phases}, indent=2))
    return json_path
