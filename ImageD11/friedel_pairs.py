# friedel_pairs.py
# Match Friedel reflection pairs in a columnfile
#
#    Friedel relationships
#    ----------------------
#    omega pairs : (h,k,l), -(h,k,l) reflexion 180 deg apart in omega:              g -> -g, eta -> 180 - eta
#    eta pairs   : "entry" and "exit" (h,k,l),-(h,k,l) reflexions at omega +- theta:  g -> -g, eta -> 180 + eta
#    horizontal pairs : the same (h,k,l) at its two omega solutions, left and right of the beam:
#                       g -> g, eta -> -eta
#
# Works both for box-beam and scanning-3DXRD
# Two modes of pairing: 
#       global    -> split columnfile in half and match the two mirror subsets
#       by chunks -> split columnfile in chunks along dty (scans) or omega+dty (frames) and match mirror chunks
#                    (for scanning-3DXRD data only)
#
# Friedel pair matching handled by FriedelPairIndexer obj. 
# For the chunk method, columnfile splitting handled by PeakSubsets obj. 

# written by Jean-Baptiste Jacob, jean-baptiste.jacob@esrf.fr
# Last updated: 26 May 2026


from __future__ import print_function, division
import os, sys, time
import copy
import logging
import numpy as np
import multiprocessing as mp
from collections import namedtuple
from contextlib import contextmanager
from tqdm import tqdm

import scipy.spatial
import scipy.sparse
import scipy.sparse.csgraph
import scipy.optimize

from ImageD11 import columnfile, transform

logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"
_perf_counter = getattr(time, 'perf_counter', time.time)   # python 2.7: time.time



#  ------------------------------------------------------------------------------------------
# PeakSubset: peak sorting and subset selection for pairing
# ------------------------------------------------------------------------------------------
Pair_dty       = namedtuple('Pair', ['yi_hi', 'yi_lo', 'dty_hi', 'dty_lo'])
Pair_omega_dty = namedtuple('Pair', ['yi_A', 'yi_B', 'omi_A', 'omi_B', 'dty_A', 'dty_B', 'omega_A', 'omega_B'])
Pair_eta       = namedtuple('Pair', ['ei_hi', 'ei_lo', 'eta_hi', 'eta_lo'])

def _make_dty_pair(yi_hi, yi_lo, yc):
    return Pair_dty(
        yi_hi=yi_hi,
        yi_lo=yi_lo,
        dty_hi=float(yc[yi_hi]),
        dty_lo=float(yc[yi_lo]))

def _make_omega_dty_pair(oi_A, yi_A, oi_B, yi_B, yc, oc):
    return Pair_omega_dty(
        yi_A=yi_A,
        yi_B=yi_B,
        omi_A=oi_A,
        omi_B=oi_B,
        dty_A=float(yc[yi_A]),
        dty_B=float(yc[yi_B]),
        omega_A=float(oc[oi_A]),
        omega_B=float(oc[oi_B]))

def _make_eta_pair(ei_hi, ei_lo, ec):
    return Pair_eta(
                ei_hi=ei_hi,
                ei_lo=ei_lo,
                eta_hi=float(ec[ei_hi]),
                eta_lo=float(ec[ei_lo]))

    
class PeakSubsets:
    """
    Make list of paired subsets (subset_1, subset_2) from whole dataset for matching Friedel pairs. 
    Subsets are either:
        - pairs of mirror dty scans
        - pairs of mirror omega-dty frames (omega-pairs)
        - pairs of mirror eta bins (eta, eta+180 deg) (eta-pairs)
        - pairs of mirror eta bins (eta, -eta) (horizontal pairs)
    The columnfile is not reordered: the row order that groups the peaks by
    bin, in sinogram order (dty, omega) for omega pairs or by eta bin for eta
    and horizontal pairs, is computed once per order and kept (self._orders).
    The lookup tables (LUT) hold slices of this row order, so switching
    between pair types only rebuilds the LUTs. The cache is cleared when the
    number of rows of the columnfile changes (see _cached_order).
    """
    def __init__(self, cf, ds, n_eta_bins=360, y0=None):
        self.columnfile = cf
        # shallow copy: the dty bins padded around y0 (correct_bins_for_half_scan)
        # stay here, the caller's ds keeps the bins of its file and can be saved
        self._ds_in = ds
        self.dataset = copy.copy(ds)
        self.is_half_acquisition = cf.omega.max() - cf.omega.min() < 181
        self.scans_LUT = None
        self.frames_LUT = None
        self.eta_bins_LUT = None
        self.scans_subsets = None
        self.frames_subsets = None
        self.eta_bins_subsets = None
        self.minus_eta_bins_subsets = None
        self.valid_scans_subsets = None
        self.valid_frames_subsets = None
        self.valid_eta_bins_subsets = None
        self.valid_minus_eta_bins_subsets = None
        self.sortedby = None      # 'dty_omega' or 'eta': current LUTs
        self._orders = {}         # sort name -> (row order, sorted bin keys)
        self._orders_nrows = cf.nrows

        self._get_y0(y0)
        self._set_aliases()
        self._compute_subsets(n_eta_bins)
        
        if self.is_half_acquisition:
            logger.warning('half-rotations acquisition: cannot pair dty scans and frames!')

    def _set_aliases(self):
        self.obincens = self.dataset.obincens
        self.obinedges = self.dataset.obinedges
        self.ybincens = self.dataset.ybincens
        self.ybinedges = self.dataset.ybinedges

    def _compute_subsets(self, n_eta_bins):
        if not self.is_half_acquisition:
            self.get_scan_subsets()
            self.get_frames_subsets()
        self.get_eta_bins_subsets(n_eta_bins)
        self.get_minus_eta_bins_subsets()

    def _reset_LUTs(self):
        for attr in list(self.__dict__.keys()):
            if attr.endswith('_LUT'):
                setattr(self, attr, None)

    def _cached_order(self, name, make_keys):
        """
        Row order of the columnfile that sorts it by the bin keys
        make_keys() (int array), and the sorted keys. Computed once per name
        and cached: the columnfile itself is never reordered. The cache is
        cleared if the number of rows changed.
        """
        if self.columnfile.nrows != self._orders_nrows:
            self._orders = {}
            self._orders_nrows = self.columnfile.nrows
        if name in self._orders:
            logger.info("[%s] row order already computed, %d peaks", name,
                        self.columnfile.nrows)
        else:
            logger.info("[%s] computing row order of %d peaks...", name,
                        self.columnfile.nrows)
            keys = make_keys()
            order = np.argsort(keys, kind="stable")
            self._orders[name] = (order, keys[order])
        return self._orders[name]

    def _row_indices(self, slc):
        """ columnfile rows of a LUT slice (or of an array of positions) """
        return self._orders[self.sortedby][0][slc]

    def _get_y0(self, y0):
        """
        y0 priority: argument, then ds.y0 (e.g. fitted with fit_y0.ipynb),
        then the middle of the dty range. Sets ds.y0 in memory only (the
        dataset file on disk is not changed); the dty bins are padded to be
        symmetric about y0 on the copy of ds only.
        """
        if y0 is None:
            y0 = getattr(self.dataset, 'y0', None)
        if y0 is None:
            y0 = 0.5 * (self.dataset.ymax + self.dataset.ymin)
            logger.warning('no y0 given or found in dataset: using the middle '
                           'of the dty range, y0 = %s', y0)
        self.dataset.y0 = y0
        self._ds_in.y0 = y0
        self.dataset.correct_bins_for_half_scan(self.dataset.y0)
                
    # --- Internal methods ---

    def get_scan_subsets(self):
        """
        Find mirror pairs of dty scans on each side of the central y0:
            scan hi :  dty = y0 + dy
            scan lo :  dty = y0 - dy

        Sets self.scans_subsets: list of Pair namedtuples ('Pair', ['yi_hi', 'yi_lo', 'dty_hi', 'dty_lo'])
        where yi_* are indices into ds.ybincens.
        """
        if self.is_half_acquisition:
            raise ValueError(
                "Half-rotation acquisition: cannot pair frames in omega.")

        yc       = self.ybincens.copy()
        n_y      = len(yc)
        y0 = self.dataset.y0
        
        pairs = []
        if n_y % 2 == 1:
            # Odd number of dty steps -> central bin exists
            yi0 = n_y // 2
            for yi in range(0, yi0 + 1):
                pairs.append(_make_dty_pair(yi0 + yi, yi0 - yi, yc))
        else:
            # Even number of dty steps -> no central bin
            half = n_y // 2
            for yi_hi in range(half, n_y):
                yi_lo = n_y - 1 - yi_hi
                pairs.append(_make_dty_pair(yi_hi, yi_lo, yc))

        self.scans_subsets = pairs
        logger.info("[get_scans_subsets] %d pairs of dty scans (y0=%s)", len(pairs), y0)

    def get_frames_subsets(self):
        """
        Find mirror pairs of frames (A, B) in omega and dty:
            frame A :  dty = y0 + dy ,  omega = w
            frame B :  dty = y0 - dy ,  omega = (w + 180) mod 360

        Sets self.frames_subsets: list of Pair namedtuples
        ('Pair', ['yi_A','yi_B','omi_A','omi_B', 'dty_A','dty_B','omega_A','omega_B'])
        with indices yi*, omi* into ds.ybincens and ds.obincens
        """
        yc   = self.ybincens.copy()
        y0   = self.dataset.y0
        oc   = self.obincens.copy()
        n_y  = len(yc)
        n_o  = len(oc)
        k    = n_o // 2          # index shift for a 180-deg omega step

        # Sanity checks
        if self.is_half_acquisition:
            raise ValueError(
                "Half-rotation acquisition: cannot pair frames in omega.")
        if n_o % 2 != 0:
            raise ValueError(
                "omega_bin_centers must have an even number of bins, "
                "got {n}. Switch to dty-scan-wise pairing.".format(n=n_o))
        if not np.allclose((oc[k:] - oc[:k]) % 360, 180.0, atol=self.dataset.ostep / 2):
            raise ValueError(
                "ds.obincens[i + k] is not ds.obincens[i] + 180 deg for all i. "
                "Check that omega covers exactly 360 deg with uniform spacing.")

        pairs = []

        if n_y % 2 == 1:
            # Odd number of dty steps -> central bin exists
            yi0 = n_y // 2
            # Off-centre bins: pair mirror scans (yi0+yi, yi0-yi)
            for yi in range(1, yi0 + 1):
                yi_hi = yi0 + yi
                yi_lo = yi0 - yi
                for oi in range(n_o):
                    oi_lo = (oi + k) % n_o
                    pairs.append(_make_omega_dty_pair(oi, yi_hi, oi_lo, yi_lo, yc, oc))

            # Central bin: pair lower-omega half with upper half (same yi)
            for oi in range(k):
                pairs.append(_make_omega_dty_pair(oi, yi0, oi + k, yi0, yc, oc))

        else:
            # Even number of dty steps -> no central bin
            half = n_y // 2
            for yi_hi in range(half, n_y):
                yi_lo = n_y - 1 - yi_hi
                for oi in range(n_o):
                    oi_lo = (oi + k) % n_o
                    pairs.append(_make_omega_dty_pair(oi, yi_hi, oi_lo, yi_lo, yc, oc))

        self.frames_subsets = pairs

        n_y0  = sum(1 for p in pairs if p.yi_A == p.yi_B)
        n_off = len(pairs) - n_y0
        logger.info(
            "[get_frames_subsets] %d pairs of 2D frames (y0=%s): "
            "%d at y0 (omega-only), %d off-y0.",
            len(pairs), y0, n_y0, n_off)

    def _get_eta_bins(self, n_bins):
        """ compute eta bins """
        emin, emax = -180, 180
        eta_step = (emax - emin) / n_bins
        self.ebinedges = np.linspace(emin, emax, n_bins+1)
        self.ebincens  = np.linspace(emin + eta_step / 2, emax - eta_step / 2, len(self.ebinedges) - 1)
    
    def get_eta_bins_subsets(self, n_bins):
        """
        Find mirror pairs of eta bins:
            bin lo :  eta_lo
            bin hi :  eta_lo + 180

        Sets self.eta_bins_subsets: list of Pair namedtuples ('Pair', ['ei_hi', 'ei_lo', 'eta_hi', 'eta_lo'])
        where ei_* are indices into self.ebincens.
        """
        self._get_eta_bins(n_bins)
        ec = self.ebincens
        eb = self.ebinedges
        n_eta = len(ec)
        eta_half = n_eta // 2          # index shift for a 180-deg omega step
        pairs = []
        for ei_lo in range(0, eta_half):
            ei_hi = (ei_lo + eta_half ) % n_eta
            pairs.append(_make_eta_pair(ei_hi, ei_lo, ec))
        self.eta_bins_subsets = pairs

        logger.info(
            "[get_eta_bins_subsets] %d pairs of eta bins ",
            len(pairs))

    def get_minus_eta_bins_subsets(self):
        """
        Find mirror pairs of eta bins for horizontal pairs, using the bins
        from get_eta_bins_subsets:
            bin lo :  eta_lo < 0
            bin hi :  -eta_lo

        Sets self.minus_eta_bins_subsets: list of Pair namedtuples ('Pair', ['ei_hi', 'ei_lo', 'eta_hi', 'eta_lo'])
        where ei_* are indices into self.ebincens. Uses the eta_bins_LUT.
        """
        ec = self.ebincens
        n_eta = len(ec)
        pairs = [_make_eta_pair(n_eta - 1 - ei_lo, ei_lo, ec)
                 for ei_lo in range(n_eta // 2)]
        self.minus_eta_bins_subsets = pairs
        logger.info(
            "[get_minus_eta_bins_subsets] %d pairs of eta bins ",
            len(pairs))
    

    def sort_by_sinogram(self):
        """
        Sort columnfile in sinogram space (dty primary, omega secondary)
        and build frame-level and scan-level lookup tables for quick peak selection
        by omega and dty bins.

        Sets
        self.scans_LUT : dict { yi, slice(lo, hi), n_peaks, total_intensity) }
        self.frames_LUT : dict { (omi, yi), slice(lo, hi), n_peaks, total_intensity) }
        
        y_i / om_y_i indices match those in self.scans_subsets and self.frames_subsets
        Frames / scans with zero peaks are absent from the dict.
        """
        oc  = self.obincens
        yc  = self.ybincens
        obe = self.obinedges
        ybe = self.ybinedges
        self._reset_LUTs()
        BinEntry = namedtuple('BinEntry', ['slice', 'npeaks', 'sumI'])

        # 1. Row order (dty bin, then omega bin), computed once
        n_omega = len(oc)

        def _keys():
            i_omega = np.clip(
                np.searchsorted(obe, self.columnfile.omega, side="right") - 1,
                0, len(oc) - 1).astype(np.int64)
            j_dty = np.clip(
                np.searchsorted(ybe, self.columnfile.dty,  side="right") - 1,
                0, len(yc) - 1).astype(np.int64)
            # two indices in one int64 key -> single argsort pass
            return j_dty * n_omega + i_omega

        order, keys_s = self._cached_order("dty_omega", _keys)
        self.sortedby = "dty_omega"
        i_omega_s = (keys_s % n_omega).astype(np.int32)
        j_dty_s   = (keys_s // n_omega).astype(np.int32)
        sumI_s    = self.columnfile.sum_intensity[order]

        # 3. Build frames_LUT
        first_idx_f, counts_f = _rle2(i_omega_s, j_dty_s)
        # Vectorised group sums -- single reduceat call, no Python loop over groups
        group_sums_f = np.add.reduceat(sumI_s, first_idx_f)

        self.frames_LUT = {
            (int(i_omega_s[lo]), int(j_dty_s[lo])): BinEntry(
                slice=slice(int(lo), int(lo + cnt)),
                npeaks=int(cnt),
                sumI=float(gs))
            for lo, cnt, gs in zip(first_idx_f, counts_f, group_sums_f)}

        # 4. Build scans_LUT
        first_idx_s, counts_s = _rle1(j_dty_s)
        group_sums_s = np.add.reduceat(sumI_s, first_idx_s)

        self.scans_LUT = {
            int(j_dty_s[lo]): BinEntry(
                slice=slice(int(lo), int(lo + cnt)),
                npeaks=int(cnt),
                sumI=float(gs))
            for lo, cnt, gs in zip(first_idx_s, counts_s, group_sums_s) }

        # 5. Statistics
        n_frames_total = len(oc) * len(yc)
        n_scans_total  = len(yc)
        logger.info("%d non-empty frames (%d empty).",
                    len(self.frames_LUT), n_frames_total - len(self.frames_LUT))
        logger.info("%d non-empty scans  (%d empty).",
                    len(self.scans_LUT),  n_scans_total  - len(self.scans_LUT))


    def sort_by_eta(self):
        """
        Sort columnfile in eta bins order and build lookup table for quick peak selection

        Sets
        self.eta_bins_LUT : dict { ei, slice(lo, hi), n_peaks, total_intensity) }
        ei indices match those in self.eta_bins_subsets
        """
        # initialize LUTs
        ec = self.ebincens
        eb = self.ebinedges
        self._reset_LUTs()
        BinEntry = namedtuple('BinEntry', ['slice', 'npeaks', 'sumI'])  

        # 1. Row order by eta bin, computed once
        def _keys():
            return np.clip(np.searchsorted(eb, self.columnfile.eta,
                                           side="right") - 1, 0, len(ec) - 1)

        order, i_eta_s = self._cached_order("eta", _keys)
        self.sortedby = "eta"
        sumI_s = self.columnfile.sum_intensity[order]

        # 2. Build eta_bins_LUT: Mapping (ei) -> BinEntry
        first_idx, counts = _rle1(i_eta_s)
        group_sums = np.add.reduceat(sumI_s, first_idx)

        self.eta_bins_LUT = {
            int(i_eta_s[lo]): BinEntry(
                slice=slice(int(lo), int(lo + cnt)),
                npeaks=int(cnt),
                sumI=float(gs))
            for lo, cnt, gs in zip(first_idx, counts, group_sums)}
        self.minus_eta_bins_LUT = self.eta_bins_LUT
        
        # 3. Statistics
        n_bins_total = len(ec)
        n_bins_empty = n_bins_total - len(self.eta_bins_LUT)
        logger.info(
            "%d non-empty bins indexed (%d bins have no peaks).",
             len(self.eta_bins_LUT), n_bins_empty)
        
    
    def find_valid_subsets(self):
        """
        compute boolean arrays identifying paired subsets where both members contain
        at least one peak in corresponding lookup table (frames_LUT or scans_LUT).
        Sets new attributes self.valid_scans_subsets / self.valid_frames_subsets
        """

        # which types of subsets: eta_bins / scans + frames. depends on sorting order
        cf = self.columnfile
        subset_type_list = ['eta_bins', 'minus_eta_bins'] if self.sortedby == 'eta' else ['scans', 'frames']
        
        for subset_type in subset_type_list:
            # Check if LUT is defined in PeakSubset
            LUT_name = str(subset_type + '_LUT')
            LUT = getattr(self, LUT_name, None)
            if LUT is None:
                raise RuntimeError(
                    "Lookup table {LUT_name} not found in PeakSubset. "
                    "Run sort_by_sinogram() or sort_by_eta() first.".format(LUT_name=LUT_name))
             # Get corresponding list of subsets
            pairs = getattr(self, subset_type+'_subsets', None)
            if pairs is None:
                raise RuntimeError(
                    "paired subsets list not found")
            
            valid_keys = set(LUT.keys())
            valid = np.zeros(len(pairs), dtype=bool)

            if subset_type == 'frames' :
                for i, p in enumerate(pairs):
                    if (p.omi_A, p.yi_A) in valid_keys and (p.omi_B, p.yi_B) in valid_keys:
                        valid[i] = True
            elif  subset_type == 'scans':
                for i, p in enumerate(pairs):
                    if p.yi_hi in valid_keys and p.yi_lo in valid_keys:
                        valid[i] = True
            else:
                for i, p in enumerate(pairs):
                    if p.ei_hi in valid_keys and p.ei_lo in valid_keys:
                        valid[i] = True

            nv = valid.sum()
            logger.info(
                "[find_valid_subsets]  %d pairs checked in %s\n"
                "  found %d subset pairs where both members have peaks "
                "(%.2f%% valid).",
                len(valid), LUT_name, nv, nv / len(valid) * 100)
            setattr(self, 'valid_'+subset_type+'_subsets', valid)

            
    def select_pair(self, pair_id, subset_type = 'scans', return_as = 'idx'):
        """
        select a pair of subsets from one of the pairs list"""
        
        LUT        = getattr(self, subset_type+'_LUT', None)
        pairs_list = getattr(self, subset_type+'_subsets', None)
        cf = self.columnfile

        if LUT is None:
            raise RuntimeError(
            "Lookup table not found. run sort_by_sinogram() / sort_by_eta_bins(), or check input name.")

        # select pair in pairs list
        pair = pairs_list[pair_id]
        # select peaks indices in lookup table
        if subset_type == 'frames':
            idx1 = (pair.omi_A, pair.yi_A)   
            idx2 = (pair.omi_B, pair.yi_B)   
        elif subset_type == 'scans':
            idx1 = pair.yi_hi   
            idx2 = pair.yi_lo
        else:
            idx1 = pair.ei_hi   
            idx2 = pair.ei_lo

        slc_1 = LUT[idx1].slice
        slc_2 = LUT[idx2].slice

        # check if any slice is missing data
        missing = []
        if slc_1 is None: missing.append("idx1:{}".format(idx1))
        if slc_2 is None: missing.append("idx2:{}".format(idx2))

        if len(missing) > 0:
            return None, None

        # rows of cf (the LUT slices index the cached row order)
        idx1 = self._row_indices(slc_1)
        idx2 = self._row_indices(slc_2)

        # central scan (dty = y0) is its own mirror: split it at omega = 180,
        # otherwise each pair is found twice (p->q and q->p) and both are
        # dropped as broken pairs when merging
        if subset_type == 'scans' and pair.yi_hi == pair.yi_lo:
            lo = cf.omega[idx1] % 360 < 180
            idx1, idx2 = idx1[lo], idx1[~lo]

        # retour output
        if return_as == 'idx':
            return idx1, idx2
        elif return_as == 'mask':
            m_1 = np.full(cf.nrows, False, dtype=bool)
            m_2 = m_1.copy()
            m_1[idx1] = True
            m_2[idx2] = True
            return m_1, m_2 
        else:
            def _make_cf(idx):
                return columnfile.colfile_from_dict(
                {t: cf.getcolumn(t)[idx] for t in cf.titles})
            return _make_cf(idx1), _make_cf(idx2)

    def _extended_pair_selec(self, pair_id, subset_type='eta_bins'):
        """ window selection of peaks around central bin k: [k-1:k+1]."""
        # central bin
        pid = pair_id
        pairs_list = getattr(self, subset_type+'_subsets', None)
                             
        b1, b2 = self.select_pair(pid, subset_type, return_as = 'idx')
        # neighbour bins. specific cases at boundaries
        if pid == 0:
            b1_sup, b2_sup = self.select_pair(pid+1, subset_type, return_as = 'idx')
            b1 = np.concatenate((b1, b1_sup))
            b2 = np.concatenate((b2, b2_sup))
        elif pid == len(pairs_list) -1:
            b1_inf, b2_inf = self.select_pair(pid-1, subset_type, return_as = 'idx')
            b1 = np.concatenate((b1_inf, b1))
            b2 = np.concatenate((b2_inf, b2))
        else:
            b1_inf, b2_inf = self.select_pair(pid-1, subset_type, return_as = 'idx')
            b1_sup, b2_sup = self.select_pair(pid+1, subset_type, return_as = 'idx')
            b1 = np.concatenate((b1_inf, b1, b1_sup))
            b2 = np.concatenate((b2_inf, b2, b2_sup))
        # return sorted indices
        return np.sort(b1), np.sort(b2)

    def check_dty_symmetry(self):
        """
        Plot N_peaks and total intensity of mirror dty scans (y0+dy, y0-dy)
        side by side, and their hi/lo ratios, to check the alignment (y0).
        Needs sort_by_sinogram() first (full 360 deg acquisition).

        If y0 is right, mirror scans hold the same diffraction: npks ratio ~ 1,
        log10 intensity ratio ~ 0. A trend with |dty - y0| points to a wrong
        y0; isolated outliers to a beam problem or sample movement.

        The eta-bin version was removed: counts per eta bin mostly reflect the
        detector coverage (module gaps, edges, beamstop), which is not
        centrosymmetric about the beam centre, so it has no diagnostic value.
        Use plot_selection() to see how the eta-bin subsets are built.

        Returns fig, axes.
        """
        lut = self.scans_LUT
        if lut is None:
            raise RuntimeError(
                'scans_LUT not found. Run sort_by_sinogram() first.')
        self.find_valid_subsets()
        pairs = self.scans_subsets
        valid = self.valid_scans_subsets.copy()

        id_hi = np.array([p.yi_hi for p in pairs])
        id_lo = np.array([p.yi_lo for p in pairs])
        valid &= id_hi != id_lo            # central scan paired with itself
        x = np.abs(self.ybincens[id_hi] - self.dataset.y0)

        def _get(ids, field):
            return np.array([getattr(lut[i], field) if v else np.nan
                             for i, v in zip(ids, valid)], dtype=float)
        npks_hi, npks_lo = _get(id_hi, 'npeaks'), _get(id_lo, 'npeaks')
        sumI_hi, sumI_lo = _get(id_hi, 'sumI'),   _get(id_lo, 'sumI')

        with np.errstate(divide='ignore', invalid='ignore'):
            log_sumI_hi = np.log10(sumI_hi)
            log_sumI_lo = np.log10(sumI_lo)
            ratio_npks  = npks_hi / npks_lo
            log_ratio_sumI = log_sumI_hi - log_sumI_lo   # log10(hi / lo)

        ok = valid & np.isfinite(log_ratio_sumI)
        if ok.sum() < 2:
            logger.warning('[check_dty_symmetry] fewer than 2 valid scan pairs')
            corr_npks = corr_sumI = np.nan
        else:
            corr_npks = np.corrcoef(npks_hi[ok], npks_lo[ok])[0, 1]
            corr_sumI = np.corrcoef(log_sumI_hi[ok], log_sumI_lo[ok])[0, 1]

        import matplotlib.pyplot as plt   # not at import: needs a backend
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
        axes = axes.flatten()
        o = np.argsort(x)
        x = x[o]
        xlabel = '|dty - y0|'

        axes[0].plot(x, npks_hi[o], '.-', label='hi side (dty > y0)')
        axes[0].plot(x, npks_lo[o], '.-', label='lo side (dty < y0)')
        axes[0].set_ylabel('npks per scan')
        axes[0].set_title('Number of peaks | Corr = {:.3f}'.format(corr_npks))
        axes[0].legend()

        axes[1].plot(x, log_sumI_hi[o], '.-')
        axes[1].plot(x, log_sumI_lo[o], '.-')
        axes[1].set_title('Total intensity | Corr = {:.3f}'.format(corr_sumI))
        axes[1].set_ylabel('log10(sumI) per scan')

        axes[2].plot(x, ratio_npks[o], 'k.-')
        axes[2].axhline(1, color='gray', linestyle='--')
        axes[2].set_ylabel('npks ratio (hi/lo)')
        axes[2].set_xlabel(xlabel)

        axes[3].plot(x, log_ratio_sumI[o], 'k.-')
        axes[3].axhline(0, color='gray', linestyle='--')
        axes[3].set_ylabel('log10(sumI hi / sumI lo)')
        axes[3].set_xlabel(xlabel)

        fig.suptitle('dty symmetry - ' + str(self.dataset.dsname), fontsize=14)
        plt.tight_layout()
        return fig, axes

    def _selection_ids(self, subset_type, check_empty=True):
        """
        Pair id of each bin for plot_selection: 1D over ybincens ('scans'),
        ebincens ('eta_bins', 'minus_eta_bins'), or 2D (n_omega, n_dty)
        ('frames'). NaN for bins in no pair. Pairs where a member has no
        peaks are flagged in `empty` when check_empty and the LUT exists.
        """
        pairs = getattr(self, subset_type + '_subsets', None)
        if pairs is None:
            raise RuntimeError(
                '{}_subsets not found (half acquisition?)'.format(subset_type))
        valid = None
        if check_empty and getattr(self, subset_type + '_LUT', None) is not None:
            self.find_valid_subsets()
            valid = getattr(self, 'valid_' + subset_type + '_subsets')
        if subset_type == 'frames':
            ids = np.full((len(self.obincens), len(self.ybincens)), np.nan)
            members = [((p.omi_A, p.yi_A), (p.omi_B, p.yi_B)) for p in pairs]
        elif subset_type == 'scans':
            ids = np.full(len(self.ybincens), np.nan)
            members = [(p.yi_hi, p.yi_lo) for p in pairs]
        else:
            ids = np.full(len(self.ebincens), np.nan)
            members = [(p.ei_hi, p.ei_lo) for p in pairs]
        empty = np.zeros(ids.shape, dtype=bool)
        for pid, (a, b) in enumerate(members):
            ids[a] = ids[b] = pid
            if valid is not None and not valid[pid]:
                empty[a] = empty[b] = True
        return ids, empty

    def plot_selection(self, subset_type='scans', show_empty=False, ax=None,
                       cmap='viridis', bin_edges=True):
        """
        Show how the mirror subsets are built over the whole dataset, coloured
        by pair id (both members of a pair have the same colour).

        subset_type : 'scans'  : omega x dty map, one band per dty scan,
                                 pair 0 at the centre (y0, dashed line)
                      'frames' : omega x dty map, one cell per frame
                      'eta_bins', 'minus_eta_bins' : eta circle (-180, 180 deg),
                                 0 at the top, one slice per eta bin
        show_empty : if True, pairs with an empty member are shown in grey
                     (needs the lookup table: sort_by_sinogram / sort_by_eta)
        ax : optional matplotlib axes (polar for eta bins).
        bin_edges : draw lines between bins: radial lines between eta bins,
                    horizontal lines between dty scans (not for frames).
        cmap : colormap name (default 'viridis'). For frames, the colour is
               pair id modulo n_omega on a map of n_omega colours, i.e. the
               omega bin of the first member: the second member, at
               omega + 180, has the same colour.

        Returns fig, ax.
        """
        if subset_type not in ('scans', 'frames', 'eta_bins', 'minus_eta_bins'):
            raise ValueError(
                "subset_type must be 'scans', 'frames', 'eta_bins' or "
                "'minus_eta_bins', got {}".format(subset_type))
        import matplotlib.pyplot as plt   # not at import: needs a backend
        ids, empty = self._selection_ids(subset_type, show_empty)
        polar = subset_type in ('eta_bins', 'minus_eta_bins')
        if ax is None:
            fig = plt.figure(figsize=(6, 6) if polar else (9, 5))
            ax = fig.add_subplot(111, projection='polar' if polar else None)
        else:
            fig = ax.figure
        name = str(self.dataset.dsname)

        if polar:
            ncyc = None
            theta = np.radians(self.ebinedges)
            r = np.array([0.6, 1.0])
            vals = np.ma.masked_invalid(np.where(empty, np.nan, ids))[None, :]
            m = ax.pcolormesh(theta, r, vals, cmap=cmap, shading='flat')
            if bin_edges:          # radial lines between eta bins
                ax.vlines(theta, r[0], r[1], colors='k',
                          linewidth=0.5 if len(theta) <= 73 else 0.2)
            if empty.any():
                ax.pcolormesh(theta, r, np.ma.masked_where(~empty, empty)[None, :],
                              cmap='Greys', vmin=0, vmax=2, shading='flat')
            ax.set_theta_zero_location('N')
            ax.grid(False)
            tg = np.arange(0, 360, 45)
            ax.set_thetagrids(tg, ['{:d}'.format(int((t + 180) % 360 - 180))
                                   for t in tg])
            ax.set_yticks([])
            ax.set_ylim(0, 1)
            mate = 'eta + 180' if subset_type == 'eta_bins' else '-eta'
            ax.set_title('{}: eta bin and bin at {} - {}'.format(
                subset_type, mate, name))
        else:
            oe, ye = self.obinedges, self.ybinedges
            ncyc = None
            if subset_type == 'frames':
                ncyc = len(self.obincens)
                cmap = plt.get_cmap(cmap, ncyc)   # ncyc discrete colours
                ids = ids % ncyc
            if subset_type == 'scans':
                vals = np.where(empty, np.nan, ids)[None, :]
                emp  = empty[None, :]
                xe   = np.array([oe[0], oe[-1]])
            else:
                vals = np.where(empty, np.nan, ids)
                emp  = empty
                xe   = oe
            # pcolormesh takes C of shape (ny, nx): rows are dty, columns omega
            m = ax.pcolormesh(xe, ye, np.ma.masked_invalid(vals).T, cmap=cmap,
                              shading='flat',
                              vmin=None if ncyc is None else -0.5,
                              vmax=None if ncyc is None else ncyc - 0.5)
            if emp.any():
                ax.pcolormesh(xe, ye, np.ma.masked_where(~emp, emp).T,
                              cmap='Greys', vmin=0, vmax=2, shading='flat')
            if bin_edges and subset_type == 'scans':
                ax.hlines(ye, oe[0], oe[-1], colors='k',
                          linewidth=0.5 if len(ye) <= 101 else 0.2)
            ax.axhline(self.dataset.y0, color='r', linestyle='--', label='y0')
            ax.set_xlim(oe[0], oe[-1])
            ax.set_ylim(ye[0], ye[-1])
            ax.set_xlabel('omega (deg)')
            ax.set_ylabel('dty')
            ax.legend(loc='upper right')
            ax.set_title('{} - {}'.format(subset_type, name))
        label = 'pair id' if ncyc is None else 'pair id mod {} (n_omega)'.format(ncyc)
        fig.colorbar(m, ax=ax, label=label, pad=0.1 if polar else 0.02)
        return fig, ax


def _rle1(a):
    """Return (first_indices, counts) for a single sorted index array."""
    n = len(a)
    if n == 0:
        return np.empty(0, np.intp), np.empty(0, np.intp)
    boundary        = np.empty(n + 1, dtype=np.bool_)
    boundary[0]     = True
    boundary[n]     = True
    boundary[1:n]   = a[1:] != a[:-1]
    starts          = np.flatnonzero(boundary[:-1])
    counts          = np.diff(np.flatnonzero(boundary))
    return starts, counts

def _rle2(a, b):
    """Return (first_indices, counts) for sorted parallel index arrays."""
    n = len(a)
    if n == 0:
        return np.empty(0, np.intp), np.empty(0, np.intp)
    boundary        = np.empty(n + 1, dtype=np.bool_)
    boundary[0]     = True
    boundary[n]     = True
    boundary[1:n]   = (a[1:] != a[:-1]) | (b[1:] != b[:-1])
    starts          = np.flatnonzero(boundary[:-1])   # first_idx
    counts          = np.diff(np.flatnonzero(boundary))
    return starts, counts



# ------------------------------------------------------------------------------------------
#  FriedelPairIndexer
# ------------------------------------------------------------------------------------------

_shared_cf = None

# pair type found by each chunking of match_friedel_pairs_by_chunks
_CHUNK_PAIR_TYPE = {'scans': 'omega', 'frames': 'omega',
                    'eta_bins': 'eta', 'minus_eta_bins': 'horizontal'}

class FriedelPairIndexer:
    """
    Match Friedel reflection pairs in a columnfile
    
    Friedel relationships
    ----------------------
    omega pairs : (h,k,l), -(h,k,l) reflexion 180 deg apart in omega:              g -> -g, eta -> 180 - eta
    eta pairs   : "entry" and "exit" (h,k,l),-(h,k,l) reflexions at omega +- theta:  g -> -g, eta -> 180 + eta
    horizontal pairs : the same (h,k,l) at its two omega solutions, left and right of the beam:
                       g -> g, eta -> -eta

    Parameters 
    ----------
    cf          : ImageD11 columnfile 
    ds          : ImageD11.sinograms.dataset object
    tol_gv      : ignored, kept for backward compatibility (see tol_ang_g, tol_dg_rel)
    tol_eta     : float -- eta angle tolerance (degrees). Also sets the margin
                  around eta = 0 / 180 deg where the sign of eta is not trusted.
    tol_logI    : float -- log10(intensity) tolerance (np.inf to ignore)
    weights     : ignored, kept for backward compatibility. The search space
                  is scaled by the tolerances (see _search_space).
    n_steps     : ignored, kept for backward compatibility (one-pass search,
                  see match_pairs)
    k_neighbours: int -- max number of candidates per peak (see match_pairs)
    intensity_weight : None | float -- weight of the intensity mismatch in
                  the matching cost: cost = distance + intensity_weight *
                  |ln(I1/I2)|. The distance is in search-space units
                  (see _search_space): 1 = one tolerance. E.g. 0.3: an
                  intensity ratio of e (x2.7) costs as much as 0.3 tolerance.
                  None (default): distance only. See match_pairs.
    assignment  : 'greedy' (default) | 'optimal' -- how candidates are
                  matched one-to-one, see match_pairs.
    max_component_size : None | int -- with assignment='optimal', larger
                  groups of connected candidates are matched with the greedy
                  method (default 2000 peaks), see match_pairs.
    autoscale   : bool -- if True, a pilot search with the tolerances
                  estimates the dispersion of the g direction and norm of
                  true pairs, and the search space is scaled by 3 sigma on
                  each axis (see estimate_search_scales). This only changes
                  how candidates are ranked; the tolerances still decide
                  which candidates are accepted. Default False: the search
                  space is scaled by the tolerances.
    tol_ang_g   : float -- angle between g1 and the expected mate direction (degrees)
    tol_dg_rel  : float -- relative difference of g-vector norms, |ln|g1| - ln|g2||.
                  For an omega pair from a source at distance dx from the rotation
                  axis, along the beam, the parallax gives
                  d|g|/|g| ~ 2 (dx/L) cos^2(theta) cos(2theta) ~ 2 dx/L
                  (L: sample-detector distance). tol_dg_rel ~ 2 dx_max / L thus
                  accepts sources up to dx_max anywhere in the sample, at any 2theta.
    PeakSubsets : PeakSubsets object | None -- paired subsets for friedel pair search by chunks
    """

    def __init__(self, cf, ds,
                 tol_gv=None, tol_eta=0.5, tol_logI=np.inf,
                 weights=None, n_steps=None, tol_ang_g=1.0, tol_dg_rel=0.01,
                 k_neighbours=8, intensity_weight=None,
                 assignment='greedy', max_component_size=2000,
                 autoscale=False):

        self.cf      = cf
        self.ds      = ds
        self.tol_eta = tol_eta
        self.tol_logI = tol_logI
        self.tol_ang_g = tol_ang_g
        self.tol_dg_rel = tol_dg_rel
        self.k_neighbours = k_neighbours
        self.intensity_weight = intensity_weight
        self.assignment = assignment
        self.max_component_size = max_component_size
        self.autoscale = autoscale
        self.scales    = None     # filled by estimate_search_scales() if autoscale
        self.PeakSubsets = None   # filled by set_peak_subsets()
        self.outputs     = []     # filled by run_pairing() / match_*_pairs()
        self.logger = logging.getLogger(__name__ + '.FriedelPairIndexer')
        self.logger.setLevel(logging.INFO)
        if weights is not None or tol_gv is not None:
            self.logger.warning('tol_gv and weights are ignored: use tol_ang_g, '
                                'tol_dg_rel and tol_eta')
        if n_steps is not None:
            self.logger.warning('n_steps is ignored: the KD-tree search is '
                                'done in one pass (see k_neighbours)')

    def __repr__(self):
        return (
            'FriedelPairIndexer('
            'cf: {cf_rows} peaks, '
            'tol_ang_g={tol_ang_g}, tol_dg_rel={tol_dg_rel}, '
            'tol_eta={tol_eta}, tol_logI={tol_logI}, '
            'k_neighbours={k}, intensity_weight={tie}, assignment={asg}, '
            'outputs={n_out} chunk(s))'.format(
                cf_rows=self.cf.nrows if self.cf is not None else None,
                tol_ang_g=self.tol_ang_g,
                tol_dg_rel=self.tol_dg_rel,
                tol_eta=self.tol_eta,
                tol_logI=self.tol_logI,
                k=self.k_neighbours,
                tie=self.intensity_weight,
                asg=self.assignment,
                n_out=len(self.outputs)))

    def set_peak_subsets(self, n_eta_bins=360, y0=None):
        self.logger.info('--- SET PEAKSUBSETS ---')
        self.PeakSubsets = PeakSubsets(self.cf, self.ds, n_eta_bins, y0)

    def sort_peak_subsets(self, pair_type='omega'):
        if pair_type == 'omega':
            if self.PeakSubsets.is_half_acquisition:
                raise ValueError("Half acquisition. Cannot find omega pairs.")
            self.PeakSubsets.sort_by_sinogram()
        else:
            self.PeakSubsets.sort_by_eta() 
        self.PeakSubsets.find_valid_subsets()

    def reset_outputs(self, pair_id_col=None):
        self.outputs = []
        # reset the eta/omega_pair_id column in cf
        if pair_id_col is not None:
            if pair_id_col in self.cf.titles:
                initvals =  np.full(self.cf.nrows, -1, dtype=int)
                self.cf.addcolumn(initvals, pair_id_col)               

    # ------------------------------------------------------------------
    #  High-level API -- Friedel pairing functions
    # ------------------------------------------------------------------
    def match_friedel_pairs(self, pair_type = 'omega',
                            drop_unpaired=False,
                            filter_mode = None,
                            doplot=True,
                            timeout = 120,
                            n_threads = -1):
        """
        Find Friedel pairs using a KDTree approach. The columnfile is split
        into two symmetric parts, and the symmetric partner is flipped to match
        with the reference subset. A KD-tree search gives the candidates within
        the tolerance thresholds, and pairs are matched one-to-one, shortest
        distance first (see match_pairs).

        Works for omega-pairs, eta-pairs and horizontal pairs.
        WARNING: do not use on large (>10M peaks) scanning-3DXRD peakfiles: very slow!
                 Use the chunk approach instead (self.match_friedel_pairs_by_chunks)
        
        Parameters
        ----------
        pair_type     : str; 'omega', 'eta' or 'horizontal'
        drop_unpaired : bool; If True non-paired peaks are filtered out from self.cf 
        n_threads     : int; threads for the KD-tree queries (-1: all cores)
        timeout       : None | float; time limit (s) for the search, see
                        match_pairs (t_max). Default 120 s; None: no limit.
        filter_mode   : ignored, kept for backward compatibility. Tolerances
                        are always applied to the candidates before matching
                        (see match_pairs).
        Returns
        -------
        adds new colum '<pair_type>_pair_id' to self.cf
        Returns self.cf with the new pair_id column
        -------
        """
        self.logger.info('--- MATCH FRIEDEL PAIRS [%s pairs] ---', pair_type)
        
        # -- 1. Initialization: split (cf is not reordered)
        self.reset_outputs()
        
        if pair_type in ('eta', 'horizontal'):
            idx1 = np.nonzero(self.cf.eta < 0)[0]
            idx2 = np.nonzero(self.cf.eta > 0)[0]
        else:
            if self.cf.omega.max() - self.cf.omega.min() > 181:
                idx1 = np.nonzero(self.cf.omega%360 > 180)[0]
                idx2 = np.nonzero(self.cf.omega%360 < 180)[0]
            else:
                raise ValueError("Half acquisition. Cannot find omega pairs.")

        self.cf.addcolumn(np.full(self.cf.nrows, -1, dtype=int), pair_type+'_pair_id')
        
        # -- 2. pair matching ----------------------------------------
        verbose = self.logger.getEffectiveLevel() < 30
        self.scales = None
        if self.autoscale:
            self.estimate_search_scales([(idx1, idx2)], pair_type, n_threads)
        self.run_pairing(idx1, idx2,
                         pair_type = pair_type,
                         t_max = timeout,
                         n_threads = n_threads)
        
        self.merge_outputs(pair_type     = pair_type,
                           drop_broken   = True,
                           drop_unpaired = drop_unpaired)
       
        if doplot:
            _ = plot_pair_distances(self.cf, pair_type = pair_type, bins=50, log_scale=False)
        return self.cf
        

    def match_friedel_pairs_by_chunks(self,
                                     chunk_type ='scans', 
                                     filter_mode=None,
                                     n_eta_bins = 360,
                                     drop_unpaired = False,
                                     extended_bin_search=False,
                                     n_workers=-1,
                                     timeout = 120, 
                                     max_time = None,
                                     reset_psub = False,
                                     doplot = True):
        """
        Find Friedel pairs in a large columnfile using a chunked KDTree approach.
        Instead of building KDTrees over the whole columnfile, pairs are searched
        independently within mirror subsets (mirror dty scans or omega-dty frames),
        then merged into the master columnfile.
        
        Works only for scanning-3DXRD datasets with a dty column. The pair type
        follows from chunk_type: omega-pairs ('scans', 'frames'), eta-pairs
        ('eta_bins') or horizontal pairs ('minus_eta_bins').

        Parameters
        ----------
        chunk_type    : str 'frames', 'scans', 'eta_bins', 'minus_eta_bins' ( default: 'scans')
                        For omega pairs, use 'frames' or 'scans' for friedel pair search at 
                        different levels of chunking granularity.
                        For eta pairs, use 'eta_bins'
                        For horizontal pairs, use 'minus_eta_bins'
        n_eta_bins    : int, even nb. number of bins for eta chunks.  
        drop_unpaired : bool (default False)
        reset_psub    : bool (default False). reset self.Peaksubset if True. 
        n_workers     : int number of parallel worker processes.
                        -1 = use all available cores
        timeout       : None | float; time limit (s) per chunk, see
                        match_pairs (t_max). Default 120 s; None: no limit.
        max_time      : None | float; time limit (s) for the whole run (from
                        the call, autoscale pilot included). Chunks not
                        started by then are skipped, and a chunk in progress
                        gets the time left as its limit: their peaks stay
                        unpaired. The chunks are then run in a random order
                        (fixed seed), so that the pairs found are spread over
                        the whole dataset. Useful when a robust subset of
                        pairs is enough (e.g. to fit the geometry). None: no
                        limit.
        filter_mode   : ignored, kept for backward compatibility.
                        
        Returns
        -------
        adds new colum '<pair_type>_pair_id' to self.cf
        Returns self.cf with the new pair_id column
        """
        global _shared_cf

        deadline = None if max_time is None else time.time() + max_time
        pair_type = _CHUNK_PAIR_TYPE[chunk_type]
        self.logger.info('--- MATCH FRIEDEL PAIRS [%s pairs] ---', pair_type)

        # -- 1. Checks + init ---------------------------------------------------
        self.logger.info('--- INITIALIZATION ---')
        self.reset_outputs(pair_type+'_pair_id')

        pairs_list, valid_pairs, LUT = self.initialize_peaksubsets(chunk_type, n_eta_bins, reset_psub)
        n_valid = valid_pairs.sum()

        self.logger.info('  %d pairs of subsets, %d valid', len(pairs_list), n_valid)

        self.scales = None
        if self.autoscale:
            # pilot on valid chunks in random order, until enough pairs are
            # found; a frame can hold a single peak: use scans for frames
            pilot_type = 'scans' if chunk_type == 'frames' else chunk_type
            pvalid = np.nonzero(getattr(self.PeakSubsets,
                                        'valid_' + pilot_type + '_subsets'))[0]
            pvalid = np.random.RandomState(0).permutation(pvalid)
            self.estimate_search_scales(
                (self.PeakSubsets.select_pair(p, pilot_type, return_as='idx')
                 for p in pvalid), pair_type, n_threads=-1)

        #- - 2. Friedel pair matching (parallelize across chunks) ----------------
        self.logger.info('--- FRIEDEL PAIR MATCHING ---')

        # Resolve number of workers
        if hasattr(os, 'sched_getaffinity'):
            n_cores = len(os.sched_getaffinity(os.getpid())) - 1
        else:   # python 2.7, macOS, Windows
            n_cores = mp.cpu_count() - 1
        if n_workers == -1:
            n_workers = n_cores
        else:
            n_workers = max(1, min(n_workers, n_cores))
        verbose = (n_workers == 1)
        
        # Build worker argument list 
        worker_args = []
        
        for pid in range(len(pairs_list)):
            if not valid_pairs[pid]:
                continue
            
            # extended bin search: 3 contiguous bins grouped in selection
            # (not for frames: they are always searched one by one)
            if extended_bin_search and chunk_type != 'frames':
                # select only even indices subsets -> 1-bin overlap between each subset 
                if pid % 2 != 0:
                    continue
                # skip last bin: already in the last extended selection
                if (pid >= len(pairs_list)-1):
                    continue

            if extended_bin_search and chunk_type!='frames':
                try:
                    idx1, idx2 = self.PeakSubsets._extended_pair_selec(pid, chunk_type)
                except KeyError as e: # with extended selection one bounding pair may end up being non-valid pair. in this case, use regular selection instead
                    idx1, idx2 = self.PeakSubsets.select_pair(pid, chunk_type, return_as='idx')
            else:
                idx1, idx2 = self.PeakSubsets.select_pair(pid, chunk_type, return_as='idx')

            kw = self._pairing_kwargs(n_threads=1, verbose=verbose,
                                      t_max=timeout, warn_saturated=False)
            kw['warn_timeout'] = False
            kw['deadline'] = deadline
            worker_args.append((pid, idx1, idx2, pair_type, kw))

        self.logger.info('  %d chunks  |  %d worker(s)  |  %d cores available',
            len(worker_args), n_workers, n_cores)
        if max_time is not None:
            # random chunk order (fixed seed): with a time limit, the chunks
            # searched are spread over the whole dataset (dty, omega, eta)
            perm = np.random.RandomState(0).permutation(len(worker_args))
            worker_args = [worker_args[i] for i in perm]

        _shared_cf = self.cf

        # progress bar on stdout (not stderr: a slurm .err file is for
        # errors); only its final state goes to the log
        t_chunks = _perf_counter()
        try:
            if n_workers == 1:
                # serial path -- useful for debugging, avoids fork overhead
                raw_results = [_worker_match_pairs(a) for a in
                               tqdm(worker_args, file=sys.stdout)]
            else:
                ctx  = mp.get_context('fork')
                with ctx.Pool(processes=n_workers,
                             initializer=_worker_initializer) as pool:
                    raw_results = list(
                    tqdm(
                            pool.imap_unordered(
                                _worker_match_pairs, worker_args),
                            total=len(worker_args),
                            file=sys.stdout,
                        )
                    )
        finally:
            # always release the global reference, even if an exception occurs
            _shared_cf = None
        self.logger.info('  chunks: 100%% (%d/%d) in %.1f s', len(raw_results),
                         len(worker_args), _perf_counter() - t_chunks)

        # Restore chunk order and store outputs
        raw_results.sort(key=lambda x: x[0])
        self.outputs = [out for _, out in raw_results]
        # one k_neighbours warning for all chunks (workers do not log it)
        n_sat = [o.get('n_saturated', 0) for o in self.outputs]
        if sum(n_sat) > 0:
            self.logger.warning(
                '%d peaks in %d of %d chunks have %d or more candidates within '
                'the tolerances: some pairs may be missed. Increase '
                'k_neighbours or tighten the tolerances.', sum(n_sat),
                sum(1 for n in n_sat if n > 0), len(n_sat), self.k_neighbours)
        # one time limit warning for all chunks
        n_out = [o.get('n_timed_out', 0) for o in self.outputs]
        n_skip = sum(1 for o in self.outputs if o.get('skipped', False))
        if sum(n_out) > 0 or n_skip > 0:
            self.logger.warning(
                'time limit: %d chunks of %d skipped (max_time = %s s) and %d '
                'peaks not searched in %d chunks (timeout = %s s): their '
                'peaks stay unpaired.', n_skip, len(self.outputs), max_time,
                sum(n_out), sum(1 for n in n_out if n > 0), timeout)

        # -- 4. Merge ---------------------------------------------------------
        self.logger.info('--- MERGING OUTPUTS ---')
        deduplicate = extended_bin_search == True
        # unique pair identifier in omega_pair_id. -1 for unpaired peaks
        self.merge_outputs(pair_type=pair_type,
                           drop_broken=True,
                           drop_unpaired=drop_unpaired,
                           deduplicate = deduplicate)

        if doplot:
            _ = plot_pair_distances(self.cf, pair_type = pair_type, bins=50, log_scale=False)
        return self.cf


    
    def match_quadruplets(self):
        """
        Group paired peaks into quadruplets: the 4 reflections of one +-(hkl)
        family over 360 degrees, i.e. g at omega_a, its horizontal mate g at
        omega_b, and -g at omega_a + 180 and omega_b + 180.

        The 4 peaks are linked by the three pair types: each type pairs them
        two by two (omega, eta and horizontal pairs are three disjoint
        matchings of the same 4 peaks). Two pair types are enough to close the
        4-cycle; the third one, when present, checks the diagonals.

        Uses every pair type found in self.cf ('omega_pair_id', 'eta_pair_id',
        'horizontal_pair_id'); at least two are needed. Candidate quadruplets
        come from the 4-cycles of each combination of two pair types. A peak
        can end up in two candidates when the pair types disagree; conflicts
        are resolved greedily: first the candidates confirmed by the most pair
        types, then the smallest g-vector spread (see _quadruplet_spread), and
        a candidate is kept only if its 4 peaks are still free.

        Writes a column 'quadruplet_id' to self.cf:
            -1  : peak not part of any quadruplet
            k   : peak belongs to quadruplet k  (each value appears exactly 4 times)

        Returns
        -------
        quadruplets : (M, 4) int array of cf indices. Each row is
                      [p, omega mate of p, eta mate of p, horizontal mate of p]
                      where p is the lowest index of the 4. The mates are those
                      expected from the Friedel relations, so a mate is in its
                      column even if that pair type was not matched.
        """
        cf = self.cf
        self.logger.info('--- QUADRUPLET SEARCH ---')

        # -- 0. Pair types present ---------------------------------------------
        types = [pt for pt in _QUAD_PAIR_TYPES if pt + '_pair_id' in cf.titles]
        if len(types) < 2:
            raise RuntimeError(
                'Quadruplets need at least two pair types, found: {}. Run '
                'match_friedel_pairs(_by_chunks) for omega, eta or horizontal '
                'pairs first.'.format(types))
        self.logger.info('  Pair types used : %s', ', '.join(types))
        mates = dict((pt, _pair_mates(cf, pt)) for pt in types)

        # -- 1. Candidates: 4-cycles of each combination of two pair types -----
        cands = []
        for i, ta in enumerate(types):
            for tb in types[i + 1:]:
                quads = _quadruplet_cycles(mates[ta], mates[tb], ta, tb)
                self.logger.info('  4-cycles %s + %s : %d', ta, tb, len(quads))
                cands.append(quads)
        cands = np.concatenate(cands, axis=0)
        # the same quadruplet is found by every combination that closes it
        cands = np.unique(cands, axis=0)
        n_cand = len(cands)
        self.logger.info('  Unique candidates : %d', n_cand)

        # -- 2. Quality: number of pair types consistent, g-vector spread ------
        n_links = np.zeros(n_cand, dtype=int)
        for pt in types:
            n_links += _quadruplet_links(cands, mates[pt], pt)
        spread = _quadruplet_spread(cf, cands)
        for k in range(2, len(types) + 1):
            self.logger.info('  Candidates confirmed by %d pair types : %d',
                             k, (n_links == k).sum())

        # -- 3. Resolve conflicts (peaks shared by two candidates) -------------
        order = np.lexsort((spread, -n_links))
        keep = _greedy_disjoint(cands[order], cf.nrows)
        quad_arr = cands[order][keep]
        quad_arr = quad_arr[np.argsort(quad_arr[:, 0], kind='stable')]
        n_quads = len(quad_arr)
        if n_quads < n_cand:
            self.logger.info('  NOTE: %d candidate(s) dropped (peaks shared '
                             'with a better quadruplet)', n_cand - n_quads)

        # -- 4. Write quadruplet_id column -------------------------------------
        quad_id_col = np.full(cf.nrows, -1, dtype=int)
        quad_id_col[quad_arr.ravel()] = np.repeat(np.arange(n_quads), 4)
        if 'quadruplet_id' in cf.titles:
            cf.getcolumn('quadruplet_id')[:] = quad_id_col
        else:
            cf.addcolumn(quad_id_col, 'quadruplet_id')

        # -- 5. Summary --------------------------------------------------------
        n_peaks_in = 4 * n_quads
        I_total    = cf.sum_intensity.sum()
        I_quad     = cf.sum_intensity[quad_id_col > -1].sum()
        self.logger.info('  Quadruplets found : %d', n_quads)
        self.logger.info('  Peaks assigned    : %d / %d (%.1f%%)',
            n_peaks_in, cf.nrows, 100.0 * n_peaks_in / max(cf.nrows, 1))
        self.logger.info('  Intensity covered : %.1f%%',
            100.0 * I_quad / I_total if I_total > 0 else 0.0)

        return quad_arr

    
    # ------------------------------------------------------------------
    #  High-level helpers
    # ------------------------------------------------------------------
    def initialize_peaksubsets(self, chunk_type='scans', n_eta_bins=None, reset=False):
        """ Initialization and checks for match_friedel_pairs_by_chunks(): """

        # identify chunking scheme and pair_type
        assert chunk_type in _CHUNK_PAIR_TYPE, "chunk_type must be one of " + str(sorted(_CHUNK_PAIR_TYPE))
        self.logger.info('Chunk type for pairing: %s', chunk_type)
        pair_type = _CHUNK_PAIR_TYPE[chunk_type]

        # initialize peaksubset and sort accordingly with pair_type
        if self.PeakSubsets is None or reset:
            logger.info('reset Peaksubsets with %d eta bins', n_eta_bins)
            self.PeakSubsets = None
            self.set_peak_subsets(n_eta_bins)
            
        self.sort_peak_subsets(pair_type)
        Psub = self.PeakSubsets
        
        LUT         = getattr(Psub, chunk_type+'_LUT', None)
        pairs_list  = getattr(Psub, chunk_type+'_subsets', None)
        valid_pairs = getattr(Psub, 'valid_'+chunk_type+'_subsets', None)

        if (pair_type) == 'omega' and Psub.is_half_acquisition:
            raise ValueError(
                    "Half acquisition. Cannot find omega pairs.")
        if LUT is None:
            raise RuntimeError(
                'Lookup table not found in PeakSubsets')
        if pairs_list is None:
            raise RuntimeError(
                'Pairs list not found in PeakSubsets')
        if valid_pairs is None:
            raise RuntimeError(
                'No list of valid subset in PeakSubsets.'
                'Run self.PeakSubsets.find_valid_subsets()') 
            
        return pairs_list, valid_pairs, LUT


        
    def estimate_search_scales(self, subsets, pair_type='omega', n_threads=-1,
                               min_pairs=100, target_pairs=20000, max_refs=20000):
        """
        Pilot search with the tolerances (scales = tolerances) on an iterable
        of (idx1, idx2) subsets, then dispersion of the g-vector residuals of
        the pairs found (see _gvec_residuals). Sets and returns self.scales =
        {'ang_g': 3 sigma_ang_g, 'dg_rel': 3 sigma_dg_rel}, or None (scales =
        tolerances) if fewer than min_pairs pairs are found.
        The pilot pairs are those accepted by the tolerances: sigma is
        truncated at the tolerances.
        Subsets are searched in the given order until target_pairs pairs are
        found (relative error on sigma ~ 1/sqrt(2 N): 0.5 % for 20000 pairs).
        At most max_refs random reference peaks are searched per subset. The
        pilot uses greedy assignment without intensity_weight: the scales only
        describe the g-vector geometry.
        """
        kw = self._pairing_kwargs(n_threads=n_threads, verbose=False, t_max=None)
        kw.update(scales=None, intensity_weight=None, assignment='greedy')
        rng = np.random.RandomState(0)
        i1, i2 = [np.zeros(0, dtype=int)], [np.zeros(0, dtype=int)]
        n_found = 0
        for idx1, idx2 in subsets:
            if len(idx1) > max_refs:
                idx1 = np.sort(rng.choice(idx1, max_refs, replace=False))
            out = match_pairs(self.cf, idx1, idx2, pair_type=pair_type, **kw)
            i1.append(out['idx'][0::2])
            i2.append(out['idx'][1::2])
            n_found += len(i1[-1])
            if n_found >= target_pairs:
                break
        i1, i2 = np.concatenate(i1), np.concatenate(i2)
        if len(i1) < min_pairs:
            self.logger.warning('autoscale: only %d pilot pairs, scales = '
                                'tolerances', len(i1))
            self.scales = None
            return None
        sig_ang, sig_dg = _gvec_residuals(self.cf, i1, i2, pair_type)
        self.scales = {'ang_g': 3. * float(sig_ang), 'dg_rel': 3. * float(sig_dg)}
        self.logger.info('autoscale: %d pilot pairs, sigma_ang_g = %.4f deg, '
                         'sigma_dg_rel = %.2e -> scales %s', len(i1), sig_ang,
                         sig_dg, self.scales)
        return self.scales

    def _pairing_kwargs(self, n_threads=1, verbose=False, t_max=120,
                        warn_saturated=True):
        """ keyword arguments of match_pairs from the indexer settings """
        return dict(tol_eta      = self.tol_eta,
                    tol_logI     = self.tol_logI,
                    tol_ang_g    = self.tol_ang_g,
                    tol_dg_rel   = self.tol_dg_rel,
                    k_neighbours = self.k_neighbours,
                    intensity_weight  = self.intensity_weight,
                    assignment   = self.assignment,
                    max_component_size = self.max_component_size,
                    scales       = self.scales,
                    n_threads    = n_threads,
                    t_max        = t_max,
                    warn_saturated = warn_saturated,
                    verbose      = verbose)

    def run_pairing(self, idx1, idx2,
                    pair_type='omega',
                    filter_mode = None,
                    t_max = 120,
                    n_threads = -1):
        """ class-level launcher for match_pairs.
        t_max: time limit (s), default 120; None: no limit (see match_pairs).
        filter_mode: ignored, kept for backward compatibility """

        verbose = self.logger.getEffectiveLevel() < 30
        results = match_pairs(self.cf, idx1, idx2, pair_type=pair_type,
                              **self._pairing_kwargs(n_threads, verbose, t_max))
        self.outputs.append(results)

        
    def merge_outputs(self, cf_target=None, pair_type='omega',
                      drop_broken=False, drop_unpaired = False, deduplicate=False):
        """
        Merge all dicts of pair_ids in self.outputs into self.cf.
        For chunk-based matching, pair-id labels are made globally unique
        across chunks.

        Parameters
        ----------
        cf_target     : columnfile to write into (defaults to self.cf)
        pair_type     : 'omega', 'eta' or 'horizontal'
        drop_broken   : bool -- if True, remove singleton pair_ids from cf
        drop_unpaired : bool -- if True, remove non-paired peaks from cf
        """
        if cf_target is None:
            cf_target = self.cf

        # add pair_id column (or reset it if already there)
        label_col_name = '{}_pair_id'.format(pair_type)
        cf_target.addcolumn(np.full(cf_target.nrows, -1, dtype=int), label_col_name)
        label_col = cf_target.getcolumn(label_col_name)

        self.logger.info('--- MERGING OUTPUTS  [%s-pair] ---', pair_type)
        self.logger.info('  %d chunk(s) to merge  (%d peaks total)',
            len(self.outputs), cf_target.nrows)

        valid_outputs = [o for o in self.outputs if len(o['idx']) > 0]

        if valid_outputs:
            # -- collect all candidates ----------------------------------------
            # idx_ref and idx_partner are the two interleaved entries per pair
            # rank by distance in the search space (same metric as the
            # matching); 'd_gv' for outputs that have no 'dist'
            cand_dist  = np.concatenate([o.get('dist', o['d_gv'])[0::2]
                                         for o in valid_outputs])
            cand_i1    = np.concatenate([o['idx'][0::2]     for o in valid_outputs])
            cand_i2    = np.concatenate([o['idx'][1::2]     for o in valid_outputs])

            n_cand = len(cand_dist)
            self.logger.info('  %d candidate pairs from %d chunks',
                             n_cand, len(valid_outputs))

            # -- deduplicate exact duplicates first (same i1, i2 pair) --------
            # sort by (i1, i2) then keep the one with smallest gvec_dist
            if deduplicate:
                lex_order  = np.lexsort((cand_dist, cand_i2, cand_i1))
                cand_dist  = cand_dist[lex_order]
                cand_i1    = cand_i1[lex_order]
                cand_i2    = cand_i2[lex_order]
                # first occurrence after lex sort has the smallest dist for each (i1,i2)
                pair_keys        = np.stack([cand_i1, cand_i2], axis=1)
                _, unique_pairs  = np.unique(pair_keys, axis=0, return_index=True)
                cand_dist  = cand_dist[unique_pairs]
                cand_i1    = cand_i1[unique_pairs]
                cand_i2    = cand_i2[unique_pairs]

                n_unique = len(cand_dist)
                self.logger.info('  %d unique candidate pairs after deduplication',
                                 n_unique)
            
                # -- greedy matching: sort by quality, accept if both peaks free ---
                quality_order = np.argsort(cand_dist)
                cand_dist     = cand_dist[quality_order]
                cand_i1       = cand_i1[quality_order]
                cand_i2       = cand_i2[quality_order]

                free = np.ones(cf_target.nrows, dtype=bool)
                both_free  = free[cand_i1] & free[cand_i2]
            
                # iterate in quality order and fix the sequential dependency with a small loop
                # (sequential because accepting pair k changes freedom for pair k+1)
                accepted   = np.zeros(n_unique, dtype=bool)

                for k in range(n_unique):
                    i1k, i2k = cand_i1[k], cand_i2[k]
                    if free[i1k] and free[i2k]:
                        accepted[k]  = True
                        free[i1k]    = False
                        free[i2k]    = False

                n_accepted = accepted.sum()
                self.logger.info('  %d pairs accepted by greedy matching', n_accepted)

                # -- assign globally unique pair_ids and scatter into label_col ---
                pair_ids         = np.arange(n_accepted)
                accepted_i1      = cand_i1[accepted]
                accepted_i2      = cand_i2[accepted]
            else:
                n_accepted   = len(cand_i1)
                pair_ids     = np.arange(n_accepted)
                accepted_i1  = cand_i1
                accepted_i2  = cand_i2
        
            label_col[accepted_i1] = pair_ids
            label_col[accepted_i2] = pair_ids
            next_id = n_accepted

        # -- validation ----------------------------------------------------
        paired  = label_col[label_col != -1]
        n_total = cf_target.nrows
        I_total = cf_target.sum_intensity.sum()

        if len(paired) > 0:
            counts     = np.bincount(paired)
            singletons = (counts == 1).sum()

            if singletons > 0:
                self.logger.warning('  %d pair_id(s) appear only once -- broken pairs',
                    singletons)
                if drop_broken:
                    # identify broken pair_ids and reset to -1
                    broken_ids  = np.where(counts == 1)[0]
                    broken_mask = np.isin(label_col, broken_ids)
                    label_col[broken_mask] = -1
                    self.logger.info('  %d peaks reassigned to -1', broken_mask.sum())
            else:
                self.logger.info('  OK: all pair_ids appear exactly twice')

        paired_mask = label_col != -1
        n_paired    = paired_mask.sum()
        I_paired    = cf_target.sum_intensity[paired_mask].sum()
        self.logger.info('  %d pairs, %d peaks paired (%.1f%%)',
            int(n_paired//2), n_paired, 100.0 * n_paired / n_total)
        self.logger.info('  %.1f%% of total intensity matched',
            100.0 * I_paired / I_total)

        if drop_unpaired:
            self.logger.info('FILTERING: %d peaks not matching in any pair -> remove from cf',
                (~paired_mask).sum())
            cf_target.filter(paired_mask)
            self.logger.info('Done')
            

# ---------------------------------------------
#  Friedel Pair Indexing Helpers
# ---------------------------------------------
def _wrap_eta(eta):
    return (eta + 180.0) % 360.0 - 180.0    # maps to (-180, 180]

def _search_space(cf, idx, scale_ang_g, scale_dg_rel, tol_eta, flip=None):
    """
    Builds the search space for friedel pairs: g-vector direction, g-vector
    norm and sign of eta, each divided by a scale. The scales are the
    tolerances (default), or 3 sigma of pilot pairs with autoscale (see
    FriedelPairIndexer.estimate_search_scales). The distances below are
    given for scales = tolerances.

    Columns (N, 5):
      0-2 : unit vector g/|g|, divided by the chord 2*sin(scale_ang_g/2).
            The chord between unit vectors at angle a is 2*sin(a/2), so a
            mate within tol_ang_g is within 1 on these three axes.
      3   : ln|g| / scale_dg_rel (relative difference of norms)
      4   : clip(sin(eta) / tol_eta[rad], -1, 1). Discriminates the sign of
            eta: the omega-mate and the eta-mate of a peak have the same g and
            differ only by this sign. A mate within tol_eta of the expected eta
            is within 1 on this axis; a mate of the wrong sign is at 2, except
            within tol_eta of eta = 0 / 180 deg where the sign is unstable.
    A mate within all three tolerances is therefore within sqrt(3) of the
    reference peak. Intensity is not used.

    Parameters
    ----------
    idx          : index array into cf
    scale_ang_g  : float -- angle between g-vectors (degrees)
    scale_dg_rel : float -- relative difference of g-vector norms
    tol_eta      : float -- eta tolerance (degrees)
    flip      : None | 'omega' | 'eta' | 'horizontal'.
                Flip partner space for omega, eta or horizontal pairs search
    Returns
    -------
    space   : (N, 5) array
    """
    g   = np.column_stack([cf.gx[idx], cf.gy[idx], cf.gz[idx]])
    eta = cf.eta[idx]

    if flip == 'omega':
        g   = -g
        eta = _wrap_eta(180.0 - eta)
    elif flip == 'eta':
        g   = -g
        eta = _wrap_eta(180.0 + eta)
    elif flip == 'horizontal':
        eta = _wrap_eta(-eta)

    gnorm = np.sqrt((g * g).sum(axis=1))
    chord = 2. * np.sin(np.radians(scale_ang_g) / 2.)
    sign_eta = np.clip(np.sin(np.radians(eta)) / np.radians(tol_eta), -1., 1.)

    space = np.column_stack([
        g / np.maximum(gnorm, 1e-12)[:, None] / chord,
        np.log(np.maximum(gnorm, 1e-12)) / scale_dg_rel,
        sign_eta])
    return space

def _physical_pair_distance(cf, idx1, idx2, pair_type='omega'):
    """
    Physical distance in g-vector norm, eta and log(intensity) between matched pairs.

    Parameters
    ----------
    idx1 / idx2 : indices of paired subsets in cf
    pair_type   : 'eta', 'omega' or 'horizontal'

    Returns
    -------
    d_gvec, d_eta, d_logI
    """
    # g-vector distance :(hkl),-(hkl) pairs: g + -g ~ 0, horizontal: g - g ~ 0
    s = -1 if pair_type == 'horizontal' else 1
    dgx = cf.gx[idx1] + s * cf.gx[idx2]
    dgy = cf.gy[idx1] + s * cf.gy[idx2]
    dgz = cf.gz[idx1] + s * cf.gz[idx2]
    d_gvec = np.sqrt(dgx**2 + dgy**2 + dgz**2)
    # eta distance
    if pair_type == 'omega':
        diff = cf.eta[idx1] - (180-cf.eta[idx2])   # absolute difference without modulo 
        d_eta = np.abs( _wrap_eta(diff) )          # wrap to [-180,180)
    elif pair_type == 'horizontal':
        diff = cf.eta[idx1] + cf.eta[idx2]
        d_eta = np.abs( _wrap_eta(diff) )
    else:
        diff = cf.eta[idx1] - (180+cf.eta[idx2])
        d_eta = np.abs( _wrap_eta(diff) )
    # logI distance (intensity mismatch)
    logI_1 = np.log10(cf.sum_intensity[idx1])
    logI_2 = np.log10(cf.sum_intensity[idx2])
    d_logI = np.abs(logI_1 - logI_2)
    
    return d_gvec, d_eta, d_logI

def _gvec_angle_and_dnorm(cf, idx1, idx2, pair_type='omega'):
    """
    Angle (degrees) between g1 and the expected mate direction (-g2, or g2 for
    horizontal pairs), and relative difference of g-vector norms |ln|g1| - ln|g2||.
    """
    s = 1 if pair_type == 'horizontal' else -1
    g1 = np.column_stack([cf.gx[idx1], cf.gy[idx1], cf.gz[idx1]])
    g2 = s * np.column_stack([cf.gx[idx2], cf.gy[idx2], cf.gz[idx2]])
    n1 = np.sqrt((g1 * g1).sum(axis=1))
    n2 = np.sqrt((g2 * g2).sum(axis=1))
    cosa = (g1 * g2).sum(axis=1) / np.maximum(n1 * n2, 1e-24)
    angle = np.degrees(np.arccos(np.clip(cosa, -1., 1.)))
    d_rel = np.abs(np.log(np.maximum(n1, 1e-12) / np.maximum(n2, 1e-12)))
    return angle, d_rel

def _filter_pairs_physical(cf, idx1, idx2, pair_type, tol_eta=1.0,
                           tol_logI=np.inf):
    """
    Filter candidate pairs using the tolerances that the search space does
    not test exactly: eta (the search space only keeps the sign of eta) and
    log10(intensity). The g-vector angle and norm tolerances are tested
    exactly in the search space (see _space_box_mask). There is no omega
    tolerance: g is computed with omega, so the g-vector angle tolerance
    already constrains omega, with the right conditioning (see
    _pair_angle_distance for the omega distance of matched pairs).
    Return bool mask on idx1, idx2 for pairs that pass all tolerances.
    """
    _, d_eta, d_logI = _physical_pair_distance(cf, idx1, idx2, pair_type)
    return (d_eta < tol_eta) & (d_logI < tol_logI)

def _space_box_mask(space1, space2, box_ang=1., box_dg=1.):
    """
    Exact g-vector tolerances, from the search space (see _search_space):
    |u1 - u2| <= box_ang on the unit-vector axes  <=>  angle <= tol_ang_g
    |ln|g1| - ln|g2|| <= box_dg on axis 3          <=>  norm mismatch <= tol_dg_rel
    box_ang, box_dg: the tolerances in search-space units (1 when the
    scales are the tolerances, see _box_size).
    """
    dv = space1 - space2
    return (((dv[:, :3]**2).sum(axis=1) <= box_ang**2) &
            (np.abs(dv[:, 3]) <= box_dg))

def _box_size(tol_ang_g, tol_dg_rel, scales):
    """
    Search-space scales and the tolerance box in search-space units.
    scales: None (scales = tolerances) or dict {'ang_g': deg, 'dg_rel': rel}.
    Returns scale_ang_g, scale_dg_rel, box_ang, box_dg
    """
    if scales is None:
        return tol_ang_g, tol_dg_rel, 1., 1.
    s_ang, s_dg = scales['ang_g'], scales['dg_rel']
    box_ang = np.sin(np.radians(tol_ang_g) / 2.) / np.sin(np.radians(s_ang) / 2.)
    return s_ang, s_dg, box_ang, tol_dg_rel / s_dg

def _gvec_residuals(cf, idx1, idx2, pair_type='omega'):
    """
    Per-axis dispersion of g-vector residuals of matched pairs:
    sigma_ang_g  = rms(angle) / sqrt(2) (degrees): the angle between g1 and
                   the mate direction has two tangential components
    sigma_dg_rel = rms(ln|g1| - ln|g2|)
    rms includes a systematic offset, if any.
    """
    angle, d_rel = _gvec_angle_and_dnorm(cf, idx1, idx2, pair_type)
    return (np.sqrt(np.mean(angle**2) / 2.), np.sqrt(np.mean(d_rel**2)))

def _wrong_omegas(cf, idx1, idx2, tol=1e-4):
    """ remove dubious pairs for eta pairing"""
    diff = cf.omega[idx1] - cf.omega[idx2]
    wrong =  np.abs(_wrap_eta(diff)) < tol
    return wrong

def _kdtree_query(tree, x, k, dist_max, n_threads=1):
    """cKDTree.query with threads when scipy supports it (workers: scipy >= 1.6,
    n_jobs: scipy < 1.6). Always returns 2D arrays (len(x), k)."""
    try:
        d, j = tree.query(x, k=k, distance_upper_bound=dist_max,
                          workers=n_threads)
    except TypeError:
        try:
            d, j = tree.query(x, k=k, distance_upper_bound=dist_max,
                              n_jobs=n_threads)
        except TypeError:
            d, j = tree.query(x, k=k, distance_upper_bound=dist_max)
    return d.reshape(len(x), -1), j.reshape(len(x), -1)

def _greedy_match(rows, cols, cost):
    """
    Greedy 1-to-1 matching on candidate edges (rows[i], cols[i], cost[i]):
    edges are taken by increasing cost (ties: lowest row, then lowest col)
    and accepted when both peaks are still free.

    Vectorised: edges are sorted once; then each round accepts every edge
    that is the first (best) edge of its row AND of its column, and removes
    the edges touching a peak matched in this round. Such an edge is
    accepted by the sequential loop too, so the result is the same.

    Returns rows, cols of the accepted edges.
    """
    if len(rows) == 0:
        return np.zeros(0, dtype=int), np.zeros(0, dtype=int)
    order = np.lexsort((cols, rows, cost))
    rows, cols = rows[order], cols[order]
    nr, nc = rows.max() + 1, cols.max() + 1
    out_r, out_c = [], []
    while len(rows):
        pos = np.arange(len(rows))
        # first edge of each row / column: write in reverse order, last write wins
        first_r = np.full(nr, -1, dtype=int)
        first_r[rows[::-1]] = pos[::-1]
        first_c = np.full(nc, -1, dtype=int)
        first_c[cols[::-1]] = pos[::-1]
        acc = (first_r[rows] == pos) & (first_c[cols] == pos)
        out_r.append(rows[acc])
        out_c.append(cols[acc])
        used_r = np.zeros(nr, dtype=bool)
        used_r[rows[acc]] = True
        used_c = np.zeros(nc, dtype=bool)
        used_c[cols[acc]] = True
        keep = ~used_r[rows] & ~used_c[cols]
        rows, cols = rows[keep], cols[keep]
    return np.concatenate(out_r), np.concatenate(out_c)

def _optimal_match(rows, cols, cost, max_component_size=2000):
    """
    Optimal 1-to-1 matching on candidate edges (rows[i], cols[i], cost[i]).
    The candidate graph is split into connected components. A component with
    a single edge is accepted as is. For the others, linear_sum_assignment
    on the dense component matrix (missing edges: prohibitive cost) gives
    the largest number of pairs, then the lowest total cost.

    The dense matrix of a component with n peaks takes ~ (n/2)^2 * 8 bytes
    and linear_sum_assignment ~ n^3 time. Components are small for random
    orientations, but on textured or mosaic samples candidates chain into
    giant components (thousands to tens of thousands of peaks). Components
    with more than max_component_size peaks (rows + columns) are therefore
    matched with _greedy_match instead. None: no limit.

    Returns rows, cols of the accepted edges, and the number of components
    matched with the greedy fallback.
    """
    if len(rows) == 0:
        return np.zeros(0, dtype=int), np.zeros(0, dtype=int), 0
    nr, nc = rows.max() + 1, cols.max() + 1
    graph = scipy.sparse.coo_matrix(
        (np.ones(len(rows)), (rows, nr + cols)), shape=(nr + nc, nr + nc))
    _, label = scipy.sparse.csgraph.connected_components(graph, directed=False)
    comp = label[rows]
    n_edges = np.bincount(comp)
    single = n_edges[comp] == 1
    out_r, out_c = [rows[single]], [cols[single]]
    multi = np.nonzero(~single)[0]
    multi = multi[np.argsort(comp[multi], kind='mergesort')]
    cm = comp[multi]
    bounds = np.r_[0, np.nonzero(np.diff(cm))[0] + 1, len(cm)]
    big = 1e3 * (np.abs(cost).max() + 1.) * (n_edges.max() + 1)
    n_nodes = np.bincount(label)              # peaks (rows + columns) per component
    fallback = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b == a:          # no component with more than one edge
            continue
        e = multi[a:b]
        if max_component_size is not None and \
                n_nodes[comp[e[0]]] > max_component_size:
            fallback.append(e)
            continue
        ur, ir = np.unique(rows[e], return_inverse=True)
        uc, ic = np.unique(cols[e], return_inverse=True)
        m = np.full((len(ur), len(uc)), big)
        m[ir, ic] = cost[e]
        i, j = scipy.optimize.linear_sum_assignment(m)
        ok = m[i, j] < big
        out_r.append(ur[i[ok]])
        out_c.append(uc[j[ok]])
    if fallback:
        # components are disjoint: one greedy call on all their edges
        e = np.concatenate(fallback)
        gr, gc = _greedy_match(rows[e], cols[e], cost[e])
        out_r.append(gr)
        out_c.append(gc)
    return np.concatenate(out_r), np.concatenate(out_c), len(fallback)

def match_pairs(cf, idx1, idx2,
                pair_type='omega',
                tol_eta=0.5,
                tol_logI=np.inf,
                tol_ang_g=1.0,
                tol_dg_rel=0.01,
                k_neighbours=8,
                intensity_weight=None,
                assignment='greedy',
                max_component_size=2000,
                scales=None,
                n_threads=1,
                block_size=500000,
                t_max=120,
                warn_saturated=True,
                warn_timeout=True,
                verbose=True):
    """
    Find Friedel pairs between two subsets of cf defined by idx1, idx2.
    Does NOT write to cf: returns a result dict

    Method (one KD-tree pass, greedy matching by distance):
      0. mutual nearest neighbours (k=1 query in both directions) that pass
         the tolerances are accepted at once: such an edge is the shortest
         of its row and of its column, so step 2 would accept it anyway.
      1. for the remaining peaks, query the k_neighbours nearest candidates
         within dist_max = sqrt(3) (the ball that contains the tolerance box,
         see _search_space), by blocks of rows; keep only the candidates that
         pass all tolerances (exact g angle / norm in the search space, then
         eta, omega, intensity).
      2. greedy 1-to-1 matching of the candidates, shortest distance first
         (_greedy_match). A candidate that fails a tolerance never blocks a
         peak, and every peak can still be paired with its next candidate.

    Parameters
    ----------
    cf          : ImageD11 columnfile (read-only)
    idx1, idx2  : int arrays -- indices into cf defining the two subsets
    pair_type   : 'omega', 'eta' or 'horizontal'
    tol_eta     : float -- eta angle tolerance (degrees)
    tol_logI    : float -- log10(intensity) tolerance (np.inf to ignore)
    tol_ang_g   : float -- angle between g1 and the expected mate direction (degrees)
    tol_dg_rel  : float -- relative difference of g-vector norms (see FriedelPairIndexer)
    k_neighbours: int -- max number of candidates per peak. It only caps
                  memory (N * k candidates); it must exceed the number of
                  candidates within the tolerances (clusters of near-identical
                  peaks in 2D scanning data). A warning is logged when the
                  k-th candidate of a peak still passes the tolerances.
    intensity_weight : None | float -- weight of the intensity mismatch in
                  the matching cost:
                      cost = distance + intensity_weight * |ln(I1/I2)|
                  The distance is in search-space units, where 1 is one
                  tolerance (see _search_space). E.g. 0.3: an intensity ratio
                  of e (x2.7) costs as much as 0.3 tolerance.
                  None (default): intensity is not used for matching (only
                  as a filter, with tol_logI).
                  Useful for clusters of near-identical candidates (2D peaks
                  of the same reflection over neighbouring dty). The intensity
                  ratio of the two peaks of a pair also changes with absorption
                  and beam profile: keep the weight moderate (<= 1). On the
                  test simulation, 0.3-1 works; 3 lets intensity override the
                  geometry (wrong hkl pairs).
    assignment  : 'greedy' | 'optimal' -- one-to-one matching of the
                  candidates.
                  'greedy' (default): lowest cost first (_greedy_match).
                  'optimal': per connected group of candidates, the largest
                  number of pairs, then the lowest total cost
                  (scipy.optimize.linear_sum_assignment, _optimal_match).
                  Finds a few more pairs; with intensity_weight it also
                  resolves clusters better. About 40 % slower.
    max_component_size : None | int -- with assignment='optimal', groups of
                  connected candidates with more peaks than this are matched
                  with the greedy method (dense matrix memory ~ n^2, time
                  ~ n^3). Default 2000 (~ 10 MB, a few seconds per group).
                  Large groups occur on textured or mosaic samples, and grow
                  with k_neighbours and loose tolerances. None: no limit.
    scales      : None | dict {'ang_g': deg, 'dg_rel': rel} -- search-space
                  scales for the g direction and norm (see _search_space).
                  None (default): the tolerances. They only change how
                  candidates are ranked (and the unit of intensity_weight);
                  the tolerances still decide which candidates are accepted.
    n_threads   : int -- threads for the KD-tree queries (-1: all; needs
                  scipy >= 1.6, otherwise one thread)
    block_size  : int -- rows per KD-tree query block (memory)
    t_max       : None | float -- time limit (seconds). Checked after step 0
                  and after each block of step 1: when exceeded, the search
                  stops and the candidates found so far are matched (peaks of
                  the blocks not searched stay unpaired). The step in progress
                  is not interrupted, so a block (about 2-5 s per million
                  peaks) can run past the limit. Default 120 s; None: no limit.
    warn_saturated : bool -- log the k_neighbours warning (see above). The
                  count is always returned as 'n_saturated', so that chunk mode
                  can log one warning for all chunks.
    warn_timeout : bool -- log a warning when t_max stops the search. The
                  number of peaks not searched is always returned as
                  'n_timed_out' (chunk mode logs one warning for all chunks).
    verbose     : bool

    result dict: keys 'idx', 'pair_id', 'd_gv', 'dist'
                 idx     : (2*N,), interleaved pairs indices [r0,p0,r1,p1,...]
                 pair_id : (2*N,), unique pair identifier
                 d_gv    : (2*N,), |g1 +/- g2| (Angstrom^-1)
                 dist    : (2*N,), distance in the search space
    """
    def _print(msg):
        if verbose:
            print(msg)

    idx1 = np.asarray(idx1, dtype=int)
    idx2 = np.asarray(idx2, dtype=int)
    s_ang, s_dg, box_ang, box_dg = _box_size(tol_ang_g, tol_dg_rel, scales)
    # corner of the tolerance box (sqrt(3) when scales = tolerances)
    dist_max = np.sqrt(box_ang**2 + box_dg**2 + 1.)
    n_total  = min(len(idx1), len(idx2))
    _print('\n{}\n  FRIEDEL PAIR SEARCH  [{}]\n{}'.format('-' * 50, pair_type, '-' * 50))
    _print('  Subsets    : {} + {} peaks'.format(len(idx1), len(idx2)))
    _print('  Tolerances : angle={} deg  dg_rel={}  eta={} deg  logI={}'.format(
            tol_ang_g, tol_dg_rel, tol_eta, tol_logI))

    empty = {'idx'    : np.array([], dtype=int),
             'pair_id': np.array([], dtype=int),
             'd_gv'   : np.array([], dtype=float),
             'dist'   : np.array([], dtype=float),
             'n_saturated': 0,
             'n_timed_out': 0}
    if n_total == 0:
        _print('  WARNING: empty subset -- returning empty output.')
        return empty

    t_start = _perf_counter()
    space1 = _search_space(cf, idx1, s_ang, s_dg, tol_eta)
    space2 = _search_space(cf, idx2, s_ang, s_dg, tol_eta, flip=pair_type)

    def _passes(r, c):
        ok = _space_box_mask(space1[r], space2[c], box_ang, box_dg)
        ok[ok] = _filter_pairs_physical(cf, idx1[r[ok]], idx2[c[ok]], pair_type,
                                        tol_eta, tol_logI)
        ok[ok] = ~_wrong_omegas(cf, idx1[r[ok]], idx2[c[ok]])
        return ok

    if assignment not in ('greedy', 'optimal'):
        raise ValueError("assignment must be 'greedy' or 'optimal'")

    # -- 0. mutual nearest neighbours ----------------------------------
    # greedy on distance only: such a pair is accepted anyway. Skipped when
    # the cost is not the distance (intensity_weight) or with optimal
    # assignment, which may pair these peaks differently.
    r0 = c0 = np.zeros(0, dtype=int)
    if intensity_weight is None and assignment == 'greedy':
        d12, j12 = _kdtree_query(scipy.spatial.cKDTree(space2), space1, 1, dist_max, n_threads)
        d21, j21 = _kdtree_query(scipy.spatial.cKDTree(space1), space2, 1,
                                 dist_max, n_threads)
        r0 = np.nonzero(np.isfinite(d12[:, 0]))[0]
        c0 = j12[r0, 0]
        mutual = np.isfinite(d21[c0, 0]) & (j21[c0, 0] == r0)
        r0, c0 = r0[mutual], c0[mutual]
        ok = _passes(r0, c0)
        r0, c0 = r0[ok], c0[ok]
        _print('  step 0 : {} mutual nearest neighbours accepted'.format(len(r0)))

    # -- 1. candidates for the remaining peaks -------------------------
    free1 = np.ones(len(idx1), dtype=bool)
    free1[r0] = False
    free2 = np.ones(len(idx2), dtype=bool)
    free2[c0] = False
    rows_left = np.nonzero(free1)[0]
    R, C, D = [], [], []
    n_saturated = 0
    n_timed_out = 0
    if free2.any() and len(rows_left):
        cols_left = np.nonzero(free2)[0]
        tree2_left = scipy.spatial.cKDTree(space2[cols_left])
        for b in range(0, len(rows_left), block_size):
            elapsed = _perf_counter() - t_start
            if t_max is not None and elapsed > t_max:
                n_timed_out = len(rows_left) - b
                if warn_timeout:
                    logger.warning(
                        'match_pairs timed out after %.1f s: %d of %d peaks not '
                        'searched stay unpaired. Increase t_max, tighten the '
                        'tolerances or use chunks.', elapsed,
                        n_timed_out, len(idx1))
                break
            rb = rows_left[b:b + block_size]
            d, j = _kdtree_query(tree2_left, space1[rb], k_neighbours,
                                 dist_max, n_threads)
            found = np.isfinite(d)
            # saturated: the k-th (farthest) candidate still passes the
            # tolerances, so a farther one might too
            last = np.nonzero(found[:, -1])[0]
            if len(last):
                n_saturated += int(_passes(rb[last], cols_left[j[last, -1]]).sum())
            r = rb[np.nonzero(found)[0]]
            c = cols_left[j[found]]
            d = d[found]
            ok = _passes(r, c)
            R.append(r[ok]); C.append(c[ok]); D.append(d[ok])
    if n_saturated > 0 and warn_saturated:
        logger.warning('%d peaks have %d or more candidates within the '
                       'tolerances: some pairs may be missed. Increase '
                       'k_neighbours or tighten the tolerances.',
                       n_saturated, k_neighbours)

    # -- 2. greedy matching --------------------------------------------
    if R:
        r, c, d = np.concatenate(R), np.concatenate(C), np.concatenate(D)
    else:
        r, c, d = (np.zeros(0, dtype=int), np.zeros(0, dtype=int),
                   np.zeros(0, dtype=float))
    cost = d
    if intensity_weight is not None and len(r):
        dlnI = np.abs(np.log(np.maximum(cf.sum_intensity[idx1[r]], 1e-10)) -
                      np.log(np.maximum(cf.sum_intensity[idx2[c]], 1e-10)))
        cost = d + float(intensity_weight) * dlnI
    if assignment == 'optimal':
        r1, c1, n_fallback = _optimal_match(r, c, cost, max_component_size)
        if n_fallback:
            logger.info('%d candidate group(s) larger than max_component_size=%s '
                        'peaks matched with the greedy method', n_fallback,
                        max_component_size)
    else:
        r1, c1 = _greedy_match(r, c, cost)
    _print('  step 1-2 : {} pairs from {} candidates'.format(len(r1), len(r)))

    rows = np.concatenate([r0, r1])
    cols = np.concatenate([c0, c1])
    n_pairs = len(rows)
    _print('  Total pairs : {} / {}  ({:.1f} s)'.format(
        n_pairs, n_total, _perf_counter() - t_start))
    if n_pairs < 1:
        _print('  WARNING: No pairs found -- returning empty output.')
        empty['n_saturated'] = n_saturated
        empty['n_timed_out'] = n_timed_out
        return empty

    idx1_paired = idx1[rows]
    idx2_paired = idx2[cols]
    dist = np.sqrt(((space1[rows] - space2[cols])**2).sum(axis=1))
    d_gv, _, _ = _physical_pair_distance(cf, idx1_paired, idx2_paired, pair_type)

    # interleave [ref0, partner0, ref1, partner1, ...]
    local_ids = np.arange(n_pairs)
    idx_out  = np.empty(2 * n_pairs, dtype=int)
    pid_out  = np.empty(2 * n_pairs, dtype=int)
    dgv_out  = np.empty(2 * n_pairs, dtype=float)
    dist_out = np.empty(2 * n_pairs, dtype=float)
    idx_out[0::2]  = idx1_paired;  idx_out[1::2]  = idx2_paired
    pid_out[0::2]  = local_ids;    pid_out[1::2]  = local_ids
    dgv_out[0::2]  = d_gv;         dgv_out[1::2]  = d_gv
    dist_out[0::2] = dist;         dist_out[1::2] = dist

    return {'idx'    : idx_out,
            'pair_id': pid_out,
            'd_gv'   : dgv_out,
            'dist'   : dist_out,
            'n_saturated': n_saturated,
            'n_timed_out': n_timed_out}


def _worker_match_pairs(args):
    """
    Module-level worker function for parallelised chunk pairing.
    kwargs may hold 'deadline' (time.time() value, or None): a chunk
    started after it is skipped ('skipped' in the output), otherwise its
    t_max is cut to the time left.
    """
    pid, idx1, idx2, pair_type, kwargs = args
    kwargs = dict(kwargs)
    deadline = kwargs.pop('deadline', None)
    skipped = False
    if deadline is not None:
        left = deadline - time.time()
        if left <= 0:
            idx1, idx2 = idx1[:0], idx2[:0]
            skipped = True
        else:
            t_max = kwargs.get('t_max')
            kwargs['t_max'] = left if t_max is None else min(t_max, left)
    out = match_pairs(_shared_cf, idx1, idx2, pair_type=pair_type, **kwargs)
    out['skipped'] = skipped
    return pid, out

def _worker_initializer():
    """Re-trigger numba JIT warm-up in the child process."""
    import numba
    numba.get_num_threads()  # forces TBB reinit in the child
    
# ---------------------------------------------
# Quadruplet helpers
# ---------------------------------------------
# pair types in the column order of the quadruplet array (column 0 is the peak)
_QUAD_PAIR_TYPES = ('omega', 'eta', 'horizontal')
# expected sign of g relative to the peak in column 0
_QUAD_GSIGN = np.array([1., -1., -1., 1.])


def _pair_mates(cf, pair_type):
    """ (nrows,) array: index of the pair_type mate of each peak, -1 if none """
    mate = np.full(cf.nrows, -1, dtype=np.intp)
    idx1, idx2 = get_pairs(cf, pair_type)
    mate[idx1] = idx2
    mate[idx2] = idx1
    return mate


def _follow(mate, idx):
    """ mate[idx], -1 where idx is -1 """
    out = np.full(len(idx), -1, dtype=np.intp)
    ok = idx > -1
    out[ok] = mate[idx[ok]]
    return out


def _quadruplet_cycles(mate_a, mate_b, type_a, type_b):
    """
    4-cycles p -a- x -b- y -a- z -b- p of two pair types, one row per cycle.

    In a quadruplet, the three pair types pair the 4 peaks in three different
    ways, so x is the a-mate of p, z its b-mate and y its mate for the third
    type. Returns an (M, 4) array in the column order of _QUAD_PAIR_TYPES, with
    the lowest index of the 4 peaks in column 0.
    """
    p = np.arange(len(mate_a), dtype=np.intp)
    x = _follow(mate_a, p)
    y = _follow(mate_b, x)
    z = _follow(mate_a, y)
    w = _follow(mate_b, z)
    ok = (w == p) & (x > -1) & (y > -1) & (z > -1)
    ok &= (y != p) & (z != x)                 # 4 distinct peaks
    ok &= (p < x) & (p < y) & (p < z)         # each cycle once
    p, x, y, z = p[ok], x[ok], y[ok], z[ok]
    third = [t for t in _QUAD_PAIR_TYPES if t not in (type_a, type_b)][0]
    cols = {type_a: x, type_b: z, third: y}
    return np.column_stack([p] + [cols[t] for t in _QUAD_PAIR_TYPES])


def _quadruplet_links(quads, mate, pair_type):
    """ bool (M,): pair_type pairs the 4 peaks as expected (both edges) """
    c = 1 + _QUAD_PAIR_TYPES.index(pair_type)
    # pair_type pairs column 0 with column c, and the two other columns together
    o1, o2 = [i for i in (1, 2, 3) if i != c]
    return (mate[quads[:, 0]] == quads[:, c]) & (mate[quads[:, o1]] == quads[:, o2])


def _quadruplet_spread(cf, quads):
    """
    Spread of the 4 g-vectors of each quadruplet, after flipping -g to g:
    rms distance to their mean, divided by the norm of the mean (no unit).
    """
    g = np.stack([cf.gx[quads], cf.gy[quads], cf.gz[quads]], axis=-1)  # (M,4,3)
    g = g * _QUAD_GSIGN[None, :, None]
    gmean = g.mean(axis=1)
    rms = np.sqrt(((g - gmean[:, None, :])**2).sum(axis=-1).mean(axis=1))
    return rms / np.maximum(np.sqrt((gmean * gmean).sum(axis=-1)), 1e-12)


def _greedy_disjoint(quads, nrows):
    """
    bool (M,): keep a row if none of its peaks is in an earlier kept row.
    Rows must be sorted best first.
    """
    count = np.bincount(quads.ravel(), minlength=nrows)
    keep = (count[quads] == 1).all(axis=1)    # no conflict: always kept
    used = np.zeros(nrows, dtype=bool)
    for i in np.flatnonzero(~keep):
        if not used[quads[i]].any():
            keep[i] = True
            used[quads[i]] = True
    return keep



# ---------------------------------------------
#  Other tools to work with Friedel pairs
# ---------------------------------------------
def get_pairs(cf, pair_type='omega'):
    """
    returns (idx1, idx2) : index positions of pairs in cf

    Pair ids seen once or more than twice (cf filtered, merged or edited
    after pairing) are dropped from the selection, with a warning: cf is
    not changed. Without this, one bad id would shift every following pair
    onto the wrong partner.
    """
    pair_id_name = pair_type + '_pair_id'
    pair_id_col = cf.getcolumn(pair_id_name)
    paired = np.flatnonzero(pair_id_col > -1)
    ids = pair_id_col[paired].astype(np.int64)
    # sort so that pair_ids run [0,0,1,1,2,2,...]. cf.sortedby is only a
    # hint (reorder does not reset it): check before trusting it
    if not (cf.sortedby == pair_id_name and np.all(ids[1:] >= ids[:-1])):
        order = np.argsort(ids, kind='stable')
        paired = paired[order]
        ids = ids[order]
    if len(ids):
        counts = np.bincount(ids)[ids]
        bad = counts != 2
        if bad.any():
            logger.warning('get_pairs: %d %s pair ids are not on exactly two '
                           'peaks (%d peaks): left out of the pairs',
                           len(np.unique(ids[bad])), pair_type, bad.sum())
            paired = paired[~bad]
    return paired[::2], paired[1::2]


def get_quadruplets(cf):
    """
    returns quads : (M, 4) int array of cf indices, rebuilt from the
    'quadruplet_id' column, in the order of match_quadruplets:
    [p, omega mate, eta mate, horizontal mate], p the lowest index.

    The order comes from the geometry, not from the *_pair_id columns (a
    pair type may be missing or filtered): the horizontal mate is the other
    peak with the same g as p, the omega mate is the peak with -g whose
    omega is closest to omega_p + 180, the eta mate is the last one.
    Quadruplet ids not on exactly 4 peaks, or whose g signs do not match,
    are left out with a warning (cf is not changed).
    """
    qid = cf.getcolumn('quadruplet_id')
    idx = np.flatnonzero(qid > -1)
    ids = qid[idx].astype(np.int64)
    order = np.lexsort((idx, ids))     # by id, then by index
    idx, ids = idx[order], ids[order]
    if len(ids) == 0:
        return np.zeros((0, 4), dtype=np.intp)
    counts = np.bincount(ids)[ids]
    bad = counts != 4
    if bad.any():
        logger.warning('get_quadruplets: %d quadruplet ids are not on exactly '
                       'four peaks: left out', len(np.unique(ids[bad])))
        idx = idx[~bad]
    quads = idx.reshape(-1, 4)
    g = np.stack([cf.gx[quads], cf.gy[quads], cf.gz[quads]], axis=-1)
    plus = (g[:, 1:] * g[:, :1]).sum(axis=-1) > 0               # (M, 3)
    ok = plus.sum(axis=1) == 1
    if not ok.all():
        logger.warning('get_quadruplets: %d quadruplets without the expected '
                       'g signs (+g, -g, -g, +g): left out', (~ok).sum())
        quads, plus = quads[ok], plus[ok]
    M = len(quads)
    others = quads[:, 1:]
    hor = others[plus]                                          # (M,)
    minus = others[~plus].reshape(M, 2)
    dw = cf.omega[minus] - cf.omega[quads[:, :1]] - 180.
    dw = np.abs((dw + 180.) % 360. - 180.)
    first = dw[:, 0] <= dw[:, 1]
    om = np.where(first, minus[:, 0], minus[:, 1])
    eta = np.where(first, minus[:, 1], minus[:, 0])
    return np.stack((quads[:, 0], om, eta, hor), axis=1)


def _pair_angle_distance(cf, idx1, idx2, pair_type='omega'):
    """
    Distance in two-theta and omega between matched pairs (degrees).

    d_tth   = |tth1 - tth2|
    d_omega = |omega2 - omega1 - expected|, wrapped to [0, 180], with
        omega pairs      : expected = 180
        eta pairs        : expected = s * sign(eta_m) * D
        horizontal pairs : expected = 180 + s * sign(eta_m) * D
    where D = 2 arcsin( sin(theta_m) / sqrt(1 - cos^2(theta_m) cos^2(eta_m)) )
    and s is the omegasign parameter of cf (1 if missing). theta_m and eta_m
    are averaged over the two peaks (eta of peak 2 mapped back to peak 1:
    eta2 - 180 for eta pairs, -eta2 for horizontal pairs), so d_omega does
    not depend on the order of the two peaks. The relation holds for
    wedge = chi = 0; with a wedge or chi it is an approximation.

    For eta and horizontal pairs the expected omega is poorly conditioned
    near eta = 0 / +-180 (top and bottom of the detector, g nearly parallel
    to the rotation axis): dD/deta ~ 2 cot(theta) there, so a small eta
    error gives a large d_omega for a true pair. Omega pairs are not
    affected (expected = 180).

    For 2D peaks off the rotation axis, two-theta differs between the two
    peaks of a pair (parallax, see locate_pairs_parallax), so d_tth is not zero
    for true pairs.

    Returns
    -------
    d_tth, d_omega
    """
    d_tth = np.abs(cf.tth[idx1] - cf.tth[idx2])
    domega = cf.omega[idx2] - cf.omega[idx1]
    if pair_type == 'omega':
        expected = 180.
    else:
        try:
            s = float(cf.parameters.get('omegasign'))
        except (AttributeError, KeyError, TypeError, ValueError):
            s = 1.
        eta1 = cf.eta[idx1]
        if pair_type == 'horizontal':
            eta2 = -cf.eta[idx2]
        else:
            eta2 = cf.eta[idx2] - 180.
        # circular mean of eta1 and the mapped eta2
        eta_m = eta1 + 0.5 * _wrap_eta(eta2 - eta1)
        th  = np.radians((cf.tth[idx1] + cf.tth[idx2]) / 4.)
        ceta = np.cos(np.radians(eta_m))
        D = 2 * np.degrees(np.arcsin(np.minimum(
            np.sin(th) / np.sqrt(1. - (np.cos(th) * ceta)**2), 1.)))
        expected = s * np.sign(_wrap_eta(eta_m)) * D
        if pair_type == 'horizontal':
            expected = expected + 180.
    d_omega = np.abs(_wrap_eta(domega - expected))
    return d_tth, d_omega


def get_pair_distances(cf, pair_type='omega'):
    """
    Distances between the two peaks of each matched pair.

    Returns 
    ---------
    distances    : dict with keys
        'd_g_norm'   : | |g1| - |g2| |  (Angstrom^-1)
        'd_g_ang'    : angle between g1 and the expected mate direction,
                       -g2 (g2 for horizontal pairs)  (degrees)
        'd_eta'      : deviation from the expected eta of the mate  (degrees)
        'd_tth'      : |tth1 - tth2|  (degrees)
        'd_omega'    : deviation from the expected omega of the mate  (degrees),
                       independent of the peak order; for eta and horizontal
                       pairs it is poorly conditioned near eta = 0 / +-180,
                       see _pair_angle_distance
        'd_log_ints' : |log10(I1) - log10(I2)|
    (idx1, idx2) : index positions of pairs in cf
    """
    idx1, idx2 = get_pairs(cf, pair_type)
    _, d_eta, d_logI = _physical_pair_distance(cf, idx1, idx2, pair_type=pair_type)
    d_g_ang, _ = _gvec_angle_and_dnorm(cf, idx1, idx2, pair_type=pair_type)
    n1 = np.sqrt(cf.gx[idx1]**2 + cf.gy[idx1]**2 + cf.gz[idx1]**2)
    n2 = np.sqrt(cf.gx[idx2]**2 + cf.gy[idx2]**2 + cf.gz[idx2]**2)
    d_tth, d_omega = _pair_angle_distance(cf, idx1, idx2, pair_type=pair_type)
    dists = {'d_g_norm': np.abs(n1 - n2), 'd_g_ang': d_g_ang, 'd_eta': d_eta,
             'd_tth': d_tth, 'd_omega': d_omega, 'd_log_ints': d_logI}
    return dists, (idx1, idx2)

    
def plot_pair_distances(cf, pair_type='omega', bins=50, log_scale=False, **kwargs):
    """
    Plot distributions of pair distances along each physical dimension.

    Parameters
    ----------
    cf        : ImageD11 columnfile. Must contain a '{pair_type}_pair_id' column.
    pair_type : 'omega', 'eta' or 'horizontal', used for column name lookup and title
    bins      : number of histogram bins
    log_scale : bool, log y-axis
    """
    dists, _ = get_pair_distances(cf, pair_type)
        
    # -- plot -------------------------------------------------------------
    import matplotlib.pyplot as plt   # not at import: needs a backend
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    fig.suptitle(
        '{} pair distance distributions  (N={} pairs)'.format(
            pair_type, len(dists['d_g_norm'])),
        fontsize=12, fontweight='bold')

    datasets = [
        (dists['d_g_norm'],   r'$\Delta|g|$ ($\AA^{-1}$)',        'steelblue'),
        (dists['d_g_ang'],    r'g angle ($^\circ$)',               'royalblue'),
        (dists['d_eta'],      r'$\Delta\eta$ ($^\circ$)',          'darkorange'),
        (dists['d_tth'],      r'$\Delta 2\theta$ ($^\circ$)',      'purple'),
        (dists['d_omega'],    r'$\Delta\omega$ from expected ($^\circ$)', 'firebrick'),
        (dists['d_log_ints'], r'$\Delta \log_{10}(\rm{Ints})$',    'seagreen')]

    for ax, (data, xlabel, color) in zip(axes.flat, datasets):
        finite = data[np.isfinite(data)]
        ax.hist(finite, bins=bins, color=color, alpha=0.8,
                edgecolor='white', linewidth=0.4)
        ax.axvline(np.median(finite), color='k', lw=1.5, ls='--',
                   label='median={:.3g}'.format(np.median(finite)))
        ax.axvline(np.mean(finite),   color='k', lw=1.0, ls=':',
                   label='mean={:.3g}'.format(np.mean(finite)))
        ax.ticklabel_format(axis='x', style='sci', scilimits=(-2, 2))
        ax.set_xlabel(xlabel, fontsize=11)
        ax.set_ylabel('counts', fontsize=10)
        ax.legend(fontsize=9)
        ax.spines[['top', 'right']].set_visible(False)
        if log_scale:
            ax.set_yscale('log')

    if pair_type in ('eta', 'horizontal'):
        # expected omega poorly defined near eta = 0 / +-180, see
        # _pair_angle_distance
        axes.flat[4].text(0.97, 0.6, 'ill-conditioned for\neta/horizontal pairs\n'
                          '(near eta = 0 / 180 deg)',
                          transform=axes.flat[4].transAxes, ha='right',
                          va='top', fontsize=9, color='firebrick')

    plt.tight_layout()
    return fig, axes


# ---------------------------------------------
#  Relocation of the diffraction source
# ---------------------------------------------
# Lab position of a source at sample position (sx, sy, sz) on omega frame w:
#     R(w).(sx, sy, sz) + (0, dty - y0, 0),
#     R(w) = ((cos w, -sin w, 0), (sin w, cos w, 0), (0, 0, 1))
# (right handed rotation, as transform.compute_grain_origins). In
# scanning-3DXRD the source is in the beam, at lab y = 0, which gives one
# linear equation per peak:
#     dty - y0 = -(sx sin w + sy cos w)
# A box beam lights the whole sample, so dty says nothing about the position
# and one pair cannot be located: use locate_quadruplets.

# Known dty motors: length of one dty unit in the unit of the detector
# distance (micron). Add other beamlines / motors here. Used by
# guess_dty_unit_from_ds only: the locate functions take the unit as an
# argument (dty_unit).
DTY_MOTOR_UNITS = {
    'dty': 1.,          # micron (ID11 NSCOPE station)
    'diffty': 1000.,    # mm (ID11 TDXRD station)
}


def guess_dty_unit_from_ds(ds, default=1.):
    """
    Length of one dty unit in the unit of the detector distance (micron),
    from the dty motor name ds.dtymotor and the table DTY_MOTOR_UNITS.
    Unknown or missing motor: warn and return default (dty in micron).
    """
    motor = getattr(ds, 'dtymotor', None) if ds is not None else None
    if motor in DTY_MOTOR_UNITS:
        return DTY_MOTOR_UNITS[motor]
    logger.warning('dty motor %r not in DTY_MOTOR_UNITS: assuming dty_unit = '
                   '%g (dty in the unit of the detector distance). Pass '
                   'dty_unit or add the motor to DTY_MOTOR_UNITS.',
                   motor, default)
    return default


# Name of the dty unit for plot labels, from the values of DTY_MOTOR_UNITS
# (length of one dty unit in micron).
DTY_UNIT_NAMES = {1.: 'um', 1000.: 'mm'}


def dty_unit_name(dty_unit):
    """
    Name of one dty unit for plot labels: 'um' for dty_unit = 1, 'mm' for
    1000 (see DTY_MOTOR_UNITS, DTY_UNIT_NAMES); otherwise
    'x <dty_unit> um'.
    """
    name = DTY_UNIT_NAMES.get(float(dty_unit))
    return name if name is not None else 'x %g um' % dty_unit


def _omegasign(cf):
    """ omegasign from cf.parameters (1 when there are no parameters) """
    pars = getattr(cf, 'parameters', None)
    if pars is None:
        return 1.
    s = pars.get('omegasign')
    return 1. if s is None else float(s)


def _omega_rad(cf, idx=slice(None)):
    """
    Rotation angle omega * omegasign in radians: the same omega convention
    in all the locate functions and in update_geometry_fpairs (as
    transform.compute_geometry).
    """
    return np.radians(cf.omega[idx] * _omegasign(cf))


def _resolve_dty_unit(ds, dty_unit):
    """ dty_unit priority: argument, then guessed from ds, then 1 (micron) """
    if dty_unit is not None:
        return dty_unit
    if ds is not None:
        return guess_dty_unit_from_ds(ds)
    return 1.


def _resolve_y0(ds, y0):
    """ y0 priority: argument, then ds.y0, then 0 """
    if y0 is None and ds is not None:
        y0 = getattr(ds, 'y0', None)
    return 0. if y0 is None else y0


def _write_sxy(cf, idx, values, names):
    """ cf-length columns, NaN except on idx; overwrites existing columns """
    out = []
    for v, name in zip(values, names):
        col = np.full(cf.nrows, np.nan)
        for i in idx:
            col[i] = v
        if name in cf.titles:
            cf.getcolumn(name)[:] = col
        else:
            cf.addcolumn(col, name)
        out.append(col)
    return out


def locate_pairs_dty_omega(cf, pairs, ds=None, y0=None, min_det=1e-3):
    """
    Locate the source of eta-pairs and horizontal pairs from (dty, omega) of
    the two peaks, and write the result into cf as columns 'sx' and 'sy'
    (NaN for peaks that are not located).

    Each peak gives one linear equation (scanning-3DXRD only: the source is in
    the beam):
        dty - y0 = -(sx sin(omega) + sy cos(omega))
    and the two equations of a pair are solved exactly. omega is multiplied
    by omegasign from cf.parameters, as in all the locate functions.

    Not for box beam: dty does not constrain the position, and one pair has
    too few equations (use locate_quadruplets). Not for omega-pairs either:
    their two equations are the same (use locate_pairs_parallax).

    Conditioning: the determinant of the system is sin(omega_1 - omega_2),
    about sin(2theta) for both eta-pairs (domega ~ 2theta) and horizontal
    pairs (domega ~ 180 + 2theta). The dty error (step, beam width) is
    amplified by ~1/sin(2theta): x10 at 2theta = 6 deg. Pairs with
    |det| < min_det get NaN.

    Parameters
    ----------
    cf      : ImageD11 columnfile with dty and omega
    pairs   : (idx1, idx2) arrays of cf indices for each pair
    ds      : ImageD11.sinograms.dataset (optional), used for its y0
    y0      : float, dty of the rotation axis. Priority: this argument, then
              ds.y0, then 0.
    min_det : float, smallest |sin(omega_1 - omega_2)| accepted

    Returns
    -------
    sx, sy : cf-length arrays (same unit as dty)
    """
    i1, i2 = [np.asarray(i, dtype=np.intp) for i in pairs]
    y0 = _resolve_y0(ds, y0)
    r1 = _omega_rad(cf, i1)
    r2 = _omega_rad(cf, i2)
    # (sin w, cos w).(sx, sy) = y0 - dty, solved by Cramer's rule: no 2x2
    # matrix stack (memory), and no LinAlgError on a singular pair
    s1, c1, s2, c2 = np.sin(r1), np.cos(r1), np.sin(r2), np.cos(r2)
    b1 = y0 - cf.dty[i1]
    b2 = y0 - cf.dty[i2]
    det = s1 * c2 - c1 * s2              # = sin(w1 - w2)
    ok = np.abs(det) >= min_det
    det = np.where(ok, det, np.nan)
    sx_pairs = (b1 * c2 - c1 * b2) / det
    sy_pairs = (s1 * b2 - b1 * s2) / det
    if not ok.all():
        logger.warning('locate_pairs_dty_omega: %d of %d pairs with '
                       '|sin(domega)| < %g left as NaN',
                       (~ok).sum(), len(ok), min_det)
    sx, sy = _write_sxy(cf, (i1, i2), (sx_pairs, sy_pairs), ('sx', 'sy'))
    return sx, sy


def locate_pairs_parallax(cf, pairs, ds=None, y0=None, dty_unit=None):
    """
    Locate the source of omega-pairs from the two-theta parallax, and write
    the result into cf as columns 'sx' and 'sy' (NaN for peaks that are not
    located). Works only for scanning-3DXRD: for box beam, the position has
    two more degrees of freedom and one pair is not enough (use
    locate_quadruplets).

    For omega-pairs the dty system of 'locate_pairs_dty_omega' is singular
    (paired peaks are ~180 degrees apart in omega), so the position is
    recovered from two-theta and dty:
    xlab: source position along the beam, from the tth asymmetry. A source
          closer to the detector (xlab > 0) gives the smaller apparent tth.
    ylab: y0 - dty, the rotated sample y of a source sitting in the beam
          (see sinograms.geometry.lab_to_sample with ly = 0)
    Then rotate (xlab, ylab) back into sample coordinates using omega.
    xlab, ylab and omega are averaged so both peaks of a pair get the same
    (sx, sy).

    The tth columns must be the raw ones (grain at the origin), not those
    from update_geometry_fpairs. The result does not depend on y0:
    dty_1 - y0 = -(dty_2 - y0) for the two peaks of a pair, so only
    dty_1 - dty_2 is used. y0 is kept for compatibility and is not used.
    omega is multiplied by omegasign from cf.parameters.

    ds       : ImageD11.sinograms.dataset (optional), for the dty unit
    dty_unit : float, length of one dty unit in the unit of the detector
               distance (1 for micron, 1000 for mm). Default: guessed from
               ds.dtymotor (guess_dty_unit_from_ds; micron, with a warning,
               for an unknown motor), or 1 without ds. (sx, sy) are returned
               in dty units.
    """
    i1, i2 = [np.asarray(i, dtype=np.intp) for i in pairs]
    dty_unit = _resolve_dty_unit(ds, dty_unit)
    L = cf.parameters.get('distance') / dty_unit     # in dty units

    # check tth has not been updated before. otherwise, relocation will fail
    if len(i1) and np.allclose(cf.tth[i1], cf.tth[i2]):
        raise ValueError(
            'Geometry has already been updated with omega pairs. '
            'Trying to relocate peaks with updated tth will return inconsistent positions. '
            '(sx,sy) coordinates should already be in cf. If not, re-run update_geometry_fpairs to get correct peak relocation'
        )

    # -- dx from two-theta asymmetry --
    tantth1 = np.tan(np.radians(cf.tth[i1]))
    tantth2 = np.tan(np.radians(cf.tth[i2]))
    dx      = L * (tantth1 - tantth2) / (tantth1 + tantth2)

    # -- ylab from averaged dty --
    dy   = (cf.dty[i1] - cf.dty[i2]) / 2
    # i1 source is at xlab = -dx, ylab = y0 - dty_1 = -dy;  i2 at +dx, +dy

    # -- averaged rotation (omega_2 ~ omega_1 + 180) --
    r  = _omega_rad(cf)
    co, so = np.cos(r), np.sin(r)
    co_av  = (co[i1] - co[i2]) / 2
    so_av  = (so[i1] - so[i2]) / 2

    # -- lab -> sample rotation, for i1 (i2 gives the same result) --
    #   sx =  co_av * xlab + so_av * ylab
    #   sy = -so_av * xlab + co_av * ylab
    sx_pairs = -co_av * dx - so_av * dy
    sy_pairs =  so_av * dx - co_av * dy

    sx, sy = _write_sxy(cf, (i1, i2), (sx_pairs, sy_pairs), ('sx', 'sy'))
    return sx, sy


# old names, kept for compatibility
locate_eta_pairs = locate_pairs_dty_omega
locate_omega_pairs = locate_pairs_parallax


def locate_quadruplets(cf, quads, ds=None, y0=None, use_dty=None,
                       dty_unit=None, block_size=100000):
    """
    Locate the source of each quadruplet (see
    FriedelPairIndexer.match_quadruplets) by least squares, and write the
    result into cf as columns 'sx', 'sy', 'sz' and 'quad_residual' (NaN for
    peaks that are not in a quadruplet). Works for box beam and for
    scanning-3DXRD: this is the 4-peak version of the translation fit of
    fitgrain, with the ray directions given by the Friedel symmetry.

    Rays: peak i is seen at the lab point x_i on the detector (raw sc, fc).
    Its direction d_i comes from its omega-pair, as in update_geometry_fpairs:
    the two omega-pairs of a quadruplet are [p, omega mate] and
    [eta mate, horizontal mate]. The source is at the lab point
        o_i(t) = R(omega_i).t + (0, dty_i - y0, 0),   t = (sx, sy, sz)
    and the fit minimises the perpendicular distance of o_i(t) to each ray:
        sum_i | P_i (o_i(t) - x_i) |^2,    P_i = I - d_i d_i^T
    For scanning-3DXRD (use_dty), each peak adds the beam equation
    (o_i(t))_y = 0, i.e. the dty system of locate_pairs_dty_omega.

    Limits: the ray directions are exact for an untilted detector only
    (see friedel_pairs.md); wedge and chi are taken as 0. The position along
    the beam comes from the parallax between rays ~2theta apart, so it is
    less precise than the transverse ones.

    Parameters
    ----------
    cf      : ImageD11 columnfile with parameters, sc/fc (or xc/yc), omega,
              and dty for scanning data
    quads   : (M, 4) int array of cf indices, as returned by
              match_quadruplets: [p, omega mate, eta mate, horizontal mate]
    ds      : ImageD11.sinograms.dataset (optional), for its y0 and the
              dty unit
    y0      : float, dty of the rotation axis. Priority: this argument, then
              ds.y0, then 0. For box beam, y0 is the dty of the
              measurement (or leave cf without a dty column).
    use_dty : bool, add the beam equations (scanning-3DXRD). Default: True
              when cf has a dty column that varies, else False.
    dty_unit : float, length of one dty unit in the unit of the detector
              distance (1 for micron, 1000 for mm). Default: guessed from
              ds.dtymotor (guess_dty_unit_from_ds; micron, with a warning,
              for an unknown motor), or 1 without ds.
    block_size : int, quadruplets fitted at once (memory ~0.5 kB each)

    Returns
    -------
    t     : (M, 3) source positions (sx, sy, sz) for each quadruplet, in the
            unit of dty
    resid : (M,) rms perpendicular distance of the 4 rays to the fitted
            source (same unit): a quality measure
    """
    quads = np.asarray(quads, dtype=np.intp).reshape(-1, 4)
    pars = cf.parameters
    if pars is None:
        raise ValueError('No parameters in cf')
    if pars.get('wedge') or pars.get('chi'):
        logger.warning('locate_quadruplets: wedge and chi are not taken '
                       'into account')
    if "sc" in cf.titles and "fc" in cf.titles:
        sc, fc = cf.sc, cf.fc
    elif "xc" in cf.titles and "yc" in cf.titles:
        sc, fc = cf.xc, cf.yc
    else:
        raise Exception("columnfile file misses xc/yc or sc/fc")
    has_dty = 'dty' in cf.titles
    if use_dty is None:
        use_dty = has_dty and np.ptp(cf.dty) > 0
    if use_dty and not has_dty:
        raise ValueError('use_dty needs a dty column in cf')
    y0 = _resolve_y0(ds, y0)
    scale = 1. / _resolve_dty_unit(ds, dty_unit)   # detector positions in dty units

    comp = transform.Ctransform(pars.parameters)
    M = len(quads)
    t = np.full((M, 3), np.nan)
    resid = np.full(M, np.nan)
    # blocks bound the memory: ~0.5 kB per quadruplet in the block
    for start in range(0, M, block_size):
        sl = slice(start, min(start + block_size, M))
        t[sl], resid[sl] = _fit_quadruplets(
            cf, quads[sl], sc, fc, comp, _omegasign(cf), y0,
            has_dty, use_dty, scale)

    _write_sxy(cf, quads.T, (t[:, 0], t[:, 1], t[:, 2], resid),
               ('sx', 'sy', 'sz', 'quad_residual'))
    return t, resid


def _fit_quadruplets(cf, quads, sc, fc, comp, omegasign, y0, has_dty,
                     use_dty, scale):
    """ least-squares source positions of a block of quadruplets, see locate_quadruplets """
    M = len(quads)
    flat = quads.ravel()                                  # (4M,)
    x = comp.sf2xyz(sc[flat], fc[flat]) * scale           # (4M, 3)
    x = x.reshape(M, 4, 3)
    # ray directions from the omega-pairs (0,1) and (2,3):
    #   d_a = (x_a - D x_b) / 2, d_b = d_a D', D = diag(-1,-1,1), D' = diag(1,1,-1)
    D = np.array([-1., -1., 1.])
    d = np.empty_like(x)
    for a, b in ((0, 1), (2, 3)):
        d[:, a] = 0.5 * (x[:, a] - x[:, b] * D)
        d[:, b] = d[:, a] * -D
    d /= np.sqrt((d * d).sum(axis=-1))[..., None]

    w = np.radians(cf.omega[flat] * omegasign).reshape(M, 4)
    cw, sw = np.cos(w), np.sin(w)
    Rm = np.zeros((M, 4, 3, 3))
    Rm[..., 0, 0] = cw; Rm[..., 0, 1] = -sw
    Rm[..., 1, 0] = sw; Rm[..., 1, 1] = cw
    Rm[..., 2, 2] = 1.
    off = np.zeros((M, 4, 3))
    if has_dty:
        off[..., 1] = (cf.dty[flat].reshape(M, 4) - y0)

    # P_i = I - d d^T ; normal equations A t = b
    P = np.eye(3)[None, None] - d[..., :, None] * d[..., None, :]   # (M,4,3,3)
    PR = np.einsum('mkij,mkjl->mkil', P, Rm)
    A = np.einsum('mkji,mkjl->mil', Rm, PR)                     # sum R^T P R
    rhs = np.einsum('mkji,mkj->mi', PR, x - off)                # sum R^T P (x-o)
    if use_dty:
        # beam equation: (R t)_y = -(dty - y0), one row (sin w, cos w, 0)
        ry = Rm[..., 1, :]                                      # (M,4,3)
        A = A + np.einsum('mki,mkj->mij', ry, ry)
        rhs = rhs - np.einsum('mki,mk->mi', ry, off[..., 1])
    # singular systems (degenerate quadruplets) give NaN, not an exception
    det = np.linalg.det(A)
    ok = np.abs(det) > 1e-12 * np.abs(A).max(axis=(1, 2)) ** 3
    t = np.full((M, 3), np.nan)
    if ok.any():
        t[ok] = np.linalg.solve(A[ok], rhs[ok][..., None])[..., 0]

    # rms perpendicular distance of the rays to the fitted source
    o = np.einsum('mkij,mj->mki', Rm, t) + off
    perp = np.einsum('mkij,mkj->mki', P, o - x)
    resid = np.sqrt((perp * perp).sum(axis=-1).mean(axis=1))

    return t, resid


GEOMETRY_PAIR_TYPES = ('omega', 'eta', 'horizontal')    # priority order


def _choose_geometry_pair_type(cf, pair_type=None):
    """ pair type used by update_geometry_fpairs: forced, or the first one
    of GEOMETRY_PAIR_TYPES with at least one pair in cf """
    found = [pt for pt in GEOMETRY_PAIR_TYPES
             if pt + '_pair_id' in cf.titles
             and (cf.getcolumn(pt + '_pair_id') >= 0).any()]
    if pair_type is None:
        if not found:
            raise ValueError('No Friedel pairs in cf (columns %s). Compute '
                             'them first' % ', '.join(
                                 pt + '_pair_id' for pt in GEOMETRY_PAIR_TYPES))
        return found[0]
    if pair_type == 'quadruplets':
        if not ('quadruplet_id' in cf.titles
                and (cf.quadruplet_id >= 0).any()):
            raise ValueError('No quadruplets in cf. Compute them first')
        return pair_type
    if pair_type not in GEOMETRY_PAIR_TYPES:
        raise ValueError('pair_type must be one of %s or quadruplets, got %r'
                         % (GEOMETRY_PAIR_TYPES, pair_type))
    if pair_type not in found:
        raise ValueError('No %s pairs in cf. Compute them first' % pair_type)
    return pair_type


def update_geometry_fpairs(cf, ds=None, pair_type=None, add_xyz_lab=False,
                           y0=None, dty_unit=None, min_det=1e-3,
                           tol_pair=np.inf, doplot=False):
    """
    Update the diffraction geometry of (scanning-)3DXRD data with Friedel
    pairs: same as cf.updateGeometry(), but each paired peak is computed from
    its own source position instead of the rotation centre.
    Details in Jacob et al. 2024, https://doi.org/10.1107/S1600576724009634

    One pair type sets the whole geometry and the source positions, so that
    'sx', 'sy' and the corrected columns always come from the same pairs.

    Pair residual (returned, degree, NaN for unpaired peaks), a check that
    the two peaks belong together:
    - omega pairs: x_1 + D.x_2 = 2 o_1 + (s_1 - s_2) d_1, so its component
      normal to the plane (beam, ray) is twice the distance of the source
      to the beam axis, seen from the detector: ~ beam size / distance in
      scanning-3DXRD, up to the sample size / distance for box beam.
    - eta and horizontal pairs: |2theta_1 - 2theta_2| after the correction
      (both peaks have the same true 2theta). If the correction increases
      its median, a warning says to check dty_unit and y0.
    - quadruplets: max - min of the 2theta of the 4 peaks after the
      correction.
    A wrong partner gives a large residual. Look at its histogram
    (plot_geometry_update) to choose tol_pair.
    By default it is the first pair type found in cf, in the order
    omega, eta, horizontal; pair_type forces one.

    - omega pairs: the source is located with locate_pairs_parallax, and the
      direction of each peak comes from the pair symmetry,
          xyz_1' = (xyz_1 - D.xyz_2) / 2,   xyz_2' = -D.xyz_1',
          D = diag(-1, -1, 1).
      This gives the exact ray direction for any detector tilt and any
      source position (box beam too), as long as wedge = chi = 0. The
      corrected xl, yl, zl are on the ray, not on the detector plane.
    - eta and horizontal pairs (scanning-3DXRD only): the source is located
      with locate_pairs_dty_omega, at lab position
      (sx cos(w) - sy sin(w), 0, 0) (the beam centre, z = 0), and is
      subtracted from xyz before the geometry is computed. For box beam a
      single pair does not locate the source: use quadruplets.
    - quadruplets (pair_type='quadruplets' only, never chosen by default):
      the source t = (sx, sy, sz) of each quadruplet is fitted with
      locate_quadruplets, and its lab position R(w).t (+ (0, dty - y0, 0))
      is subtracted from xyz of the 4 peaks. Box beam and scanning-3DXRD.
      On a box beam simulation the 2theta and eta errors are the same as
      with the omega pair symmetry, and sx, sy, sz match the geometry.

    Columns updated: 'tth', 'eta', 'ds', 'gx', 'gy', 'gz', 'sx', 'sy' (and
    'sz', 'quad_residual' for quadruplets, 'xl', 'yl', 'zl' if
    add_xyz_lab). Peaks that are not in a pair of the
    chosen type (pair id -1), or whose source could not be located, keep the
    values of cf.updateGeometry() and NaN in 'sx', 'sy'. An 'sz' column
    (from locate_quadruplets) is reset to NaN, since it no longer matches
    'sx', 'sy' (not for quadruplets).

    Parameters
    ----------
    cf          : ImageD11 columnfile with parameters, sc/fc (or xc/yc),
                  omega, dty, and at least one *_pair_id column
    ds          : ImageD11.sinograms.dataset (optional), for y0 and the dty
                  unit
    pair_type   : None (first type found, in the order omega, eta,
                  horizontal) or one of 'omega', 'eta', 'horizontal',
                  'quadruplets' (needs the 'quadruplet_id' column)
    add_xyz_lab : bool, also write the corrected 'xl', 'yl', 'zl'
    y0          : float, dty of the rotation axis (eta and horizontal
                  pairs, quadruplets).
                  Priority: this argument, then ds.y0, then 0.
    dty_unit    : float, length of one dty unit in the unit of the detector
                  distance. Default: guess_dty_unit_from_ds(ds).
    min_det     : float, see locate_pairs_dty_omega
    tol_pair    : float (degree), largest pair residual accepted. Pairs
                  above it keep the uncorrected geometry and NaN in sx, sy.
                  np.inf (default) keeps all pairs. See the pair residual.
    doplot      : bool, plot the check of the update
                  (plot_geometry_update)

    Returns
    -------
    pair_type : str, the pair type used
    residual  : cf-length array, pair residual (degree), NaN for peaks that
                are not in a pair of that type
    """
    if cf.parameters is None:
        raise ValueError('No parameters in cf')
    pars = cf.parameters
    pair_type = _choose_geometry_pair_type(cf, pair_type)
    if "sc" in cf.titles and "fc" in cf.titles:
        sc, fc = cf.sc, cf.fc
    elif "xc" in cf.titles and "yc" in cf.titles:
        sc, fc = cf.xc, cf.yc
    else:
        raise Exception("columnfile file misses xc/yc or sc/fc")
    if pair_type in ('eta', 'horizontal') and not (
            'dty' in cf.titles and np.ptp(cf.dty) > 0):
        raise ValueError('%s pairs locate the source from dty: scanning-3DXRD '
                         'only. Use omega pairs for box beam' % pair_type)
    if pars.get('wedge') or pars.get('chi'):
        logger.warning('update_geometry_fpairs: wedge and chi are not taken '
                       'into account in the pair correction')
    if dty_unit is None:
        dty_unit = guess_dty_unit_from_ds(ds)
    logger.info('update_geometry_fpairs: geometry from %s pairs', pair_type)

    # uncorrected geometry, as cf.updateGeometry(): kept for unpaired peaks
    comp = transform.Ctransform(pars.parameters)
    xyz = comp.sf2xyz(sc, fc)
    out = comp.xyz2geometry(xyz, cf.omega, pars.get('t_x'), pars.get('t_y'),
                            pars.get('t_z'))
    nrows = cf.nrows
    if pair_type == 'quadruplets':
        quads = get_quadruplets(cf)
        i1, i2 = quads[:, 0], quads[:, 1]    # for the counts below
    else:
        i1, i2 = get_pairs(cf, pair_type)

    if pair_type == 'quadruplets':
        t, _ = locate_quadruplets(cf, quads, ds, y0, dty_unit=dty_unit)
        # source at lab R(w).t, as in locate_quadruplets (dty offset in y)
        idx = quads.T.ravel()                 # column by column: 4 x M
        t4 = np.tile(t, (4, 1)) * dty_unit
        w = np.radians(cf.omega[idx] * pars.get('omegasign'))
        cw, sw = np.cos(w), np.sin(w)
        xyz[idx, 0] -= t4[:, 0] * cw - t4[:, 1] * sw
        xyz[idx, 1] -= t4[:, 0] * sw + t4[:, 1] * cw
        if 'dty' in cf.titles:
            xyz[idx, 1] -= (cf.dty[idx] - _resolve_y0(ds, y0)) * dty_unit
        xyz[idx, 2] -= t4[:, 2]
        del t4
        out_pairs = comp.xyz2geometry(xyz[idx], cf.omega[idx])
        # residual: spread of the 2theta of the 4 peaks (same true 2theta)
        tth4 = out_pairs[:, 0].reshape(4, -1)
        res = tth4.max(axis=0) - tth4.min(axis=0)
    elif pair_type == 'omega':
        # parallax needs the tth of a source on the rotation axis
        cf.addcolumn(comp.xyz2geometry(xyz, cf.omega)[:, 0], 'tth')
        locate_pairs_parallax(cf, (i1, i2), ds, dty_unit=dty_unit)
        D = np.array([-1., -1., 1.])
        xyz_1 = 0.5 * (xyz[i1] - xyz[i2] * D)
        # residual: component of x_1 + D x_2 normal to the (beam, ray)
        # plane, as an angle seen from the detector
        v = xyz[i1] + xyz[i2] * D
        dist = np.sqrt((xyz_1 * xyz_1).sum(axis=1))
        nrm = np.stack((np.zeros(len(i1)), -xyz_1[:, 2], xyz_1[:, 1]), axis=1)
        nrm_len = np.sqrt((nrm * nrm).sum(axis=1))
        with np.errstate(invalid='ignore', divide='ignore'):
            res = np.degrees(0.5 * np.abs((v * nrm).sum(axis=1)) /
                             (nrm_len * dist))
        del v, nrm
        xyz[i2] = xyz_1 * -D
        xyz[i1] = xyz_1
        del xyz_1
        idx = np.concatenate((i1, i2))
        out_pairs = comp.xyz2geometry(xyz[idx], cf.omega[idx])
    else:
        sx, sy = locate_pairs_dty_omega(cf, (i1, i2), ds, y0, min_det=min_det)
        idx = np.concatenate((i1, i2))
        w = np.radians(cf.omega[idx] * pars.get('omegasign'))
        # source at the beam centre: lab (lx, 0, 0), lx = (R(w).s)_x
        xyz[idx, 0] -= (sx[idx] * np.cos(w) - sy[idx] * np.sin(w)) * dty_unit
        out_pairs = comp.xyz2geometry(xyz[idx], cf.omega[idx])
        # residual: both peaks of a pair have the same true 2theta, which
        # the source correction must restore
        n = len(i1)
        res = np.abs(out_pairs[:n, 0] - out_pairs[n:, 0])
        # the correction must reduce it, otherwise the source positions are
        # wrong (dty_unit, y0)
        res_raw = np.abs(out[i1, 0] - out[i2, 0])
        ok = np.isfinite(res) & np.isfinite(res_raw)
        if ok.any() and np.median(res[ok]) > np.median(res_raw[ok]):
            logger.warning('update_geometry_fpairs: the correction increases '
                           'the %s pair mismatch (median %.3g -> %.3g deg). '
                           'Check dty_unit and y0.', pair_type,
                           np.median(res_raw[ok]), np.median(res[ok]))

    # keep the pairs: finite and below tol_pair (np.inf keeps all, except
    # pairs that could not be located)
    # (idx holds the 2 peaks of each pair, or the 4 of each quadruplet,
    # one after the other)
    ncopy = len(idx) // max(len(i1), 1)
    keep = np.isfinite(res) & (res <= tol_pair)
    if tol_pair == np.inf:
        keep |= np.isfinite(out_pairs[:, 0]).reshape(ncopy, -1).all(axis=0)
    nbad = len(i1) - keep.sum()
    if nbad:
        logger.warning('update_geometry_fpairs: %d of %d %s pairs above '
                       'tol_pair or not located: uncorrected geometry',
                       nbad, len(i1), pair_type)
    keep2 = np.tile(keep, ncopy)
    out[idx[keep2]] = out_pairs[keep2]
    del out_pairs
    source_cols = ('sx', 'sy')
    if pair_type == 'quadruplets':
        source_cols = ('sx', 'sy', 'sz')
    for name in source_cols:
        col = cf.getcolumn(name).copy()
        col[idx[~keep2]] = np.nan
        cf.addcolumn(col, name)
    resid = np.full(nrows, np.nan)
    resid[idx] = np.tile(res, ncopy)
    if 'sz' in cf.titles and pair_type != 'quadruplets':
        cf.sz[:] = np.nan
    _check_source_scale(cf, idx[keep2], pair_type)

    for i, name in enumerate(("tth", "eta", "ds", "gx", "gy", "gz")):
        cf.addcolumn(out[:, i], name)
    if add_xyz_lab:
        xyz_raw = comp.sf2xyz(sc, fc)
        xyz[idx[~keep2]] = xyz_raw[idx[~keep2]]
        del xyz_raw
        for i, name in enumerate(('xl', 'yl', 'zl')):
            cf.addcolumn(xyz[:, i], name)
    if doplot:
        plot_geometry_update(cf, resid, tol_pair=tol_pair)
    return pair_type, resid


def _check_source_scale(cf, idx, pair_type, low=0.01, high=3.):
    """ warn when the source positions do not match the dty scan range:
    usually a wrong dty_unit (or y0) """
    if 'dty' not in cf.titles or len(idx) == 0:
        return
    half_range = 0.5 * np.ptp(cf.dty)
    if not half_range > 0:
        return
    r = np.sqrt(cf.sx[idx] ** 2 + cf.sy[idx] ** 2)
    r = r[np.isfinite(r)]
    if len(r) == 0:
        return
    ratio = np.median(r) / half_range
    if ratio > high or ratio < low:
        logger.warning('update_geometry_fpairs: median source distance to '
                       'the rotation axis (%g) is %.3g x half the dty range '
                       '(%g), from %s pairs. Check dty_unit and y0.',
                       np.median(r), ratio, half_range, pair_type)


def _raw_tth(cf):
    """ 2theta as cf.updateGeometry() gives it (no pair correction) """
    pars = cf.parameters
    if "sc" in cf.titles and "fc" in cf.titles:
        sc, fc = cf.sc, cf.fc
    else:
        sc, fc = cf.xc, cf.yc
    comp = transform.Ctransform(pars.parameters)
    return comp.xyz2geometry(comp.sf2xyz(sc, fc), cf.omega, pars.get('t_x'),
                             pars.get('t_y'), pars.get('t_z'))[:, 0]


def plot_geometry_update(cf, residual, tol_pair=np.inf, bins=200, zoom=0.1):
    """
    Check of update_geometry_fpairs, on the peaks with a finite pair
    residual (residual: cf-length array returned by update_geometry_fpairs):
    - corrected minus raw 2theta against raw 2theta, for the pairs kept
      (residual <= tol_pair): the shift should be smooth in 2theta (sample
      size / distance); isolated points far from the band are suspicious
      pairs;
    - histogram of the pair residual, with tol_pair;
    - 2theta histograms of the most populated ring (+- zoom degree) before
      and after the correction: the ring should get narrower.
    """
    import matplotlib.pyplot as plt   # not at import: needs a backend
    residual = np.asarray(residual)
    if len(residual) != cf.nrows:
        raise ValueError('residual must be the cf-length array returned by '
                         'update_geometry_fpairs')
    m = np.isfinite(residual)
    tth_raw = _raw_tth(cf)[m]
    tth = cf.tth[m]
    res = residual[m]
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
    ax = axes[0]
    k = res <= tol_pair            # pairs kept (corrected)
    if k.any():
        ax.hist2d(tth_raw[k], (tth - tth_raw)[k], bins=bins, cmin=1,
                  rasterized=True)
    ax.set(xlabel=r'raw $2\theta$ ($^\circ$)',
           ylabel=r'corrected - raw $2\theta$ ($^\circ$)',
           title='2theta shift, residual <= tol_pair (%d peaks)' % k.sum())
    ax = axes[1]
    pos = res[res > 0]
    if len(pos):
        edges = np.logspace(np.log10(pos.min()), np.log10(pos.max()) + 1e-9,
                            bins // 2)
        ax.hist(pos, bins=edges, color='steelblue')
        ax.set_xscale('log')
    if np.isfinite(tol_pair):
        ax.axvline(tol_pair, color='firebrick', ls='--',
                   label='tol_pair = %g' % tol_pair)
        ax.legend()
    ax.set(xlabel=r'pair residual ($^\circ$)', ylabel='peaks',
           title='pair residual (N = %d peaks)' % m.sum())
    ax = axes[2]
    # zoom on the most populated ring
    fine = np.arange(tth.min(), tth.max() + 0.005, 0.005)
    h, _ = np.histogram(tth, bins=fine)
    c = fine[np.argmax(h)] + 0.0025
    edges = np.linspace(c - zoom, c + zoom, bins // 2)
    centres = 0.5 * (edges[1:] + edges[:-1])
    for data, label, color in ((tth_raw, 'raw', 'tab:blue'),
                               (tth, 'corrected', 'tab:orange')):
        h, _ = np.histogram(data, bins=edges)
        ax.plot(centres, h, '-', color=color, label=label)
    ax.set(xlabel=r'$2\theta$ ($^\circ$)', ylabel='peaks',
           title=r'strongest ring, $2\theta$ = %.3f$^\circ$' % c)
    ax.legend()
    plt.tight_layout()
    return fig, axes
