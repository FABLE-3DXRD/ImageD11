# import cImageD11 compiled module and patch the docstrings

import functools
import os
import struct
import warnings
from ImageD11 import cImageD11_docstrings
import numba, numpy as np


def _c2_version_ok(ver):
    if not ver:
        return False
    parts = []
    for p in str(ver).split(".")[:3]:
        digits = ""
        for ch in p:
            if ch.isdigit():
                digits += ch
            else:
                break
        if not digits:
            return False
        parts.append(int(digits))
    while len(parts) < 3:
        parts.append(0)
    return tuple(parts) >= (0, 5, 0)


def _import_legacy_cImageD11():
    try:
        import ImageD11._cImageD11 as _legacy
    except ImportError:
        print("Failed to import compiled C code for cImageD11 module")
        print("Are you running from a source directory?")
        print("Try something like:")
        print("   python -m pip install --editable .")
        print("or:")
        print("   python setup.py develop")
        print("or:")
        print("   python setup.py build_ext --inplace")
        raise
    return _legacy


_env_use_c2 = os.environ.get("IMAGED11_USE_C2")
if _env_use_c2 == "0":
    warnings.warn(
        "Legacy f2py cImageD11 backend is deprecated; unset IMAGED11_USE_C2 or set IMAGED11_USE_C2=1 to use c2ImageD11.",
        DeprecationWarning,
        stacklevel=2,
    )
    _import_legacy_cImageD11()
    from ImageD11._cImageD11 import *
    import ImageD11._cImageD11
    C2_BACKEND = False
    C2_VERSION = None
else:
    _c2_mod = None
    _c2_err = None
    try:
        import c2ImageD11 as _c2_mod
    except ImportError as exc:
        _c2_err = exc
    if _c2_mod is not None and _c2_version_ok(getattr(_c2_mod, "__version__", None)):
        from c2ImageD11 import *
        C2_BACKEND = True
        C2_VERSION = getattr(_c2_mod, "__version__", None)
    elif _env_use_c2 == "1":
        _ver_info = (
            " (found %s)" % getattr(_c2_mod, "__version__", None)
            if _c2_mod is not None
            else ""
        )
        raise ImportError(
            "IMAGED11_USE_C2=1 requires c2ImageD11>=0.5.0"
            + _ver_info
            + (": " + str(_c2_err) if _c2_err is not None else "")
        )
    else:
        warnings.warn(
            "c2ImageD11>=0.5.0 not found; falling back to deprecated legacy f2py _cImageD11 backend",
            DeprecationWarning,
            stacklevel=2,
        )
        _import_legacy_cImageD11()
        from ImageD11._cImageD11 import *
        import ImageD11._cImageD11
        C2_BACKEND = False
        C2_VERSION = None

# Check for the use of openmp interactions with os.fork and multiprocessing


def check_multiprocessing(patch=False):
    """
    I tried to suppress the "fork" method for multiprocessing, but I could not.

    You cannot safely use os.fork together with threads.
    But the cImageD11 codes uses threads via openmp, and you are importing them.
    So please use forkserver or spawn for multiprocessing.

    https://discuss.python.org/t/concerns-regarding-deprecation-of-fork-with-alive-threads/33555
    https://github.com/FABLE-3DXRD/ImageD11/issues/177

    > Developers should respond by adjusting their use of multiprocessing or concurrent.futures
    > to explicitly specify either the "forkserver" or "spawn" start methods via a context.
    """
    # We only do this if os.fork exists
    if not hasattr(os, "fork"):
        return
    import multiprocessing

    #
    # now check for the fork issue
    if not hasattr(multiprocessing, "get_start_method"):
        # You are on python2.7. Give up?
        warnings.warn(
            "python2.7 with ImageD11.cImageD11: for multiprocessing use spawn\n"
        )
        return
    #
    # This has a side effect of fixing the start method if allow_none was not True
    method = multiprocessing.get_start_method(allow_none=True)
    if method == "fork":
        warnings.warn(check_multiprocessing.__doc__)
    # Problem cases are:
    #     child processes -> oversubscribe -> we will set num threads to 1
    #     your numpy (etc) are also going to be a problem if this was needed
    parent = None
    if hasattr(multiprocessing, "parent_process"):
        parent = multiprocessing.parent_process()
        # only for python 3.8 and up
        if parent is not None:
            if "OMP_NUM_THREADS" not in os.environ:
                # people wanting Nprocs * Mthreads may need to reset after import
                # or use OMP_NUM_THREADS as usual
                cimaged11_omp_set_num_threads(1)
            if method in ("fork", None):
                # warn if we are a child process
                warnings.warn(check_multiprocessing.__doc__)
    if method is None and patch:
        # we should change it away from fork
        # this is going to break code which relied on fork
        # needs one of those "warn people for a year or two and then break it"
        # messages. Perhaps wait on python3.14 when multiprocessing will get
        # fixed and break everyones code at that time?
        poss = multiprocessing.get_all_start_methods()
        if "forkserver" in poss:
            multiprocessing.set_start_method("forkserver")
        elif "spawn" in poss:
            multiprocessing.set_start_method("spawn")
        else:
            raise Exception("Could not set to forkserver or spawn")
    # It is doubtful that this function can ever please everyone.


def cores_available():
    """
    Return the number of CPU cores you can use
    First choice = os.sched_getaffinity
    Second choice = os.cpu_count (may be high)
    Third choice = os.environ['NUMBER_OF_PROCESSORS'] (windows+old)
    Fourth choice = multiprocessing.cpu_count (python 2 on linux/mac)
    Guess at 1 when os.cpu_count someone returns None or 0
    """
    ncpu = None
    if hasattr(os, "sched_getaffinity"):
        ncpu = len(os.sched_getaffinity(os.getpid()))
    elif hasattr(os, "cpu_count"):
        ncpu = os.cpu_count()
    elif 'NUMBER_OF_PROCESSORS' in os.environ:
        ncpu = int(os.environ['NUMBER_OF_PROCESSORS'])
    else:
        import multiprocessing
        try:
            ncpu = multiprocessing.cpu_count()
        except NotImplementedError:
            pass
    if ncpu is None or ncpu < 1:
        return 1
    else:
        return ncpu


if cimaged11_omp_get_max_threads() == 0:
    # The code was compiled without openmp
    OPENMP = False
else:
    # Openmp threading can be used
    OPENMP = True
    check_multiprocessing()


# For 32 or 64 bits
nbyte = struct.calcsize("P")  # 4 or 8

if nbyte == 8:

    def put_incr(*a, **k):
        """redirects to put_incr64"""
        return put_incr64(*a, **k)


if nbyte == 4:

    def put_incr(*a, **k):
        """redirects to put_incr32"""
        return put_incr32(*a, **k)


# Add / fix the docstrings


def fix_doc(oldstring, to_be_added):
    """Adds a description of the function to the f2py string"""
    if oldstring.find("Wrapper for"):
        try:
            head, tail = oldstring.split("Wrapper for")
        except:
            print(oldstring)
            print(to_be_added)
            raise
        iname = tail.find("\n")
        return head + tail[:iname] + " " + to_be_added + tail[iname:]
    else:
        return oldstring + to_be_added


def fill_in_docstrings():
    for name in cImageD11_docstrings.__all__:
        doc = getattr(cImageD11_docstrings, name)
        if name in globals():
            func = globals()[name]
            func.__doc__ = fix_doc(func.__doc__, doc)


if not C2_BACKEND:
    fill_in_docstrings()

    def _planes_to_aos_in(arr, k):
        if isinstance(arr, tuple):
            if len(arr) != k:
                raise ValueError("Expected %d planes, got %d" % (k, len(arr)))
            if len(arr[0]) == 0:
                return np.empty((0, k), dtype=np.float64)
            return np.column_stack([np.asarray(c, dtype=np.float64) for c in arr])
        a = np.asarray(arr, dtype=np.float64)
        if a.ndim == 2 and a.shape[1] == k and a.flags.c_contiguous:
            return a
        if a.ndim == 2 and a.shape[0] == k and a.shape[1] != k:
            return np.ascontiguousarray(a.T, dtype=np.float64)
        return np.ascontiguousarray(a, dtype=np.float64)

    def _planes_out_prepare(out, k, copy_in=False):
        if isinstance(out, tuple):
            if len(out) != k:
                raise ValueError("Expected %d planes, got %d" % (k, len(out)))
            n = len(out[0])
            if copy_in:
                buf = (
                    np.column_stack([np.asarray(c, dtype=np.float64) for c in out])
                    if n > 0
                    else np.empty((0, k), dtype=np.float64)
                )
            else:
                buf = np.empty((n, k), dtype=np.float64)

            def copy_back():
                for i in range(k):
                    out[i][:] = buf[:, i]

            return buf, copy_back

        if (
            isinstance(out, np.ndarray)
            and out.ndim == 2
            and out.shape[1] == k
            and out.dtype == np.float64
            and out.flags.c_contiguous
            and out.flags.writeable
        ):
            return out, None

        if out.ndim == 2 and out.shape[0] == k and out.shape[1] != k:
            n = out.shape[1]
            buf = (
                np.ascontiguousarray(out.T, dtype=np.float64).copy()
                if copy_in
                else np.empty((n, k), dtype=np.float64)
            )

            def copy_back():
                out[:] = buf.T

            return buf, copy_back

        n = out.shape[0]
        buf = (
            np.ascontiguousarray(out, dtype=np.float64).copy()
            if copy_in
            else np.empty((n, k), dtype=np.float64)
        )

        def copy_back():
            out[:] = buf

        return buf, copy_back

    def _wraps_legacy(orig):
        assigned = tuple(a for a in functools.WRAPPER_ASSIGNMENTS if hasattr(orig, a))
        return functools.wraps(orig, assigned=assigned)

    _orig_compute_xlylzl = compute_xlylzl
    _orig_compute_xlylzl_xpos_variable = compute_xlylzl_xpos_variable
    _orig_compute_geometry = compute_geometry
    _orig_compute_gv = compute_gv
    _orig_score = score
    _orig_score_and_refine = score_and_refine
    _orig_score_and_assign = score_and_assign
    _orig_refine_assigned = refine_assigned
    _orig_splat = splat
    _orig_score_gvec_z = score_gvec_z

    @_wraps_legacy(_orig_compute_xlylzl)
    def compute_xlylzl(s, f, p, r, dist, xlylzl):
        buf, cb = _planes_out_prepare(xlylzl, 3)
        res = _orig_compute_xlylzl(
            np.asarray(s, dtype=np.float64),
            np.asarray(f, dtype=np.float64),
            np.asarray(p, dtype=np.float64),
            np.asarray(r, dtype=np.float64),
            np.asarray(dist, dtype=np.float64),
            buf,
        )
        if cb is not None:
            cb()
        return res

    @_wraps_legacy(_orig_compute_xlylzl_xpos_variable)
    def compute_xlylzl_xpos_variable(s, f, p, r, dist, xpos, xlylzl):
        buf, cb = _planes_out_prepare(xlylzl, 3)
        res = _orig_compute_xlylzl_xpos_variable(
            np.asarray(s, dtype=np.float64),
            np.asarray(f, dtype=np.float64),
            np.asarray(p, dtype=np.float64),
            np.asarray(r, dtype=np.float64),
            np.asarray(dist, dtype=np.float64),
            np.asarray(xpos, dtype=np.float64),
            buf,
        )
        if cb is not None:
            cb()
        return res

    @_wraps_legacy(_orig_compute_geometry)
    def compute_geometry(xlylzl, omega, omegasign, wvln, wedge, chi, t, out):
        xyz_in = _planes_to_aos_in(xlylzl, 3)
        buf, cb = _planes_out_prepare(out, 6)
        res = _orig_compute_geometry(
            xyz_in,
            np.asarray(omega, dtype=np.float64),
            omegasign,
            wvln,
            wedge,
            chi,
            np.asarray(t, dtype=np.float64),
            buf,
        )
        if cb is not None:
            cb()
        return res

    @_wraps_legacy(_orig_compute_gv)
    def compute_gv(xlylzl, omega, omegasign, wvln, wedge, chi, t, gv):
        xyz_in = _planes_to_aos_in(xlylzl, 3)
        buf, cb = _planes_out_prepare(gv, 3)
        res = _orig_compute_gv(
            xyz_in,
            np.asarray(omega, dtype=np.float64),
            omegasign,
            wvln,
            wedge,
            chi,
            np.asarray(t, dtype=np.float64),
            buf,
        )
        if cb is not None:
            cb()
        return res

    @_wraps_legacy(_orig_score)
    def score(ubi, gv, tol):
        return _orig_score(ubi, _planes_to_aos_in(gv, 3), tol)

    @_wraps_legacy(_orig_score_and_refine)
    def score_and_refine(ubi, gv, tol):
        return _orig_score_and_refine(ubi, _planes_to_aos_in(gv, 3), tol)

    @_wraps_legacy(_orig_score_and_assign)
    def score_and_assign(ubi, gv, tol, drlv2, labels, label):
        return _orig_score_and_assign(
            ubi, _planes_to_aos_in(gv, 3), tol, drlv2, labels, label
        )

    @_wraps_legacy(_orig_refine_assigned)
    def refine_assigned(ubi, gv, labels, label):
        return _orig_refine_assigned(ubi, _planes_to_aos_in(gv, 3), labels, label)

    @_wraps_legacy(_orig_splat)
    def splat(rgba, gve, u, npx):
        return _orig_splat(rgba, _planes_to_aos_in(gve, 3), u, npx)

    @_wraps_legacy(_orig_score_gvec_z)
    def score_gvec_z(ubi, ub, gv, g0, g1, g2, e, recompute):
        gv_in = _planes_to_aos_in(gv, 3)
        b0, cb0 = _planes_out_prepare(g0, 3, copy_in=True)
        b1, cb1 = _planes_out_prepare(g1, 3, copy_in=True)
        b2, cb2 = _planes_out_prepare(g2, 3, copy_in=True)
        be, cbe = _planes_out_prepare(e, 3, copy_in=True)
        res = _orig_score_gvec_z(ubi, ub, gv_in, b0, b1, b2, be, recompute)
        if cb0 is not None:
            cb0()
        if cb1 is not None:
            cb1()
        if cb2 is not None:
            cb2()
        if cbe is not None:
            cbe()
        return res

assert verify_rounding(20) == 0, "Problem with cImageD11 fast rounding code"



# dsb = np.floor( cf.ds * istep ).astype(int).clip(0,hbins-1)
@numba.njit(parallel=True, cache = True)
def array_bin( ary, inverse_step, nbins ):
    """ Find integer bins for array reals from 0 to nbins and 1/step
    returns int( floor( ary * inverse_step ) ).clip(0,nbins-1)
    """
    out = np.zeros( ary.shape[0], dtype=np.dtype(np.intp) )
    for i in numba.prange( len(ary) ):
        j = int(np.floor(ary[i] * inverse_step)) # find bin
        j = min(max(0,j), nbins-1) # clip to range
        out[i] = j
    return out


@numba.njit(parallel=True, cache = True)
def array_lt( ary, cut, out):
    """ parallel ary < cut """
    for i in numba.prange(ary.size):
        out[i] = ary[i] < cut


@numba.njit(parallel=True, cache = True)
def parallel_zeros( shape, dtype ):
    """ Like numpy.zeros but threaded """
    a = np.empty( shape, dtype=dtype )
    for i in numba.prange( a.size ):
        a.flat[i] = 0
    return a
