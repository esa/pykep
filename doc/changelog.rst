.. _changelog:

Changelog
#########

.. _changelog_3_2_0:

3.2.0 (31-12-2026)
==================

Features
--------

- Added multiple-shooting versions of the zero-order-hold trajectory
  optimization problems: :class:`~pykep.trajopt.zoh_ms_point2point`,
  :class:`~pykep.trajopt.zoh_ms_pl2pl`, :class:`~pykep.trajopt.zoh_ms_ss_point2point`
  and :class:`~pykep.trajopt.zoh_ms_ss_pl2pl`. They are built on
  :class:`~pykep.leg.zoh_ms`, add the interior node states to the decision
  vector and enforce continuity via segment defects.

- The TOPS gym classes accept a new ``ms`` argument (default ``False``)
  selecting the multiple-shooting transcription. Added the moving-boundary TOPS
  classes :class:`~pykep.trajopt.gym.tops_twobody_mb`,
  :class:`~pykep.trajopt.gym.tops_mee_mb`, :class:`~pykep.trajopt.gym.tops_ss_mb`
  and :class:`~pykep.trajopt.gym.tops_cr3bp_mb`.

- :func:`~pykep.propagate_lagrangian` now handles parabolic and near-parabolic
  orbits. On arcs that are short with respect to the semi-major axis, Kepler's
  equation is solved in universal variables (regular at :math:`1/a = 0`) and
  the state transition matrix is computed consistently. The Stumpff functions
  use a power series around zero, where their closed forms cancel
  catastrophically.

Performance
-----------

- Small fixed-size linear algebra in the Lambert solver, the Lagrangian state
  transition matrix and the :class:`~pykep.leg.sims_flanagan` gradients now uses
  the lightweight ``kep3/linalg.hpp`` helpers and flat buffers in place of
  xtensor. Kepler's equation iterations in :func:`~pykep.propagate_lagrangian`
  share their trigonometric evaluations.

Build system
------------

- Python 3.11 is no longer supported: pykep now requires Python ≥ 3.12. The
  PyPI wheels are built against heyoka 7.15.0, which only ships wheels for
  Python ≥ 3.12.

Bug fixes
---------

- Fixed the gradient of :class:`~pykep.trajopt.pontryagin_cartesian_time` and
  :class:`~pykep.trajopt.pontryagin_equinoctial_time`: the time-of-flight
  derivative of the mass-costate constraint used the wrong component of the
  dynamics, the Cartesian version passed an incomplete parameter vector to the
  dynamics, and the equinoctial version referenced a non-existent attribute
  when ``n_rev < 0``.

- Fixed :func:`~pykep.trajopt.mim_from_hop`, whose single shooting is now solved
  via :func:`scipy.optimize.root` with a Jacobian from the variational
  equations.

- The ``talphas`` setter of :class:`~pykep.leg.sims_flanagan_alpha` now checks
  that the size of its argument matches the number of segments. Previously a
  wrongly sized vector was silently accepted.

- User-defined Python planets implementing ``eph_v`` or ``acc_v`` and returning
  a wrongly sized result now raise a :class:`ValueError` instead of producing
  an inconsistent array.

- :class:`~pykep.leg.zoh_py` now raises a :class:`ValueError` if ``cut`` is
  outside the :math:`[0, 1]` interval.

- Fixed ``get_name`` of :class:`~pykep.udpla.de440s` failing when the body is
  not given as a string.

.. _changelog_3_1_0:

3.1.0 (09-11-2026)
==================

Features
--------

- Added generic zero-order-hold multiple-shooting trajectory legs, available as
  :class:`~pykep.leg.zoh_ms` in C++ and :class:`~pykep.leg.zoh_ms_py` in pure
  Python. They accept user-provided dynamics and controls, propagate each
  segment independently in the forward or backward direction, and expose
  segment defects for enforcing trajectory continuity.

Build system
------------

- Added CMake option ``kep3_BUILD_CPP_LIBRARY`` (default ``ON``). When set to
  ``OFF``, the C++ library is not built from source and CMake will instead
  locate an existing installation via ``find_package``. A descriptive
  ``FATAL_ERROR`` is emitted if the library cannot be found. This makes it
  possible to build only the Python bindings, tests, or benchmarks against an
  already-installed ``kep3``.

Bug fixes
---------

- Fixed :class:`~pykep.utils.knn` nearest-neighbour queries. The KD-tree results
  are now normalised to arrays before unreachable entries are dropped, so a
  query that matches nothing returns three empty lists. Both the ``orbital``
  and ``euclidean`` metrics were affected.

- Fixed pickling of TOPS gym classes. The lambdas passed as ``state2cart``
  and equivalent callbacks to the internal UDP prevented serialization. They were
  replaced with :func:`functools.partial` wrapping small module-level helper
  functions (``_cart_scale``, ``_mee_to_cart``, ``_cfunc_call``), which are
  picklable by name.

- Fixed pickling of :class:`~pykep.leg.zoh`. The C++ class is bound as
  ``_zoh_cpp`` in ``pykep.core``, so pickle looked for ``pykep.leg._zoh_cpp``
  when reconstructing objects. The alias was missing from ``pykep/leg/__init__.py``
  (only ``_zoh`` was defined). Added ``_zoh_cpp = _core._zoh_cpp`` to make the
  lookup succeed, consistent with the existing ``_sims_flanagan`` and
  ``_sims_flanagan_alpha`` aliases.

- Fixed several bugs in :class:`~pykep.trajopt.pl2pl_N_impulses`: a crash when
  ``phase_free=False`` and ``t0_bounds=None`` (``t0`` was assigned instead of
  ``t0_bounds``); a dead/unreachable ``N_max < 2`` guard; ``plot_primer_vector``
  using ``MU_SUN`` instead of ``self._common_mu``; alpha lower bounds of ``0.0``
  in phase-free mode (now ``1e-3``, consistent with the non-phase-free path, to
  avoid ``log(0)`` in ``alpha2direct``). The ``pretty`` method was also corrected
  to print times-of-flight in days (the internal ``decode`` stores durations in
  seconds, and the conversion was missing).

.. _changelog_3_0_0:

3.0.0 (23-05-2026)
==================

pykep 3 is a complete reimagination of the library: a new C++23 core, a clean
pybind11 Python interface, type-erased *user-defined* abstractions (``udpla``,
``udp``, ``uda``), native integration with pagmo and heyoka, and an expanded
set of low-thrust transcriptions and benchmark problems.
