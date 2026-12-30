// Copyright (c) 2023-2026 Dario Izzo (dario.izzo@gmail.com)
//                          Advanced Concepts Team, European Space Agency (ESA)
//
// This file is part of the kep3 library.
//
// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

/// From cartesian to osculating Keplerian
/**
 * Transforms cartesian coordinates (r,v) to Keplerian elements (a,e,i,W,w,E).
 * Note that we use the eccentric anomaly (or Gudermannian if e > 1)
 */

#ifndef kep3_STM_H
#define kep3_STM_H

#include <array>
#include <optional>
#include <utility>

#include <kep3/detail/visibility.hpp>

namespace kep3
{
// From:
// Reynolds, Reid G. "Direct Solution of the Keplerian State Transition Matrix." Journal of Guidance, Control, and
// Dynamics 45, no. 6 (2022): 1162-1165.
kep3_DLL_PUBLIC std::array<double, 36> stm_reynolds(const std::array<std::array<double, 3>, 2> &pos_vel0,
                                                    const std::array<std::array<double, 3>, 2> &pos_vel, double tof,
                                                    double mu = 1.);

// From:
// Lagrange Coefficients and their (manually done) derivatives -- faster than Reynolds, more difficult to
// implement --
kep3_DLL_PUBLIC std::array<double, 36> stm_lagrangian(const std::array<std::array<double, 3>, 2> &pos_vel0, double tof,
                                                      double mu,                           // NOLINT
                                                      double R0, double Rf, double energy, // NOLINT
                                                      double sigma0,                       // NOLINT
                                                      double a, double s0, double c0,      // NOLINT
                                                      double DX, double F, double G, double Ft, double Gt);

// Same as above for (nearly) parabolic orbits, where the semi-major axis is not usable. The gradients are computed
// using the universal functions U[n](DS, alpha) for n = 0..5, with alpha = 1/a, and are thus regular at alpha = 0.
kep3_DLL_PUBLIC std::array<double, 36> stm_lagrangian_parabolic(const std::array<std::array<double, 3>, 2> &pos_vel0,
                                                                double mu, double R0, double Rf, double sigma0,
                                                                double alpha, double DS, const std::array<double, 6> &U,
                                                                double F, double G, double Ft, double Gt);

// For consistency we offer the same interface we have for propagate lagrangian to access Reynolds stm.
kep3_DLL_PUBLIC std::pair<std::array<std::array<double, 3>, 2>, std::optional<std::array<double, 36>>>
propagate_stm_reynolds(const std::array<std::array<double, 3>, 2> &pos_vel0, double tof, double mu = 1.,
                       bool stm = false);

} // namespace kep3
#endif // kep3_IC2mee2IC_H