// Copyright (c) 2023-2026 Dario Izzo (dario.izzo@gmail.com)
//                          Advanced Concepts Team, European Space Agency (ESA)
//
// This file is part of the kep3 library.
//
// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <array>
#include <cmath>

#include <boost/math/tools/roots.hpp>

#include <fmt/core.h>
#include <fmt/ranges.h>

#include <xtensor-blas/xlinalg.hpp>
#include <xtensor/containers/xadapt.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/views/xview.hpp>

#include <kep3/core_astro/constants.hpp>
#include <kep3/core_astro/kepler_equations.hpp>
#include <kep3/core_astro/propagate_lagrangian.hpp>
#include <kep3/core_astro/special_functions.hpp>
#include <kep3/core_astro/stm.hpp>
#include <kep3/linalg.hpp>

namespace kep3
{

using kep3::linalg::_cross;
using kep3::linalg::_dot;
using kep3::linalg::_skew;
using kep3::linalg::mat13;
using kep3::linalg::mat16;
using kep3::linalg::mat31;
using kep3::linalg::mat32;
using kep3::linalg::mat36;
using kep3::linalg::mat61;
using kep3::linalg::mat62;
using kep3::linalg::mat63;
using kep3::linalg::mat66;
using xt::linalg::inv;

namespace
{
// Assembles the state transition matrix differentiating rf = F r0 + G v0 and vf = Ft r0 + Gt v0, given the Lagrange
// coefficients and their gradients.
std::array<double, 36> assemble_stm(const std::array<std::array<double, 3>, 2> &pos_vel0, // NOLINT
                                    double F, double G, double Ft, double Gt,             // NOLINT
                                    const mat16 &dF, const mat16 &dG, const mat16 &dFt, const mat16 &dGt)
{
    const auto &[r0, v0] = pos_vel0;
    std::array<double, 36> retval{};
    for (auto i = 0u; i < 3u; ++i) {
        for (auto j = 0u; j < 6u; ++j) {
            retval[6u * i + j] = r0[i] * dF(0, j) + v0[i] * dG(0, j);
            retval[6u * (i + 3u) + j] = r0[i] * dFt(0, j) + v0[i] * dGt(0, j);
        }
        retval[6u * i + i] += F;
        retval[6u * i + i + 3u] += G;
        retval[6u * (i + 3u) + i] += Ft;
        retval[6u * (i + 3u) + i + 3u] += Gt;
    }
    return retval;
}
} // namespace

// Here we take the lagrangian coefficient expressions for rf and vf as function of r0 and v0, and manually,
// differentiate it to obtain the state transition matrix.
std::array<double, 36> stm_lagrangian(const std::array<std::array<double, 3>, 2> &pos_vel0, double tof, // NOLINT
                                      double mu,                                                        // NOLINT
                                      double R0, double Rf, double energy,                              // NOLINT
                                      double sigma0,                                                    // NOLINT
                                      double a, double s0, double c0,                                   // NOLINT
                                      double DX, double F, double G, double Ft, double Gt)
{
    // Create xtensor fixed arrays from input (we avoid adapt as its slower in this case since all is fixed size)
    // We use row vectors (not column) as its then more conventional for gradients as the differential goes to the
    // end
    mat13 r0 = {{pos_vel0[0][0]}, {pos_vel0[0][1]}, {pos_vel0[0][2]}};
    mat13 v0 = {{pos_vel0[1][0]}, {pos_vel0[1][1]}, {pos_vel0[1][2]}};

    // We seed the gradients with the initial dr0/dx0 and dv0/dx0
    mat36 dr0 = xt::zeros<double>({3, 6});
    mat36 dv0 = xt::zeros<double>({3, 6});
    dr0(0, 0) = 1;
    dr0(1, 1) = 1;
    dr0(2, 2) = 1;
    dv0(0, 3) = 1;
    dv0(1, 4) = 1;
    dv0(2, 5) = 1;

    // 1 - We start computing the differentials of basic quantities. A differential for a scalar will be a 16 mat
    // (gradient).
    double sqrtmu = std::sqrt(mu);
    mat16 dV02 = 2. * _dot(v0, dv0);
    mat16 dR0 = 1. / R0 * _dot(r0, dr0);
    mat16 denergy = 0.5 * dV02 + mu / R0 / R0 * dR0;
    mat16 dsigma0 = ((_dot(r0, dv0) + _dot(v0, dr0))) / sqrtmu;
    mat16 da = mu / 2. / energy / energy * denergy; // a = -mu / 2 / energy
    mat16 dF, dFt, dG, dGt;

    if (a > 0) { // ellipses
        double sqrta = std::sqrt(a);
        double sinDE = std::sin(DX);
        double cosDE = std::cos(DX);

        mat16 ds0 = dsigma0 / sqrta - 0.5 * sigma0 / sqrta / sqrta / sqrta * da; // s0 = sigma0 / sqrta
        mat16 dc0 = -1. / a * dR0 + R0 / a / a * da;                             // c0 = (1- R/a)
        mat16 dDM = -1.5 * sqrtmu * tof / std::pow(sqrta, 5) * da;               // M = sqrt(mu/a**3) tof
        mat16 dDE = (dDM - (1 - cosDE) * ds0 + sinDE * dc0) / (1 + s0 * sinDE - c0 * cosDE);
        mat16 dRf = (1 - cosDE + 0.5 / sqrta * sigma0 * sinDE) * da + cosDE * dR0
                    + (sigma0 * sqrta * cosDE - (R0 - a) * sinDE) * dDE
                    + sqrta * sinDE * dsigma0; // r = a + (r0 - a) * cosDE + sigma0 * sqrta * sinDE

        // 2 - We may now compute the differentials of the Lagrange coefficients
        dF = -(1 - cosDE) / R0 * da + a / R0 / R0 * (1 - cosDE) * dR0 - a / R0 * sinDE * dDE;
        dG = (1 - F) * (R0 * dsigma0 + sigma0 * dR0) - (sigma0 * R0) * dF + (sqrta * R0 * cosDE) * dDE
             + (sqrta * sinDE) * dR0 + (0.5 * R0 * sinDE / sqrta) * da; // sqrtmu G = sigma0 r0 (1-F) + r0 sqrta sinDE
        dG = dG / sqrtmu;
        dFt = (-sqrta / R0 / Rf * cosDE) * dDE - (0.5 / sqrta / R0 / Rf * sinDE) * da
              + (sqrta / Rf / R0 / R0 * sinDE) * dR0 + (sqrta / Rf / Rf / R0 * sinDE) * dRf;
        dFt = dFt * sqrtmu;
        dGt = -(1 - cosDE) / Rf * da + a / Rf / Rf * (1 - cosDE) * dRf - a / Rf * sinDE * dDE;
    } else { // hyperbolas (sqrta is sqrt(-a))
        double sqrta = std::sqrt(-a);
        double sinhDH = std::sinh(DX); // DX is here the hyperbolic anomaly.
        double coshDH = std::cosh(DX);

        mat16 ds0 = dsigma0 / sqrta + 0.5 * sigma0 / sqrta / sqrta / sqrta * da; // s0 = sigma0 / sqrta
        mat16 dc0 = -1. / a * dR0 + R0 / a / a * da;                             // c0 = (1- R/a)
        mat16 dDN = 1.5 * sqrtmu * tof / std::pow(sqrta, 5) * da;                // N = sqrt(-mu/a**3) tof
        mat16 dDH = (dDN - (coshDH - 1) * ds0 - sinhDH * dc0) / (s0 * sinhDH + c0 * coshDH - 1);
        mat16 dRf = (1 - coshDH - 0.5 / sqrta * sigma0 * sinhDH) * da + coshDH * dR0
                    + (sigma0 * sqrta * coshDH + (R0 - a) * sinhDH) * dDH
                    + sqrta * sinhDH * dsigma0; // r = a + (r0 - a) * coshDH + sigma0 * sqrta * sinhDH

        // 2 - We may now compute the differentials of the Lagrange coefficients
        dF = -(1 - coshDH) / R0 * da + a / R0 / R0 * (1 - coshDH) * dR0 + a / R0 * sinhDH * dDH;
        dG = (1 - F) * (R0 * dsigma0 + sigma0 * dR0) - (sigma0 * R0) * dF + (sqrta * R0 * coshDH) * dDH
             + (sqrta * sinhDH) * dR0
             - (0.5 * R0 * sinhDH / sqrta) * da; // sqrtmu G = sigma0 r0 (1-F) + r0 sqrta sinhDH
        dG = dG / sqrtmu;
        dFt = (-sqrta / R0 / Rf * coshDH) * dDH + (0.5 / sqrta / R0 / Rf * sinhDH) * da
              + (sqrta / Rf / R0 / R0 * sinhDH) * dR0 + (sqrta / Rf / Rf / R0 * sinhDH) * dRf;
        dFt = dFt * sqrtmu;
        dGt = -(1 - coshDH) / Rf * da + a / Rf / Rf * (1 - coshDH) * dRf + a / Rf * sinhDH * dDH;
    }
    // 3 - And finally assemble the state transition matrix
    return assemble_stm(pos_vel0, F, G, Ft, Gt, dF, dG, dFt, dGt);
}

// Here the Lagrange coefficients are written in terms of the universal functions U_n = DS^n c_n(alpha DS^2), whose
// differentials are dU_n = U_{n-1} dDS + (n U_{n+2} - DS U_{n+1}) / 2 dalpha.
std::array<double, 36> stm_lagrangian_parabolic(const std::array<std::array<double, 3>, 2> &pos_vel0, // NOLINT
                                                double mu, double R0, double Rf,                      // NOLINT
                                                double sigma0, double alpha,                          // NOLINT
                                                double DS, double F, double G, double Ft, double Gt)
{
    const auto &[r0, v0] = pos_vel0;
    double const sqrtmu = std::sqrt(mu);

    // 1 - We start computing the differentials of basic quantities (gradients with respect to r0, v0).
    mat16 dR0 = xt::zeros<double>({1, 6});
    mat16 dsigma0 = xt::zeros<double>({1, 6});
    mat16 dalpha = xt::zeros<double>({1, 6});
    for (auto i = 0u; i < 3u; ++i) {
        dR0(0, i) = r0[i] / R0;
        dsigma0(0, i) = v0[i] / sqrtmu;
        dsigma0(0, i + 3u) = r0[i] / sqrtmu;
        dalpha(0, i) = -2. * r0[i] / (R0 * R0 * R0); // alpha = 2 / R0 - V0^2 / mu
        dalpha(0, i + 3u) = -2. * v0[i] / mu;
    }

    // 2 - The universal functions (the recursion U_n = DS^n / n! - alpha U_{n+2} is stable for short arcs) and their
    // partials with respect to alpha.
    double const z = alpha * DS * DS;
    double const U5 = std::pow(DS, 5) / 120. * stumpff_series(z, 5u);
    double const U4 = std::pow(DS, 4) / 24. * stumpff_series(z, 4u);
    double const U3 = DS * DS * DS / 6. - alpha * U5;
    double const U2 = DS * DS / 2. - alpha * U4;
    double const U1 = DS - alpha * U3;
    double const U0 = 1. - alpha * U2;
    double const U0a = -DS * U1 / 2.;
    double const U1a = (U3 - DS * U2) / 2.;
    double const U2a = (2. * U4 - DS * U3) / 2.;
    double const U3a = (3. * U5 - DS * U4) / 2.;

    // 3 - Kepler's equation sqrt(mu) tof = R0 U1 + sigma0 U2 + U3 gives the differential of DS
    mat16 dDS = -(U1 * dR0 + U2 * dsigma0 + (R0 * U1a + sigma0 * U2a + U3a) * dalpha) / Rf;
    mat16 dU1 = U0 * dDS + U1a * dalpha;
    mat16 dU2 = U1 * dDS + U2a * dalpha;
    mat16 dU3 = U2 * dDS + U3a * dalpha;
    mat16 dRf = U0 * dR0 + U1 * dsigma0 + (sigma0 * U0 + (1. - alpha * R0) * U1) * dDS
                + (R0 * U0a + sigma0 * U1a + U2a) * dalpha; // Rf = R0 U0 + sigma0 U1 + U2

    // 4 - We may now compute the differentials of the Lagrange coefficients
    mat16 dF = U2 / R0 / R0 * dR0 - dU2 / R0;                            // F = 1 - U2 / R0
    mat16 dG = -dU3 / sqrtmu;                                            // G = tof - U3 / sqrtmu
    mat16 dFt = -sqrtmu / Rf / R0 * dU1 - Ft / Rf * dRf - Ft / R0 * dR0; // Ft = -sqrtmu U1 / Rf / R0
    mat16 dGt = U2 / Rf / Rf * dRf - dU2 / Rf;                           // Gt = 1 - U2 / Rf

    // 5 - And finally assemble the state transition matrix
    return assemble_stm(pos_vel0, F, G, Ft, Gt, dF, dG, dFt, dGt);
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
mat66 _compute_Y(const mat31 &r0, const mat31 &v0, const mat31 &r, const mat31 &v, double tof, double mu)
{
    mat31 h = _cross(r, v);

    double r0_mod = std::sqrt(r0(0, 0)*r0(0, 0) + r0(1, 0)*r0(1, 0) + r0(2, 0)*r0(2, 0));
    double r_mod = std::sqrt(r(0, 0)*r(0, 0) + r(1, 0)*r(1, 0) + r(2, 0)*r(2, 0));
    double r3 = r_mod * r_mod * r_mod;

    mat32 B{};
    // Assign B(:,0) = r0 / sqrt(mu * r0_mod)
    for (std::size_t i = 0; i < 3; ++i)
        B(i, 0) = r0(i, 0) / std::sqrt(mu * r0_mod);

    // Assign B(:,1) = v0 * r0_mod / mu
    for (std::size_t i = 0; i < 3; ++i)
        B(i, 1) = v0(i, 0) * r0_mod / mu;

    mat63 fc{};
    // fc(0..2, :) = _skew(r)
    auto skew_r = _skew(r);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            fc(i, j) = skew_r(i, j);

    // fc(3..5, :) = _skew(v)
    auto skew_v = _skew(v);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            fc(i + 3, j) = skew_v(i, j);

    auto sct = -_dot(xt::eval(_dot(skew_r, skew_v) + _skew(h)), B);
    auto scb = _dot(xt::eval(mu / r3 * _dot(skew_r, skew_r) - _dot(skew_v, skew_v)), B);

    mat62 sc{};
    // sc(0..2, :) = sct
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            sc(i, j) = sct(i, j);

    // sc(3..5, :) = scb
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            sc(i + 3, j) = scb(i, j);

    auto tct = (-r + 1.5 * v * tof);
    auto tcb = (v / 2. - 1.5 * mu / r3 * r * tof);

    mat61 tc{};
    // tc(0..2, 0) = tct
    for (std::size_t i = 0; i < 3; ++i)
        tc(i, 0) = tct(i, 0);

    // tc(3..5, 0) = tcb
    for (std::size_t i = 0; i < 3; ++i)
        tc(i + 3, 0) = tcb(i, 0);

    mat66 Y{};
    // Y(:, 0..2) = fc
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            Y(i, j) = fc(i, j);

    // Y(:, 3..4) = sc (note: range(3,5) means columns 3 and 4)
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 2; ++j)
            Y(i, j + 3) = sc(i, j);

    // Y(:, 5) = tc
    for (std::size_t i = 0; i < 6; ++i)
        Y(i, 5) = tc(i, 0);

    return Y;
}

// From:
// Reynolds, Reid G. "Direct Solution of the Keplerian State Transition Matrix." Journal of Guidance, Control, and
// Dynamics 45, no. 6 (2022): 1162-1165.
std::array<double, 36> stm_reynolds(const std::array<std::array<double, 3>, 2> &pos_vel0,
                                    const std::array<std::array<double, 3>, 2> &pos_velf, double tof, double mu)
{
    mat31 r0 = {{pos_vel0[0][0], pos_vel0[0][1], pos_vel0[0][2]}};
    mat31 v0 = {{pos_vel0[1][0], pos_vel0[1][1], pos_vel0[1][2]}};
    mat31 rf = {{pos_velf[0][0], pos_velf[0][1], pos_velf[0][2]}};
    mat31 vf = {{pos_velf[1][0], pos_velf[1][1], pos_velf[1][2]}};
    // And the output (6,6)
    // std::array<double, 36> retval{};
    mat66 retval{};
    // auto retval_xt = xt::adapt(retval, shape66);
    //  Compute the STM using Reynolds' Cartesian Representation
    mat66 Y = _compute_Y(r0, v0, rf, vf, tof, mu);
    mat66 Y0 = _compute_Y(r0, v0, r0, v0, 0., mu);
    mat66 Y0inv = inv(Y0);

    retval = _dot(Y, Y0inv);
    // return retval;
    std::array<double, 36> ret{};
    std::copy(retval.begin(), retval.end(), ret.begin());
    return ret;
}

std::pair<std::array<std::array<double, 3>, 2>, std::optional<std::array<double, 36>>>
propagate_stm_reynolds(const std::array<std::array<double, 3>, 2> &pos_vel0, double tof, double mu, bool stm)
{
    auto res = kep3::propagate_lagrangian(pos_vel0, tof, mu);
    if (stm) {
        // NOLINTNEXTLINE(readability-suspicious-call-argument)
        auto retval_stm = stm_reynolds(pos_vel0, res.first, tof, mu);
        return {res.first, retval_stm};
    } else {
        return {res.first, std::nullopt};
    }
}

} // namespace kep3