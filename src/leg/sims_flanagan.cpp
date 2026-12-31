// Copyright (c) 2023-2026 Dario Izzo (dario.izzo@gmail.com)
//                          Advanced Concepts Team, European Space Agency (ESA)
//
// This file is part of the kep3 library.
//
// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <optional>
#include <vector>

#include <boost/range/algorithm.hpp>

#include <fmt/core.h>
#include <fmt/ranges.h>

#include <xtensor/containers/xarray.hpp>
#include <xtensor/containers/xadapt.hpp>
#include <xtensor/generators/xbuilder.hpp>
#include <xtensor/io/xio.hpp>
#include <xtensor/core/xmath.hpp>
#include <xtensor/views/xview.hpp>

#include <kep3/core_astro/constants.hpp>
#include <kep3/core_astro/propagate_lagrangian.hpp>
#include <kep3/epoch.hpp>
#include <kep3/leg/sf_checks.hpp>
#include <kep3/leg/sims_flanagan.hpp>
#include <kep3/linalg.hpp>

namespace kep3::leg
{

using kep3::linalg::_dot;
using kep3::linalg::mat61;

// Constructors
sims_flanagan::sims_flanagan(const std::array<std::array<double, 3>, 2> &rvs, double ms,
                             const std::vector<double> &throttles,
                             // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
                             const std::array<std::array<double, 3>, 2> &rvf, double mf, double tof, double max_thrust,
                             double veff, double mu, double cut)
    : m_rvs(rvs), m_ms(ms), m_throttles(throttles), m_rvf(rvf), m_mf(mf), m_tof(tof), m_max_thrust(max_thrust),
      m_veff(veff), m_mu(mu), m_cut(cut), m_nseg(static_cast<unsigned>(m_throttles.size()) / 3u),
      m_nseg_fwd(static_cast<unsigned>(static_cast<double>(m_nseg) * m_cut)), m_nseg_bck(m_nseg - m_nseg_fwd)
{
    kep3::leg::_sanity_checks(m_throttles, m_tof, m_max_thrust, m_veff, m_mu, m_cut, m_nseg, m_nseg_fwd, m_nseg_bck);
}

// Setters
void sims_flanagan::set_tof(double tof)
{
    kep3::leg::_check_tof(tof);
    m_tof = tof;
}
void sims_flanagan::set_rvs(const std::array<std::array<double, 3>, 2> &rv)
{
    m_rvs = rv;
}
void sims_flanagan::set_ms(double mass)
{
    m_ms = mass;
}

void sims_flanagan::set_throttles(const std::vector<double>::const_iterator &it1,
                                  const std::vector<double>::const_iterator &it2)
{
    if (((std::distance(it1, it2) % 3) != 0) || std::distance(it1, it2) <= 0) {
        throw std::logic_error("The throttles of a sims_flanagan leg are being set with invalid iterators.");
    }
    m_throttles.resize(static_cast<size_t>(std::distance(it1, it2)));
    std::copy(it1, it2, m_throttles.begin());
    m_nseg = static_cast<unsigned>(m_throttles.size()) / 3u;
    m_nseg_fwd = static_cast<unsigned>(static_cast<double>(m_nseg) * m_cut);
    m_nseg_bck = m_nseg - m_nseg_fwd;
}
void sims_flanagan::set_throttles(const std::vector<double> &throttles)
{
    set_throttles(throttles.begin(), throttles.end());
}

void sims_flanagan::set_rvf(const std::array<std::array<double, 3>, 2> &rv)
{
    m_rvf = rv;
}
void sims_flanagan::set_mf(double mass)
{
    m_mf = mass;
}
void sims_flanagan::set_max_thrust(double max_thrust)
{
    kep3::leg::_check_max_thrust(max_thrust);
    m_max_thrust = max_thrust;
}
void sims_flanagan::set_veff(double veff)
{
    kep3::leg::_check_veff(veff);
    m_veff = veff;
}
void sims_flanagan::set_mu(double mu)
{
    kep3::leg::_check_mu(mu);
    m_mu = mu;
}
void sims_flanagan::set_cut(double cut)
{
    kep3::leg::_check_cut(cut);
    m_cut = cut;
    m_nseg_fwd = static_cast<unsigned>(static_cast<double>(m_nseg) * m_cut);
    m_nseg_bck = m_nseg - m_nseg_fwd;
}
void sims_flanagan::set(const std::array<std::array<double, 3>, 2> &rvs, double ms,
                        const std::vector<double> &throttles,
                        // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
                        const std::array<std::array<double, 3>, 2> &rvf, double mf, double tof, double max_thrust,
                        double veff, double mu, double cut)
{
    kep3::leg::_sanity_checks(m_throttles, m_tof, m_max_thrust, m_veff, m_mu, m_cut, m_nseg, m_nseg_fwd, m_nseg_bck);
    m_rvs = rvs;
    m_ms = ms;
    m_throttles = throttles;
    m_rvf = rvf;
    m_mf = mf;
    m_tof = tof;
    m_max_thrust = max_thrust;
    m_veff = veff;
    m_mu = mu;
    m_cut = cut;
    m_nseg = static_cast<unsigned>(m_throttles.size()) / 3u;
    m_nseg_fwd = static_cast<unsigned>(static_cast<double>(m_nseg) * m_cut);
    m_nseg_bck = m_nseg - m_nseg_fwd;
}

// Getters
double sims_flanagan::get_tof() const
{
    return m_tof;
}
const std::array<std::array<double, 3>, 2> &sims_flanagan::get_rvs() const
{
    return m_rvs;
}
double sims_flanagan::get_ms() const
{
    return m_ms;
}
const std::vector<double> &sims_flanagan::get_throttles() const
{
    return m_throttles;
}
const std::array<std::array<double, 3>, 2> &sims_flanagan::get_rvf() const
{
    return m_rvf;
}
double sims_flanagan::get_mf() const
{
    return m_mf;
}
double sims_flanagan::get_max_thrust() const
{
    return m_max_thrust;
}
double sims_flanagan::get_veff() const
{
    return m_veff;
}
double sims_flanagan::get_mu() const
{
    return m_mu;
}
double sims_flanagan::get_cut() const
{
    return m_cut;
}
unsigned sims_flanagan::get_nseg() const
{
    return m_nseg;
}
unsigned sims_flanagan::get_nseg_fwd() const
{
    return m_nseg_fwd;
}
unsigned sims_flanagan::get_nseg_bck() const
{
    return m_nseg_bck;
}

// The core routines
std::array<double, 7> sims_flanagan::compute_mismatch_constraints() const
{
    // We introduce some convenience variables
    std::array<double, 3> dv{};
    const double veff = m_veff;
    const double dt = m_tof / static_cast<double>(m_nseg);
    const double c = m_max_thrust * dt;
    // Forward pass
    // Initial state
    std::array<std::array<double, 3>, 2> rv_fwd(get_rvs());
    double mass_fwd = get_ms();
    // We propagate for a first dt/2 (only if there is at least one forward segment)
    if (m_nseg_fwd > 0) {
        rv_fwd = propagate_lagrangian(rv_fwd, dt / 2, m_mu, false).first;
    }
    // We now loop through the forward segments and 1) add a dv + 2) propagate for dt (except on the last segment, where
    // we propagate for dt/2).
    for (decltype(m_throttles.size()) i = 0u; i < m_nseg_fwd; ++i) {
        // We compute the the dv
        dv[0] = c / mass_fwd * m_throttles[3 * i];
        dv[1] = c / mass_fwd * m_throttles[3 * i + 1];
        dv[2] = c / mass_fwd * m_throttles[3 * i + 2];
        // Add it to the current spacecraft velocity
        rv_fwd[1][0] += dv[0];
        rv_fwd[1][1] += dv[1];
        rv_fwd[1][2] += dv[2];
        // Update the mass accordingly
        const double norm_dv = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
        mass_fwd *= std::exp(-norm_dv / veff);
        // Perform the propagation
        const double prop_duration = (i == m_nseg_fwd - 1) ? dt / 2 : dt;
        rv_fwd = propagate_lagrangian(rv_fwd, prop_duration, m_mu, false).first;
    }

    // Backward pass
    // Final state
    std::array<std::array<double, 3>, 2> rv_bck(get_rvf());
    double mass_bck = get_mf();
    // We propagate for a first dt/2 (only if there is at least one backward segment)
    if (m_nseg_bck > 0) {
        rv_bck = propagate_lagrangian(rv_bck, -dt / 2, m_mu, false).first;
    }
    // We now loop through the backward segments and 1) add a dv + 2) propagate for -dt (except on the last segment,
    // where we propagate for -dt/2).
    for (decltype(m_throttles.size()) i = 0u; i < m_nseg_bck; ++i) {
        // We compute the the dv
        dv[0] = c / mass_bck * m_throttles[m_throttles.size() - 1 - 3 * i - 2];
        dv[1] = c / mass_bck * m_throttles[m_throttles.size() - 1 - 3 * i - 1];
        dv[2] = c / mass_bck * m_throttles[m_throttles.size() - 1 - 3 * i];
        // Subtract it (remember we are going backward) to the current spacecraft velocity
        rv_bck[1][0] -= dv[0];
        rv_bck[1][1] -= dv[1];
        rv_bck[1][2] -= dv[2];
        // Update the mass accordingly (will increase as we go backward)
        double norm_dv = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
        mass_bck *= std::exp(norm_dv / veff);
        // Perform the propagation
        double prop_duration = (i == m_nseg_bck - 1) ? -dt / 2 : -dt;
        rv_bck = propagate_lagrangian(rv_bck, prop_duration, m_mu, false).first;
    }

    return {rv_fwd[0][0] - rv_bck[0][0], rv_fwd[0][1] - rv_bck[0][1], rv_fwd[0][2] - rv_bck[0][2],
            rv_fwd[1][0] - rv_bck[1][0], rv_fwd[1][1] - rv_bck[1][1], rv_fwd[1][2] - rv_bck[1][2],
            mass_fwd - mass_bck};
}

std::vector<double> sims_flanagan::compute_throttle_constraints() const
{
    std::vector<double> retval(m_nseg);
    for (decltype(m_throttles.size()) i = 0u; i < m_nseg; ++i) {
        retval[i] = m_throttles[3 * i] * m_throttles[3 * i] + m_throttles[3 * i + 1] * m_throttles[3 * i + 1]
                    + m_throttles[3 * i + 2] * m_throttles[3 * i + 2] - 1.;
    }
    return retval;
}

mat61 _dyn(std::array<std::array<double, 3>, 2> rv, double mu)
{
    mat61 retval;
    auto R3 = std::pow(rv[0][0] * rv[0][0] + rv[0][1] * rv[0][1] + rv[0][2] * rv[0][2], 1.5);
    retval(0, 0) = rv[1][0];
    retval(1, 0) = rv[1][1];
    retval(2, 0) = rv[1][2];
    retval(3, 0) = -mu / R3 * rv[0][0];
    retval(4, 0) = -mu / R3 * rv[0][1];
    retval(5, 0) = -mu / R3 * rv[0][2];
    return retval;
}

// Performs the state updates for nseg sarting from rvs, ms. Computes all gradient information
std::pair<std::array<double, 49>, std::vector<double>> sims_flanagan::gradients_multiple_impulses(
    std::vector<double>::const_iterator th1, std::vector<double>::const_iterator th2,
    // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
    const std::array<std::array<double, 3>, 2> &rvs, double ms, double c, double a, double dt) const
{
    assert(std::distance(th1, th2) % 3 == 0u);
    auto nseg = static_cast<unsigned>(std::distance(th1, th2) / 3u);

    // Corner case: nseg is zero
    if (nseg == 0) {
        std::array<double, 49> grad_rvm{}; // The mismatch constraints gradient w.r.t. extended state r,v,m
        auto xgrad_rvm = xt::adapt(grad_rvm, {7u, 7u});
        xgrad_rvm = xt::eye(7);
        std::vector<double> grad(7, 0.); // The mismatch constraints gradient w.r.t. throttles (0 in this case) and tof
        return std::make_pair(grad_rvm, std::move(grad));
    }
    // NOTE: we work on flat, row-major buffers and plain loops, as this is much faster than xtensor for these sizes.
    // The gradients are taken w.r.t. the variables [throttles (3 nseg), ms, tof], hence they have nvar columns.
    const std::size_t nvar = static_cast<std::size_t>(nseg) * 3u + 2u;
    const std::size_t ims = nvar - 2u;  // column of ms
    const std::size_t itof = nvar - 1u; // column of tof
    std::vector<double> m(nseg + 1u, 0.);
    std::vector<double> dm((nseg + 1u) * nvar, 0.);                        // dm[i] is the row i (1 x nvar)
    std::vector<double> Dv(static_cast<std::size_t>(nseg) * 3u, 0.);       // Dv[i] is (3)
    std::vector<double> dDv(static_cast<std::size_t>(nseg) * 3u * nvar, 0.); // dDv[i] is (3 x nvar)
    std::vector<std::array<double, 36>> M(nseg + 1u);                      // The STMs
    std::vector<std::array<double, 36>> Mc(nseg + 1u);                     // Mc will contain [Mn@..@M0,Mn@..@M1, Mn]
    std::vector<std::array<double, 6>> f(nseg + 1u);                       // The dynamics
    // Initialize values
    m[0] = ms;
    dm[ims] = 1.;
    // 1 - We compute the mass schedule and related gradients
    for (decltype(nseg) i = 0; i < nseg; ++i) {
        const auto u = th1 + static_cast<std::ptrdiff_t>(3u * i);
        const double un = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
        const double c_m = c / m[i];
        const double Dvn = c_m * un;
        const double exp_Dvn = std::exp(-Dvn * a);
        const double *dm_i = dm.data() + i * nvar;
        double *dm_next = dm.data() + (i + 1u) * nvar;
        m[i + 1] = m[i] * exp_Dvn;
        // dDv[i] = c / m du - c / m^2 u^T dm + max_thrust / m u^T dtof / nseg
        for (auto k = 0u; k < 3u; ++k) {
            Dv[3u * i + k] = c_m * u[k];
            double *row = dDv.data() + (3u * i + k) * nvar;
            const double coeff = -c_m / m[i] * u[k];
            for (std::size_t j = 0u; j < nvar; ++j) {
                row[j] = coeff * dm_i[j];
            }
            row[3u * i + k] += c_m;
            row[itof] += m_max_thrust / m[i] * u[k] / nseg;
        }
        // dDvn = c / m / un u du - c / m^2 un dm + max_thrust / m un dtof / nseg
        // dm[i+1] = -m[i+1] a dDvn + exp(-Dvn a) dm[i]
        const double coeff = m[i + 1] * a * c_m / m[i] * un + exp_Dvn;
        for (std::size_t j = 0u; j < nvar; ++j) {
            dm_next[j] = coeff * dm_i[j];
        }
        for (auto k = 0u; k < 3u; ++k) {
            dm_next[3u * i + k] -= m[i + 1] * a * c_m / un * u[k];
        }
        dm_next[itof] -= m[i + 1] * a * m_max_thrust / m[i] * un / nseg;
    }
    // 2 - We compute the various STMs
    std::array<std::array<double, 3>, 2> rv_it(rvs);
    std::optional<std::array<double, 36>> M_it;
    for (decltype(nseg) i = 0; i < nseg + 1; ++i) {
        auto dur = dt;
        if (i == 0 || i == nseg) {
            dur = dt / 2;
        }

        std::tie(rv_it, M_it) = kep3::propagate_lagrangian(rv_it, dur, m_mu, true);
        assert(M_it);
        // NOLINTNEXTLINE(bugprone-unchecked-optional-access)
        M[i] = *M_it;
        const auto dyn = _dyn(rv_it, m_mu);
        std::copy(dyn.begin(), dyn.end(), f[i].begin());
        // And add the impulse if needed
        if (i < nseg) {
            rv_it[1][0] += Dv[3u * i];
            rv_it[1][1] += Dv[3u * i + 1u];
            rv_it[1][2] += Dv[3u * i + 2u];
        }
    }

    // 3 - We now need to apply the chain rule to assemble the gradients we want (i.e. not w.r.t DV but w.r.t. u etc...)
    Mc[nseg] = M[nseg]; // Mc will contain [Mn@..@M0,Mn@..@M1, Mn]
    for (decltype(nseg) i = 1; i < nseg + 1; ++i) {
        Mc[nseg - i] = _dot(Mc[nseg - i + 1], M[nseg - i]);
    }
    // The d/dDvi * dDvi/d[u, ms, tof] terms, all at once. - example: M3 @ Iv @ dDv2 + M3 @ M2 @ Iv @ dDv1 + M3 @ M2 @ M1
    // @ Iv @ dDv0, where Iv (the gradient of x w.r.t. v) selects the last three columns of the STMs.
    std::vector<double> grad_x(6u * nvar, 0.);
    for (decltype(nseg) i = 0; i < nseg; ++i) {
        for (auto r = 0u; r < 6u; ++r) {
            double *g = grad_x.data() + r * nvar;
            for (auto k = 0u; k < 3u; ++k) {
                const double w = Mc[i + 1][6u * r + 3u + k];
                const double *row = dDv.data() + (3u * i + k) * nvar;
                for (std::size_t j = 0u; j < nvar; ++j) {
                    g[j] += w * row[j];
                }
            }
        }
    }
    // The explicit d/dtof term - example: (0.5 * f3 + M3 @ f2 + M3 @ M2 @ f1 + 0.5 * M3 @ M2 @ M1 @ f0) / N
    std::array<double, 6> grad_tof = f[nseg];
    for (auto r = 0u; r < 6u; ++r) {
        grad_tof[r] *= 0.5;
    }
    for (decltype(nseg) i = 0; i + 1 < nseg; ++i) { // i+1 < nseg avoids overflow
        const auto Mf = _dot(Mc[i + 2], f[i + 1]);
        for (auto r = 0u; r < 6u; ++r) {
            grad_tof[r] += Mf[r];
        }
    }
    const auto Mf0 = _dot(Mc[1], f[0]);
    for (auto r = 0u; r < 6u; ++r) {
        grad_tof[r] += 0.5 * Mf0[r];
    }

    // Allocate the return values
    std::array<double, 49> grad_rvm{}; // The mismatch constraints gradient w.r.t. extended state r,v,m
    const std::size_t ncols = static_cast<std::size_t>(nseg) * 3u + 1u;
    std::vector<double> grad(ncols * 7u, 0.); // The mismatch constraints gradient w.r.t. throttles and tof
    // Copying in the computed derivatives (the variable order in the output is u, tof)
    const double *dm_f = dm.data() + nseg * nvar;
    for (auto r = 0u; r < 6u; ++r) {
        const double *g = grad_x.data() + r * nvar;
        std::copy(g, g + ims, grad.begin() + static_cast<std::ptrdiff_t>(r * ncols));
        grad[r * ncols + ims] = grad_tof[r] / nseg + g[itof];
        std::copy(Mc[0].begin() + 6 * r, Mc[0].begin() + 6 * r + 6, grad_rvm.begin() + 7 * r);
        grad_rvm[7u * r + 6u] = g[ims];
    }
    std::copy(dm_f, dm_f + ims, grad.begin() + static_cast<std::ptrdiff_t>(6u * ncols));
    grad[6u * ncols + ims] = dm_f[itof];
    grad_rvm[48] = dm_f[ims];
    return std::make_pair(grad_rvm, std::move(grad));
}

std::pair<std::array<double, 49>, std::vector<double>>
sims_flanagan::gradients_fwd(std::vector<double>::const_iterator th1, std::vector<double>::const_iterator th2,
                             // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
                             const std::array<std::array<double, 3>, 2> &rvs, double ms, double c, double a,
                             double dt) const
{
    return gradients_multiple_impulses(th1, th2, rvs, ms, c, a, dt);
}

std::pair<std::array<double, 49>, std::vector<double>>
sims_flanagan::gradients_bck(std::vector<double>::const_iterator th1, std::vector<double>::const_iterator th2,
                             // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
                             const std::array<std::array<double, 3>, 2> &rvf_orig, double mf, double c, double a,
                             double dt) const
{
    // 1) we invert the starting velocity.
    auto rvf = rvf_orig;
    rvf[1][0] = -rvf[1][0];
    rvf[1][1] = -rvf[1][1];
    rvf[1][2] = -rvf[1][2];

    // 2) we reverse the throttles ([1,2,3,4,5,6] -> [4,5,6,1,2,3])
    auto size = static_cast<unsigned>(std::distance(th1, th2));
    // Create a new vector to store the reversed values three by three.
    // Here we allocate a vector. Might be not necessary using the C++ range library?
    std::vector<double> reversed_throttles(size);
    // Iterate in reverse order with a step of three
    for (decltype(size) i = 0u, j = size - 1; i < size; i += 3, j -= 3) {
        // Copy three elements at a time in reverse order
        reversed_throttles[j - 2] = *(th1 + i);
        reversed_throttles[j - 1] = *(th1 + i + 1);
        reversed_throttles[j] = *(th1 + i + 2);
    }

    // 3) We reverse the veff, hence veff (a = 1/veff)
    a = -a;

    // 4) We then compute gradients as if this was a forward leg
    auto [grad_rvm, grad]
        = gradients_multiple_impulses(reversed_throttles.begin(), reversed_throttles.end(), rvf, mf, c, a, dt);
    // 5) We have computed dxf/dxs and dxf/dus, but the initial and final velocites (and us) had their sign
    // inverted! We thus need to account for that and change sign once again of the relevant entries.
    // We also must account for changes in the mass equation (now -a)
    auto xgrad_rvm = xt::adapt(grad_rvm, {7u, 7u});
    xt::view(xgrad_rvm, xt::range(3, 6), xt::all()) *= -1; // dvf/dall
    xt::view(xgrad_rvm, xt::all(), xt::range(0, 3)) *= -1; // dmc/drs
    xt::view(xgrad_rvm, xt::all(), xt::range(6, 7)) *= -1; // dmc/dmf

    auto xgrad = xt::adapt(grad, {7u, size + 1u});
    xt::view(xgrad, xt::range(3, 6), xt::all()) *= -1;    // dvf/dall
    xt::view(xgrad, xt::all(), xt::range(0, size)) *= -1; // dmc/dus

    // 6) Note that the throttles in xgrad are ordered in reverse. Before returning we must restore the forward order
    xt::view(xgrad, xt::all(), xt::range(0, size)) = xt::flip(xt::view(xgrad, xt::all(), xt::range(0, size)), 1);
    for (decltype(size) i = 0u; i < size / 3; ++i) {
        xt::view(xgrad, xt::all(), xt::range(3 * i, 3 * i + 3))
            = xt::flip(xt::view(xgrad, xt::all(), xt::range(3 * i, 3 * i + 3)), 1);
    }
    // And finally return.
    return std::make_pair(grad_rvm, std::move(grad));
}

// Computes the gradient of the mismatch constraints w.r.t. xs, xf and [throttles, tof]
std::tuple<std::array<double, 49>, std::array<double, 49>, std::vector<double>> sims_flanagan::compute_mc_grad() const
{
    // Preliminaries
    const auto dt = m_tof / static_cast<double>(m_nseg); // dt
    const auto c = m_max_thrust * dt;                    // T*tof/nseg
    const auto a = 1. / m_veff;                // 1/veff

    // We compute for the forward half-leg: dxf/dxs and dxf/dxu (the gradients w.r.t. initial state ant throttles )
    auto [grad_rvm, grad_fwd]
        = gradients_fwd(m_throttles.begin(), m_throttles.begin() + static_cast<unsigned>(3 * m_nseg_fwd), get_rvs(),
                        get_ms(), c, a, dt);
    // We compute for the backward half-leg: dxf/dxs and dxf/dxu (the gradients w.r.t. final state and throttles )
    auto [grad_rvm_bck, grad_bck] = gradients_bck(m_throttles.begin() + static_cast<unsigned>(3 * m_nseg_fwd),
                                                  m_throttles.end(), get_rvf(), get_mf(), c, a, dt);

    // We assemble the final results
    std::vector<double> grad_final(static_cast<size_t>(7) * (m_nseg * 3u + 1u), 0.);
    auto xgrad_final = xt::adapt(grad_final, {7u, static_cast<unsigned>(m_nseg) * 3u + 1u});
    auto xgrad_fwd = xt::adapt(grad_fwd, {7u, static_cast<unsigned>(m_nseg_fwd) * 3u + 1u});
    auto xgrad_bck = xt::adapt(grad_bck, {7u, static_cast<unsigned>(m_nseg - m_nseg_fwd) * 3u + 1u});

    // Copy the gradient w.r.t. the forward throttles as is
    xt::view(xgrad_final, xt::all(), xt::range(0, m_nseg_fwd * 3))
        = xt::view(xgrad_fwd, xt::all(), xt::range(0, m_nseg_fwd * 3));

    // Copy the gradient w.r.t. the backward throttles as is
    xt::view(xgrad_final, xt::all(), xt::range(m_nseg_fwd * 3, m_nseg * 3))
        = xt::view(xgrad_bck, xt::all(), xt::range(0, (m_nseg - m_nseg_fwd) * 3));

    // Copy the gradient w.r.t. tof as fwd-bck
    xt::view(xgrad_final, xt::all(), xt::range(m_nseg * 3, m_nseg * 3 + 1))
        = xt::view(xgrad_fwd, xt::all(), xt::range(m_nseg_fwd * 3, m_nseg_fwd * 3 + 1)) / m_nseg * m_nseg_fwd
          - xt::view(xgrad_bck, xt::all(), xt::range((m_nseg - m_nseg_fwd) * 3, (m_nseg - m_nseg_fwd) * 3 + 1)) / m_nseg
                * (m_nseg - m_nseg_fwd);
    return {grad_rvm, grad_rvm_bck, std::move(grad_final)};
}

std::vector<double> sims_flanagan::compute_tc_grad() const
{
    std::vector<double> retval(static_cast<size_t>(m_nseg) * m_nseg * 3u, 0);
    for (decltype(m_throttles.size()) i = 0u; i < m_nseg; ++i) {
        retval[i * m_nseg * 3 + 3 * i] = 2 * m_throttles[3 * i];
        retval[i * m_nseg * 3 + 3 * i + 1] = 2 * m_throttles[3 * i + 1];
        retval[i * m_nseg * 3 + 3 * i + 2] = 2 * m_throttles[3 * i + 2];
    }
    return retval;
}

std::ostream &operator<<(std::ostream &s, const sims_flanagan &sf)
{
    s << fmt::format("Number of segments: {}\n", sf.get_nseg());
    s << fmt::format("Number of fwd segments: {}\n", sf.get_nseg_fwd());
    s << fmt::format("Number of bck segments: {}\n", sf.get_nseg_bck());
    s << fmt::format("Maximum thrust: {}\n", sf.get_max_thrust());
    s << fmt::format("Central body gravitational parameter: {}\n", sf.get_mu());
    s << fmt::format("Specific impulse: {}\n\n", sf.get_veff());
    s << fmt::format("Time of flight: {}\n", sf.get_tof());
    s << fmt::format("Initial mass: {}\n", sf.get_ms());
    s << fmt::format("Final mass: {}\n", sf.get_mf());
    s << fmt::format("State at departure: {}\n", sf.get_rvs());
    s << fmt::format("State at arrival: {}\n", sf.get_rvf());
    s << fmt::format("Throttles values: {}\n\n", sf.get_throttles());
    s << fmt::format("Mismatch constraints: {}\n", sf.compute_mismatch_constraints());
    s << fmt::format("Throttle constraints: {}\n\n", sf.compute_throttle_constraints());
    return s;
}

} // namespace kep3::leg