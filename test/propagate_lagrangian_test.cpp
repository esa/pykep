// Copyright (c) 2023-2026 Dario Izzo (dario.izzo@gmail.com)
//                          Advanced Concepts Team, European Space Agency (ESA)
//
// This file is part of the kep3 library.
//
// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/move/detail/meta_utils.hpp>
#include <functional>
#include <stdexcept>

#include <fmt/core.h>
#include <fmt/ranges.h>

#include <kep3/core_astro/constants.hpp>
#include <kep3/core_astro/ic2par2ic.hpp>
#include <kep3/core_astro/kepler_equations.hpp>
#include <kep3/core_astro/propagate_lagrangian.hpp>
#include <kep3/core_astro/special_functions.hpp>

#include "catch.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using kep3::propagate_lagrangian;
using kep3::propagate_lagrangian_u;

void test_propagate_lagrangian(
    const std::function<std::pair<std::array<std::array<double, 3>, 2>, std::optional<std::array<double, 36>>>(
        const std::array<std::array<double, 3>, 2> &, double, double, bool)> &propagate,
    unsigned int N = 10000)
{
    { // Elliptical circular motion xy
        std::array<std::array<double, 3>, 2> pos_vel0 = {{{1., 0, 0.}, {0., 1., 0.}}};
        auto res = propagate(pos_vel0, kep3::pi / 2., 1., false);
        auto &[pos, vel] = res.first;

        REQUIRE_THAT(pos[0], WithinAbs(0., 1e-14));
        REQUIRE_THAT(pos[1], WithinAbs(1., 1e-14));
        REQUIRE_THAT(pos[2], WithinAbs(0., 1e-14));
        REQUIRE_THAT(vel[0], WithinAbs(-1., 1e-14));
        REQUIRE_THAT(vel[1], WithinAbs(0., 1e-14));
        REQUIRE_THAT(vel[2], WithinAbs(0., 1e-14));
    }
    { // Elliptical circular motion xy
        std::array<std::array<double, 3>, 2> pos_vel0 = {{{1., 0, 0.}, {0., 1., 0.}}};
        auto res = propagate(pos_vel0, -kep3::pi / 2., 1., false);
        auto &[pos, vel] = res.first;

        REQUIRE_THAT(pos[0], WithinAbs(0., 1e-14));
        REQUIRE_THAT(pos[1], WithinAbs(-1., 1e-14));
        REQUIRE_THAT(pos[2], WithinAbs(0., 1e-14));
        REQUIRE_THAT(vel[0], WithinAbs(1., 1e-14));
        REQUIRE_THAT(vel[1], WithinAbs(0., 1e-14));
        REQUIRE_THAT(vel[2], WithinAbs(0., 1e-14));
    }
    { // Elliptical circular motion xz
        std::array<std::array<double, 3>, 2> pos_vel0 = {{{1., 0, 0.}, {0., 0., 1.}}};
        auto res = propagate(pos_vel0, kep3::pi / 2., 1., false);
        auto &[pos, vel] = res.first;

        REQUIRE_THAT(pos[0], WithinAbs(0., 1e-14));
        REQUIRE_THAT(pos[1], WithinAbs(0., 1e-14));
        REQUIRE_THAT(pos[2], WithinAbs(1., 1e-14));
        REQUIRE_THAT(vel[0], WithinAbs(-1., 1e-14));
        REQUIRE_THAT(vel[1], WithinAbs(0., 1e-14));
        REQUIRE_THAT(vel[2], WithinAbs(0., 1e-14));
    }
    { // Elliptical circular motion yz
        std::array<std::array<double, 3>, 2> pos_vel0 = {{{0., 1, 0.}, {0., 0., 1.}}};
        auto res = propagate(pos_vel0, kep3::pi / 2., 1., false);
        auto &[pos, vel] = res.first;

        REQUIRE_THAT(pos[0], WithinAbs(0., 1e-14));
        REQUIRE_THAT(pos[1], WithinAbs(0., 1e-14));
        REQUIRE_THAT(pos[2], WithinAbs(1., 1e-14));
        REQUIRE_THAT(vel[0], WithinAbs(0., 1e-14));
        REQUIRE_THAT(vel[1], WithinAbs(-1., 1e-14));
        REQUIRE_THAT(vel[2], WithinAbs(0., 1e-14));
    }
    // Engines
    // NOLINTNEXTLINE(cert-msc32-c, cert-msc51-cpp)
    std::mt19937 rng_engine(1220202343u);

    { // Targeting Ellipses
        std::uniform_real_distribution<double> sma_d(1.1, 10.);
        std::uniform_real_distribution<double> ecc_d(0, 0.9);
        std::uniform_real_distribution<double> incl_d(0., kep3::pi);
        std::uniform_real_distribution<double> Omega_d(0, 2 * kep3::pi);
        std::uniform_real_distribution<double> omega_d(0., kep3::pi);
        std::uniform_real_distribution<double> f_d(0, 2 * kep3::pi);
        std::uniform_real_distribution<double> time_d(-2. * kep3::pi, 2. * kep3::pi);

        // Testing on N random calls on ellipses
        for (auto i = 0u; i < N; ++i) {
            double sma = sma_d(rng_engine);
            double ecc = ecc_d(rng_engine);
            double incl = incl_d(rng_engine);
            double Omega = Omega_d(rng_engine);
            double omega = omega_d(rng_engine);
            double f = f_d(rng_engine);

            std::array<double, 6> par = {sma, ecc, incl, Omega, omega, f};
            auto pos_vel0 = kep3::par2ic(par, 1.);
            double tof = time_d(rng_engine);
            auto res0 = propagate(pos_vel0, tof, 1., false);
            auto res1 = propagate(res0.first, -tof, 1., false);
            REQUIRE(kep3_tests::floating_point_error_vector(res1.first[0], pos_vel0[0]) < 1e-13);
            REQUIRE(kep3_tests::floating_point_error_vector(res1.first[1], pos_vel0[1]) < 1e-13);
        }
    }

    { // Targeting Hyperbolas
        std::uniform_real_distribution<double> sma_d(-100, -1.1);
        std::uniform_real_distribution<double> ecc_d(2., 20.);
        std::uniform_real_distribution<double> incl_d(0., kep3::pi);
        std::uniform_real_distribution<double> Omega_d(0, 2 * kep3::pi);
        std::uniform_real_distribution<double> omega_d(0., kep3::pi);
        std::uniform_real_distribution<double> f_d(0, 2 * kep3::pi);
        std::uniform_real_distribution<double> time_d(0.1, 20.);
        // Testing on N random calls on hyperbolas
        for (auto i = 0u; i < N; ++i) {
            double sma = sma_d(rng_engine);
            double ecc = ecc_d(rng_engine);
            double incl = incl_d(rng_engine);
            double Omega = Omega_d(rng_engine);
            double omega = omega_d(rng_engine);
            double f = f_d(rng_engine);
            if (std::cos(f) > -1 / ecc) {
                std::array<double, 6> par = {sma, ecc, incl, Omega, omega, f};
                auto pos_vel0 = kep3::par2ic(par, 1.);
                double tof = time_d(rng_engine);
                auto res0 = propagate(pos_vel0, tof, 1., false);
                auto res1 = propagate(res0.first, -tof, 1., false);
                REQUIRE(kep3_tests::floating_point_error_vector(res1.first[0], pos_vel0[0]) < 1e-13);
                REQUIRE(kep3_tests::floating_point_error_vector(res1.first[1], pos_vel0[1]) < 1e-13);
            }
        }
    }
}

TEST_CASE("propagate_lagrangian")
{
    // We test both Normal and Universal variables versions.
    test_propagate_lagrangian(&propagate_lagrangian, 10000u);
    test_propagate_lagrangian(&propagate_lagrangian_u, 10000u);
}

TEST_CASE("correctness")
{
    // We test propagate_lagrangian and propagate_lagrangian_u give the same result.
    {
        // Some ellipse
        std::array<std::array<double, 3>, 2> pos_vel = {{{1.223, 0.3123, -0.432}, {0.06345, 0.43234, -0.874634}}};
        auto res = propagate_lagrangian(pos_vel, 3.56, 1.24);
        auto res_u = propagate_lagrangian_u(pos_vel, 3.56, 1.24);

        auto &[r, v] = res.first;
        auto &[ru, vu] = res_u.first;
        REQUIRE(kep3_tests::floating_point_error_vector(r, ru) < 1e-13);
        REQUIRE(kep3_tests::floating_point_error_vector(v, vu) < 1e-13);
    }
    {
        // Some hyperbolae
        std::array<std::array<double, 3>, 2> pos_vel = {{{1.223, 0.3123, -0.432}, {-3.06345, 4.43234, -0.874634}}};
        auto res = propagate_lagrangian(pos_vel, 3.56, 1.24);
        auto res_u = propagate_lagrangian_u(pos_vel, 3.56, 1.24);

        auto &[r, v] = res.first;
        auto &[ru, vu] = res_u.first;
        REQUIRE(kep3_tests::floating_point_error_vector(r, ru) < 1e-13);
        REQUIRE(kep3_tests::floating_point_error_vector(v, vu) < 1e-13);
    }
}

TEST_CASE("vectorized") {
    std::array<std::array<double, 3>, 2> pos_vel = {{{1.223, 0.3123, -0.432}, {0.06345, 0.43234, -0.874634}}};
    std::vector<double> tofs{1,2,3,4,5,6,7,8,9};
    auto res = kep3::propagate_lagrangian_grid(pos_vel, tofs, 1.24);
    REQUIRE(res.size() == 9);
}

TEST_CASE("stumpff")
{
    // We test that around zero, where the closed forms cancel, the two leading terms of the series are returned.
    for (double const z : {0., 1e-300, 1e-16, 1e-12, 1e-8}) {
        for (double const x : {z, -z}) {
            REQUIRE(kep3_tests::floating_point_error(6. * kep3::stumpff_s(x), 1. - x / 20.) < 1e-15);
            REQUIRE(kep3_tests::floating_point_error(2. * kep3::stumpff_c(x), 1. - x / 12.) < 1e-15);
        }
    }
    // ... and that the series joins the closed forms, here accurate, where it stops being used (|x| = 1).
    for (double const x : {0.5, 0.999}) {
        double const s = std::sqrt(x);
        REQUIRE(kep3_tests::floating_point_error(kep3::stumpff_s(x), (s - std::sin(s)) / (s * x)) < 1e-14);
        REQUIRE(kep3_tests::floating_point_error(kep3::stumpff_s(-x), (std::sinh(s) - s) / (s * x)) < 1e-14);
        REQUIRE(kep3_tests::floating_point_error(kep3::stumpff_c(x), (1. - std::cos(s)) / x) < 1e-14);
        REQUIRE(kep3_tests::floating_point_error(kep3::stumpff_c(-x), (std::cosh(s) - 1.) / x) < 1e-14);
    }
}

TEST_CASE("parabolic")
{
    // We test a parabola against its analytical solution. Starting at the pericenter with R0 = 1, mu = 1 and
    // D = tan(f/2), Barker's equation reads tof = sqrt(2) (D + D^3 / 3).
    std::array<std::array<double, 3>, 2> const pos_vel0 = {{{1., 0., 0.}, {0., 1., 1.}}};
    for (double const D : {-20., -2., -0.3, 0., 1e-6, 0.3, 2., 20.}) {
        double const tof = std::sqrt(2.) * (D + D * D * D / 3.);
        double const r = 1. + D * D;
        // In the perifocal frame x = 1 - D^2, y = 2 D, vx = -sqrt(2) D / r, vy = sqrt(2) / r
        std::array<std::array<double, 3>, 2> const expected
            = {{{1. - D * D, std::sqrt(2.) * D, std::sqrt(2.) * D}, {-std::sqrt(2.) * D / r, 1. / r, 1. / r}}};
        auto res = propagate_lagrangian(pos_vel0, tof, 1.).first;
        REQUIRE(kep3_tests::floating_point_error_vector(res[0], expected[0]) < 1e-14);
        REQUIRE(kep3_tests::floating_point_error_vector(res[1], expected[1]) < 1e-14);
    }
}

TEST_CASE("near_parabolic")
{
    // We test orbits on both sides of the parabola, and of the threshold (0.1) where universal variables are used.
    // The initial velocity is scaled as to have a prescribed value for R0 / a.
    for (double const R0_over_a : {0., 1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 0.0999, 0.1001}) {
        for (double const sign : {1., -1.}) {
            double const mu = 1.3;
            std::array<std::array<double, 3>, 2> pos_vel0 = {{{1., 0.1, -0.2}, {0.3, 1., 0.9}}};
            double const R0 = std::sqrt(1.05);
            double const scale = std::sqrt((2. - sign * R0_over_a) * mu / R0 / 1.9);
            for (auto &v : pos_vel0[1]) {
                v *= scale;
            }
            for (double const tof : {1e-3, 1., -1.}) {
                // The universal variables version is a different algorithm and must return the same.
                auto res = propagate_lagrangian(pos_vel0, tof, mu).first;
                auto res_u = propagate_lagrangian_u(pos_vel0, tof, mu).first;
                REQUIRE(kep3_tests::floating_point_error_vector(res[0], res_u[0]) < 1e-13);
                REQUIRE(kep3_tests::floating_point_error_vector(res[1], res_u[1]) < 1e-13);
            }
            for (double const tof : {10., -100.}) {
                // On longer arcs we go forth and back.
                auto res = propagate_lagrangian(pos_vel0, tof, mu).first;
                auto back = propagate_lagrangian(res, -tof, mu).first;
                REQUIRE(kep3_tests::floating_point_error_vector(back[0], pos_vel0[0]) < 1e-12);
                REQUIRE(kep3_tests::floating_point_error_vector(back[1], pos_vel0[1]) < 1e-12);
            }
        }
    }
}
