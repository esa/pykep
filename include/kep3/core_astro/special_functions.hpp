// Copyright (c) 2023-2026 Dario Izzo (dario.izzo@gmail.com)
//                          Advanced Concepts Team, European Space Agency (ESA)
//
// This file is part of the kep3 library.
//
// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#ifndef kep3_SPECIAL_FUNCTIONS_H
#define kep3_SPECIAL_FUNCTIONS_H

#include <cmath>

namespace kep3
{

// The Stumpff function of order n, c_n(x) = sum_k (-x)^k / (n + 2k)!, normalized as n! c_n(x) so that it is 1 in
// x = 0. The power series is summed in Horner form: nine terms reach double precision for |x| < 1.
inline double stumpff_series(const double x, const unsigned n)
{
    double retval = 1.;
    for (auto k = 9u; k > 0u; --k) {
        retval = 1. - x * retval / ((n + 2. * k - 1.) * (n + 2. * k));
    }
    return retval;
}

// S = c_3 and C = c_2. Their closed forms cancel catastrophically around x = 0, where we use the series instead.
inline double stumpff_s(const double x)
{
    if (std::abs(x) < 1.) {
        return stumpff_series(x, 3u) / 6.;
    } else if (x > 0) {
        return (std::sqrt(x) - std::sin(std::sqrt(x))) / std::pow(std::sqrt(x), 3);
    } else {
        return (std::sinh(std::sqrt(-x)) - std::sqrt(-x)) / std::pow(-x, 3. / 2);
    }
}

inline double stumpff_c(const double x)
{
    if (std::abs(x) < 1.) {
        return stumpff_series(x, 2u) / 2.;
    } else if (x > 0) {
        return (1 - std::cos(std::sqrt(x))) / x;
    } else {
        return (std::cosh(std::sqrt(-x)) - 1) / (-x);
    }
}
} // namespace kep3

#endif // kep3_SPECIAL_FUNCTIONS_H