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

// Around zero the closed forms below cancel, down to returning 0 instead of the limits 1/6 and 1/2.
// There we sum the power series sum_k (-x)^k / (2k + n)! in Horner form, with n = 3 for S and n = 2 for C.
// Nine terms reach double precision for |x| < 1.
inline double stumpff_series(const double x, const int n)
{
    double retval = 1.;
    for (int k = 9; k > 0; --k) {
        retval = 1. - x * retval / ((2 * k + n - 1) * (2 * k + n));
    }
    return retval;
}

inline double stumpff_s(const double x)
{
    if (std::abs(x) < 1.) {
        return stumpff_series(x, 3) / 6.;
    } else if (x > 0) {
        return (std::sqrt(x) - std::sin(std::sqrt(x))) / std::pow(std::sqrt(x), 3);
    } else {
        return (std::sinh(std::sqrt(-x)) - std::sqrt(-x)) / std::pow(-x, 3. / 2);
    }
}

inline double stumpff_c(const double x)
{
    if (std::abs(x) < 1.) {
        return stumpff_series(x, 2) / 2.;
    } else if (x > 0) {
        return (1 - std::cos(std::sqrt(x))) / x;
    } else {
        return (std::cosh(std::sqrt(-x)) - 1) / (-x);
    }
}
} // namespace kep3

#endif // kep3_SPECIAL_FUNCTIONS_H