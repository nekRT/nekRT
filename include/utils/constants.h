// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_UTILS_CONSTANTS_H_
#define NEKRT_UTILS_CONSTANTS_H_

#include <cmath>

namespace nekrt {
/// \f$4\pi\f$
inline constexpr double kFourPi = 4.0 * M_PI;

/// \f$1/4\pi\f$
inline constexpr double kOneOnFourPi = 1.0 / kFourPi;
}  // namespace nekrt

#endif  // NEKRT_UTILS_CONSTANTS_H_
