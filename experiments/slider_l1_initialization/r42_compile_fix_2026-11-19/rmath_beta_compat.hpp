#ifndef SUSIE_SLIDER_RMATH_BETA_COMPAT_HPP
#define SUSIE_SLIDER_RMATH_BETA_COMPAT_HPP

// R 4.2 maps beta to Rf_beta in Rmath.h. Load its declarations, then
// remove only that macro before Armadillo includes C++17 math headers.
// R's beta function remains available under the explicit name Rf_beta.
#include <cpp11.hpp>
#include <Rmath.h>
#ifdef beta
#undef beta
#endif
#include <cpp11armadillo.hpp>

#endif
