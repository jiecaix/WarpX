/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */

// CPU bindings for analytic tests of the same kernels as the particle push.
#include "Diagnostics/TimeDomainRadiation_K.H"

namespace td = warpx::diagnostics::time_domain_radiation;

namespace
{
    TimeDomainRadiationDeviceData make_screen (
        double* field, int nt, double lo, double hi, int nth, int nph)
    {
        TimeDomainRadiationDeviceData data{};
        data.field = field;
        data.n_time = nt;
        data.n_theta = nth;
        data.n_phi = nph;
        data.time_min = lo;
        data.time_max = hi;
        data.dt_screen = (hi - lo) / (nt - 1);
        return data;
    }
}

extern "C" void segment (
    double* field, int nt, double lo, double hi, double a, double b, double amplitude)
{
    auto const data = make_screen(field, nt, lo, hi, 1, 1);
    td::deposit_segment(data, b, a, {amplitude, -amplitude, 2*amplitude}, 0, 0);
}

extern "C" void track (
    double* field, int nt, double lo, double hi, double radius, int far_field,
    double const* st, double const* ct, int nth, double const* sp, double const* cp, int nph,
    double const* state, int rows, double q, int leapfrog)
{
    auto data = make_screen(field, nt, lo, hi, nth, nph);
    data.radius = radius;
    data.far_field_approx = (far_field != 0);
    data.sin_theta = st;
    data.cos_theta = ct;
    data.sin_phi = sp;
    data.cos_phi = cp;
    // Each row contains source time [s], position [m] and normalized momentum.
    for (int i = 1; i < rows; ++i) {
        auto const* b = state + 7*i;
        auto const* a = b - 7;
        if (leapfrog != 0) {
            td::accumulate_particle(data, b[1], b[2], b[3], a[1], a[2], a[3],
                                    b[4], b[5], b[6], a[4], a[5], a[6], b[0], b[0] - a[0], q);
        } else {
            td::accumulate_segment(data, {a[1], a[2], a[3]}, {b[1], b[2], b[3]},
                                   td::particle_beta(a[4], a[5], a[6]),
                                   td::particle_beta(b[4], b[5], b[6]), b[0], b[0] - a[0], q);
        }
    }
}
