// Standalone CPU bindings to the in-tree header. No reimplementation of
// deposit_segment or accumulate_particle. Compile once for each snapshot.
#include "TimeDomainRadiation_K.H"

namespace td = warpx::diagnostics::time_domain_radiation;

extern "C" void segment(double* field, int nt, double lo, double hi,
                        double a, double b, double amplitude)
{
    TimeDomainRadiationDeviceData d{};
    d.field = field;
    d.n_time = nt;
    d.n_theta = d.n_phi = 1;
    d.time_min = lo;
    d.time_max = hi;
    d.dt_screen = (hi-lo)/(nt-1);
    td::deposit_segment(d, b, a, {amplitude,-amplitude,2*amplitude}, 0, 0);
}

extern "C" void track(double* field, int nt, double lo, double hi,
                      double radius, int far_field,
                      const double* st, const double* ct, int nth,
                      const double* sp, const double* cp, int nph,
                      const double* state, int rows, double q, int leapfrog)
{
    TimeDomainRadiationDeviceData d{};
    d.field = field;
    d.n_time = nt;
    d.n_theta = nth;
    d.n_phi = nph;
    d.time_min = lo;
    d.time_max = hi;
    d.dt_screen = (hi-lo)/(nt-1);
    d.radius = radius;
    d.far_field_approx = (far_field != 0);
    d.sin_theta = st;
    d.cos_theta = ct;
    d.sin_phi = sp;
    d.cos_phi = cp;
#ifndef BENCH_LEAPFROG
    (void)leapfrog;
#endif
    // Rows: source time [s], position [m], normalized momenta gamma*beta.
    for (int i=1; i<rows; ++i) {
        auto const* b = state + 7*i;
        auto const* a = b - 7;
        td::accumulate_particle(d, b[1],b[2],b[3], a[1],a[2],a[3],
                                b[4],b[5],b[6], a[4],a[5],a[6],
                                b[0], b[0]-a[0], q
#ifdef BENCH_LEAPFROG
                                , leapfrog != 0
#endif
                                );
    }
}
