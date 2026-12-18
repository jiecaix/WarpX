/* Copyright 2026 The WarpX Community
 *
 * This file is part of WarpX.
 *
 * License: BSD-3-Clause-LBNL
 */
#ifndef WARPX_DIAGNOSTICS_TIMEDOMAINRADIATION_K_H_
#define WARPX_DIAGNOSTICS_TIMEDOMAINRADIATION_K_H_

#include "Utils/WarpXConst.H"

#include <AMReX_Array.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

struct TimeDomainRadiationDeviceData
{
    amrex::Real* field = nullptr;
    amrex::Real const* sin_theta = nullptr;
    amrex::Real const* cos_theta = nullptr;
    amrex::Real const* sin_phi = nullptr;
    amrex::Real const* cos_phi = nullptr;
    int n_time = 0;
    int n_theta = 0;
    int n_phi = 0;
    int n_components = 3;
    amrex::Real time_min = amrex::Real(0);
    amrex::Real time_max = amrex::Real(0);
    amrex::Real dt_screen = amrex::Real(1);
    amrex::Real radius = amrex::Real(1);
    bool far_field_approx = true;
};

namespace warpx::diagnostics::time_domain_radiation
{
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int component_offset (
        TimeDomainRadiationDeviceData const& data,
        int const component,
        int const it,
        int const ith,
        int const iph) noexcept
    {
        return ((component * data.n_time + it) * data.n_theta + ith) * data.n_phi + iph;
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void deposit_segment (
        TimeDomainRadiationDeviceData const& data,
        amrex::Real time_ret,
        amrex::Real time_ret_prev,
        amrex::GpuArray<amrex::Real, 3> const& far_field,
        int const ith,
        int const iph) noexcept
    {
        if (time_ret < time_ret_prev) {
            amrex::Real tmp = time_ret;
            time_ret = time_ret_prev;
            time_ret_prev = tmp;
        }

        // n_time is the number of edges. The last output row is a
        // sentinel, never a bin. Intersect before converting to an index.
        if (!(time_ret > time_ret_prev) || time_ret <= data.time_min ||
            time_ret_prev >= data.time_max) { return; }
        amrex::Real const lo = time_ret_prev < data.time_min ? data.time_min : time_ret_prev;
        amrex::Real const hi = time_ret > data.time_max ? data.time_max : time_ret;
        if (!(hi > lo)) { return; }

        int first = static_cast<int>((lo - data.time_min) / data.dt_screen);
        if (first >= data.n_time - 1) { first = data.n_time - 2; }
        // The quotient can round up at an internal edge.
        if (first > 0 && data.time_min + first * data.dt_screen > lo) { --first; }
        amrex::Real left = lo;
        for (int j = first; j < data.n_time - 1; ++j) {
            amrex::Real const edge = j == data.n_time - 2
                ? data.time_max : data.time_min + (j + 1) * data.dt_screen;
            amrex::Real const right = edge < hi ? edge : hi;
            if (right > left) {
                for (int c = 0; c < data.n_components; ++c) {
                    // Tiles share a screen on both OpenMP hosts and GPU devices.
                    amrex::HostDevice::Atomic::Add(
                        data.field + component_offset(data, c, j, ith, iph),
                        (right - left) * far_field[c]);
                }
                left = right;
            }
            if (edge >= hi) { break; }
        }
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::GpuArray<amrex::Real, 3> particle_beta (
        amrex::Real const ux, amrex::Real const uy, amrex::Real const uz) noexcept
    {
        auto const gamma = std::sqrt(amrex::Real(1) + ux*ux + uy*uy + uz*uz);
        return {ux / gamma, uy / gamma, uz / gamma};
    }

    // Positions and velocities here refer to the same two source times.
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void accumulate_segment (
        TimeDomainRadiationDeviceData const& data,
        amrex::GpuArray<amrex::Real, 3> const& xl,
        amrex::GpuArray<amrex::Real, 3> const& xr,
        amrex::GpuArray<amrex::Real, 3> const& beta_prev,
        amrex::GpuArray<amrex::Real, 3> const& beta,
        amrex::Real const tr, amrex::Real const dt, amrex::Real const charge) noexcept
    {
        using Real = amrex::Real;
        if (!(dt > Real(0))) { return; }
        Real const tl = tr - dt;
        Real const half = Real(0.5);
        amrex::GpuArray<Real, 3> beta_mid{};
        amrex::GpuArray<Real, 3> beta_dot{};
        for (int j = 0; j < 3; ++j) {
            beta_mid[j] = half * (beta_prev[j] + beta[j]);
            beta_dot[j] = (beta[j] - beta_prev[j]) / dt;
        }

        for (int ith = 0; ith < data.n_theta; ++ith) {
            amrex::Real const sin_theta = data.sin_theta[ith];
            amrex::Real const cos_theta = data.cos_theta[ith];
            for (int iph = 0; iph < data.n_phi; ++iph) {
                amrex::GpuArray<amrex::Real, 3> n{
                    sin_theta * data.cos_phi[iph],
                    sin_theta * data.sin_phi[iph],
                    cos_theta};
                amrex::Real radius = data.radius;
                Real const dr = n[0]*xr[0] + n[1]*xr[1] + n[2]*xr[2];
                Real const dl = n[0]*xl[0] + n[1]*xl[1] + n[2]*xl[2];
                Real time_ret = tr - dr / PhysConst::c;
                Real time_ret_prev = tl - dl / PhysConst::c;

                if (!data.far_field_approx) {
                    // Exact endpoint path differences, radiation term only.
                    // Rationalize |R*n-x|-R to avoid subtracting large radii.
                    Real rr2 = Real(0), rl2 = Real(0), rm2 = Real(0);
                    Real xr2 = Real(0), xl2 = Real(0);
                    for (int j = 0; j < 3; ++j) {
                        Real const rr = data.radius*n[j] - xr[j];
                        Real const rl = data.radius*n[j] - xl[j];
                        n[j] = half * (rr + rl);
                        rr2 += rr*rr;
                        rl2 += rl*rl;
                        rm2 += n[j]*n[j];
                        xr2 += xr[j]*xr[j];
                        xl2 += xl[j]*xl[j];
                    }
                    if (!(rm2 > Real(0) && rr2 > Real(0) && rl2 > Real(0))) { continue; }
                    radius = std::sqrt(rm2);
                    for (int j = 0; j < 3; ++j) { n[j] /= radius; }
                    time_ret = tr + (xr2 - Real(2)*data.radius*dr)
                        / ((std::sqrt(rr2) + data.radius) * PhysConst::c);
                    time_ret_prev = tl + (xl2 - Real(2)*data.radius*dl)
                        / ((std::sqrt(rl2) + data.radius) * PhysConst::c);
                }
                if (!(time_ret > time_ret_prev)) { continue; }

                amrex::Real const one_minus_n_dot_beta =
                    amrex::Real(1) -
                    (n[0]*beta_mid[0] + n[1]*beta_mid[1] + n[2]*beta_mid[2]);
                amrex::Real const denom =
                    one_minus_n_dot_beta * one_minus_n_dot_beta * one_minus_n_dot_beta
                    * radius;
                if (!(denom > amrex::Real(0))) {
                    continue;
                }

                amrex::GpuArray<amrex::Real, 3> const a{
                    n[0] - beta_mid[0],
                    n[1] - beta_mid[1],
                    n[2] - beta_mid[2]};
                amrex::GpuArray<amrex::Real, 3> const b{
                    a[1]*beta_dot[2] - a[2]*beta_dot[1],
                    a[2]*beta_dot[0] - a[0]*beta_dot[2],
                    a[0]*beta_dot[1] - a[1]*beta_dot[0]};
                amrex::Real const si_prefactor =
                    amrex::Real(1) /
                    (amrex::Real(4) * MathConst::pi * PhysConst::epsilon_0 * PhysConst::c);
                amrex::GpuArray<amrex::Real, 3> const far_field{
                    si_prefactor * charge * (n[1]*b[2] - n[2]*b[1]) / denom,
                    si_prefactor * charge * (n[2]*b[0] - n[0]*b[2]) / denom,
                    si_prefactor * charge * (n[0]*b[1] - n[1]*b[0]) / denom};

                deposit_segment(data, time_ret, time_ret_prev, far_field, ith, iph);
            }
        }
    }

    // The explicit push stores positions at n and n+1, and momenta at n-1/2
    // and n+1/2. Reconstruct the two positions at the momentum times.
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void accumulate_particle (
        TimeDomainRadiationDeviceData const& data,
        amrex::Real const x,
        amrex::Real const y,
        amrex::Real const z,
        amrex::Real const x_prev,
        amrex::Real const y_prev,
        amrex::Real const z_prev,
        amrex::Real const ux,
        amrex::Real const uy,
        amrex::Real const uz,
        amrex::Real const ux_prev,
        amrex::Real const uy_prev,
        amrex::Real const uz_prev,
        amrex::Real const time,
        amrex::Real const dt,
        amrex::Real const charge) noexcept
    {
        using Real = amrex::Real;
        auto const beta_prev = particle_beta(ux_prev, uy_prev, uz_prev);
        auto const beta = particle_beta(ux, uy, uz);
        amrex::GpuArray<Real, 3> xl{x_prev, y_prev, z_prev};
        amrex::GpuArray<Real, 3> xr{x, y, z};
        Real const half = Real(0.5);
        for (int j = 0; j < 3; ++j) {
            xr[j] = xl[j] + half * (xr[j] - xl[j]);
            xl[j] -= half * dt * PhysConst::c * beta_prev[j];
        }
        accumulate_segment(data, xl, xr, beta_prev, beta, time - half * dt, dt, charge);
    }
}

#endif
