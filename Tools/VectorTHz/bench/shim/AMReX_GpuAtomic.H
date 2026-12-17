#pragma once
// CPU adapter for the shared screen. The historical comparison is serial.
namespace amrex::HostDevice::Atomic {
    inline void Add (double* address, double value) noexcept
    {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        *address += value;
    }
}
namespace amrex::Gpu::Atomic {
    inline void AddNoRet (double* address, double value) noexcept
    {
        *address += value;
    }
}
