#pragma once
// Serial test shim. Deliberately limited to the types used in this kernel.
#include <array>
#include <cstddef>
namespace amrex {
    using Real = double;
    template<class T, std::size_t N> using GpuArray = std::array<T, N>;
}
