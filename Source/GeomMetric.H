#ifndef GEOMMETRIC_H
#define GEOMMETRIC_H

#include <AMReX_Array4.H>
#include <AMReX_IntVect.H>
#include <AMReX_REAL.H>

// A cell volume or a face area, as the kernels read it.
//
// On a Cartesian grid both are the same constant in every cell of a level,
// so nothing is stored: the accessor returns the constant. In r-z and
// spherical coordinates they vary with radius and the accessor reads the
// array that amrex::Geometry filled. Kernels index either form the same way.
struct GeomMetric
{
  amrex::Array4<const amrex::Real> arr;
  amrex::Real val{0.0};

  GeomMetric() = default;

  explicit GeomMetric(const amrex::Real a_val) : val(a_val) {}

  explicit GeomMetric(const amrex::Array4<const amrex::Real>& a_arr)
    : arr(a_arr)
  {
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
  operator()(const int i, const int j, const int k) const noexcept
  {
    return arr ? arr(i, j, k) : val;
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
  operator()(const amrex::IntVect& iv) const noexcept
  {
    return arr ? arr(iv) : val;
  }
};

#endif
