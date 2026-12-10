#ifndef DIFFUSION_H
#define DIFFUSION_H

#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

#include <AMReX_FArrayBox.H>

#include "PeleC.H"
#include "PeleCUtilities.H"
#include "GradUtil.H"
#include "Diffterm.H"
#include "MOL.H"
#include "EB.H"
#include "AMReX_EB_Redistribution.H"

// This header file contains functions and declarations for the diffusion
// portion of PeleC GPU. As per the convention of AMReX, inlined functions are
// defined here. Where as non-inline functions are declared here.

#endif
