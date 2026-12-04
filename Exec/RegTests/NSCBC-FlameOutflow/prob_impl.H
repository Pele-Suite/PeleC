#ifndef PROB_IMPL_H
#define PROB_IMPL_H
// Problem implementation, shared with the mechanism-variant case
// NSCBC-FlameOutflow-DRM: each case's prob.cpp includes this header
// exactly once, so it may define the probinit machinery.
#include "prob.H"
#include <algorithm>
#include <string>

std::string
read_pmf_file(std::ifstream& in)
{
  return static_cast<std::stringstream const&>(
           std::stringstream() << in.rdbuf())
    .str();
}

bool
checkQuotes(const std::string& str)
{
  int count = 0;
  for (char c : str) {
    if (c == '"') {
      count++;
    }
  }
  return (count % 2) == 0;
}

void
read_pmf(const std::string& myfile)
{
  std::string firstline;
  std::string secondline;
  std::string remaininglines;
  unsigned int pos1;
  unsigned int pos2;
  int variable_count;
  int line_count;

  std::ifstream infile(myfile);
  if (!infile.good()) {
    // Without this, a missing file hands the quote parser an empty first
    // line, and `pos1 < firstline.length() - 1` underflows to SIZE_MAX: the
    // run hangs forever inside amrex_probinit with no message.  (The
    // original in Exec/RegTests/PMF has the same trap.)
    amrex::Abort("read_pmf: cannot open prob.pmf_datafile = " + myfile);
  }
  const std::string memfile = read_pmf_file(infile);
  infile.close();
  std::istringstream iss(memfile);

  std::getline(iss, firstline);
  if (!checkQuotes(firstline)) {
    amrex::Abort("PMF file variable quotes unbalanced");
  }
  std::getline(iss, secondline);
  // One variable per pair of quotes.  (Scanning pair by pair, as the
  // original reader did, restarts from the beginning of the line when text
  // such as a trailing "\r" follows the last quote, and never terminates on
  // an empty line.)
  variable_count =
    static_cast<int>(std::count(firstline.begin(), firstline.end(), '"') / 2);
  // The header is X, T, u, rho and the species; pmf() writes the
  // pmf_M = variable_count - 1 values after X into a fixed-size array
  // (NUM_SPECIES + 4 slots), so a file for another mechanism would overrun it.
  if (variable_count != NUM_SPECIES + 4) {
    amrex::Abort(
      "read_pmf: " + myfile + " has " + std::to_string(variable_count) +
      " variables, expected NUM_SPECIES + 4 = " +
      std::to_string(NUM_SPECIES + 4) +
      " (is it for this build's chemistry mechanism?)");
  }

  pos1 = 0;
  for (int i = 0; i < variable_count; i++) {
    pos1 = firstline.find('"', pos1);
    pos2 = firstline.find('"', pos1 + 1);
    pos1 = pos2 + 1;
  }

  amrex::Print() << variable_count << " variables found in PMF file"
                 << std::endl;
  // for (int i = 0; i < variable_count; i++)
  //  amrex::Print() << "Variable found: " << pmf_names[i] <<
  //  std::endl;

  line_count = 0;
  while (std::getline(iss, remaininglines)) {
    line_count++;
  }
  amrex::Print() << line_count << " data lines found in PMF file" << std::endl;

  PeleC::h_prob_parm_device->pmf_N = line_count;
  PeleC::h_prob_parm_device->pmf_M = variable_count - 1;
  PeleC::prob_parm_host->h_pmf_X.resize(PeleC::h_prob_parm_device->pmf_N);
  PeleC::prob_parm_host->pmf_X.resize(PeleC::h_prob_parm_device->pmf_N);
  PeleC::prob_parm_host->h_pmf_Y.resize(
    static_cast<long>(PeleC::h_prob_parm_device->pmf_N) *
    PeleC::h_prob_parm_device->pmf_M);
  PeleC::prob_parm_host->pmf_Y.resize(
    static_cast<long>(PeleC::h_prob_parm_device->pmf_N) *
    PeleC::h_prob_parm_device->pmf_M);

  iss.clear();
  iss.seekg(0, std::ios::beg);
  std::getline(iss, firstline);
  std::getline(iss, secondline);
  for (int i = 0; i < PeleC::h_prob_parm_device->pmf_N; i++) {
    std::getline(iss, remaininglines);
    std::istringstream sinput(remaininglines);
    sinput >> PeleC::prob_parm_host->h_pmf_X[i];
    for (int j = 0; j < PeleC::h_prob_parm_device->pmf_M; j++) {
      sinput >> PeleC::prob_parm_host
                  ->h_pmf_Y[j * PeleC::h_prob_parm_device->pmf_N + i];
    }
  }

  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, PeleC::prob_parm_host->h_pmf_X.begin(),
    PeleC::prob_parm_host->h_pmf_X.end(), PeleC::prob_parm_host->pmf_X.begin());
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, PeleC::prob_parm_host->h_pmf_Y.begin(),
    PeleC::prob_parm_host->h_pmf_Y.end(), PeleC::prob_parm_host->pmf_Y.begin());
  PeleC::h_prob_parm_device->d_pmf_X = PeleC::prob_parm_host->pmf_X.data();
  PeleC::h_prob_parm_device->d_pmf_Y = PeleC::prob_parm_host->pmf_Y.data();
}

void
pc_prob_close()
{
}

extern "C" {
void
amrex_probinit(
  const int* /*init*/,
  const int* /*name*/,
  const int* /*namelen*/,
  const amrex::Real* problo,
  const amrex::Real* probhi)
{
  std::string pmf_datafile;

  amrex::ParmParse pp("prob");
  pp.query("pamb", PeleC::h_prob_parm_device->pamb);
  pp.query("nscbc_inflow", PeleC::h_prob_parm_device->nscbc_inflow);
  pp.query("u_ratio", PeleC::h_prob_parm_device->u_ratio);
  pp.query("sheet_x", PeleC::h_prob_parm_device->sheet_x);
  pp.query("wrinkle_amp", PeleC::h_prob_parm_device->wrinkle_amp);
  pp.query("wrinkle_k", PeleC::h_prob_parm_device->wrinkle_k);
  pp.query("pmf_flame_loc", PeleC::h_prob_parm_device->pmf_flame_loc);
  pp.query("pmf_datafile", pmf_datafile);

  read_pmf(pmf_datafile);

  // The laminar flame speed is the inlet velocity of the 1-D profile, which is
  // by construction the speed at which that flame consumes fresh gas.
  auto* pp_d = PeleC::h_prob_parm_device;
  // Column 1 of the profile is velocity; point 0 is the fresh inlet.
  pp_d->s_L = PeleC::prob_parm_host->h_pmf_Y[1 * pp_d->pmf_N + 0];
  pp_d->u_in = pp_d->u_ratio * pp_d->s_L;
  // L is the domain extent (the sheet position and the wrinkle wavenumber
  // are fractions of it), not an input.
  for (int i = 0; i < AMREX_SPACEDIM; i++) {
    pp_d->L[i] = probhi[i] - problo[i];
  }
  pp_d->sheet_x0 = problo[0] + pp_d->sheet_x * pp_d->L[0];
  pp_d->ylo = problo[1];

  amrex::Print() << "\n  NSCBC-FlameOutflow: S_L = " << pp_d->s_L
                 << " cm/s,  U = " << pp_d->u_in << " cm/s (" << pp_d->u_ratio
                 << " S_L)\n";

  const amrex::Real kk = 2.0 * constants::PI() * pp_d->wrinkle_k / pp_d->L[1];
  const amrex::Real slope = pp_d->wrinkle_amp * kk;
  const amrex::Real xmin = pp_d->sheet_x0 - pp_d->wrinkle_amp;
  const amrex::Real xmax = pp_d->sheet_x0 + pp_d->wrinkle_amp;
  const amrex::Real xout = probhi[0];
  amrex::Print() << "     wrinkled sheet at x_f = " << pp_d->sheet_x0 << " + "
                 << pp_d->wrinkle_amp << " cos(2 pi " << pp_d->wrinkle_k
                 << " y / " << pp_d->L[1] << "),  x_f in [" << xmin << ", "
                 << xmax << "]\n"
                 << "     max tilt of the flame normal off the boundary "
                    "normal = "
                 << std::atan(slope) * 180.0 / constants::PI() << " deg\n";
  if ((xmin < xout) && (xmax > xout)) {
    // Fraction of the transverse extent for which the boundary is burnt,
    // i.e. x_f(y) < x_out:  cos(k y) < (x_out - x0)/A.
    const amrex::Real c0 = (xout - pp_d->sheet_x0) / pp_d->wrinkle_amp;
    // (cos(theta) < c0 over 2*pi - 2*acos(c0) of each period).
    const amrex::Real frac = 1.0 - std::acos(c0) / constants::PI();
    amrex::Print() << "     STRADDLES the outflow: " << 100.0 * frac
                   << "% of the boundary is burnt, " << 100.0 * (1.0 - frac)
                   << "% fresh, with the reaction zone crossing at 2 points\n";
  } else if ((xmax <= xout) && (pp_d->u_in > pp_d->s_L)) {
    // Upstream and drifting toward the outflow (nscbc-flameexit.inp starts
    // here on purpose): the front arrives later, which is not a problem.
    amrex::Print() << "     upstream of the outflow: the leading edge "
                      "reaches x = "
                   << xout << " after ~"
                   << (xout - xmax) / (pp_d->u_in - pp_d->s_L) << " s\n";
  } else if (amrex::ParallelDescriptor::IOProcessor()) {
    // amrex::Warning prints on ALL ranks (Print::AllProcs to the error
    // stream), so gate it here -- probinit runs everywhere.
    amrex::Warning(
      "NSCBC-FlameOutflow: the sheet does not straddle the outflow at x = " +
      std::to_string(xout) +
      " and will not reach it; the reaction zone is not in the boundary "
      "cells and beta_s has nothing to correct");
  }
  amrex::Print() << "     drift speed U - S_L = " << pp_d->u_in - pp_d->s_L
                 << " cm/s (unanchored: the sheet leaves on its own)\n\n";
}
}

void
PeleC::problem_post_timestep()
{
}

void
PeleC::problem_post_init()
{
}

void
PeleC::problem_post_restart()
{
}
#endif
