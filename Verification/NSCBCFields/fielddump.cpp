// ============================================================================
//  fielddump -- flatten one variable of a single-level AMReX plotfile onto a
//  regular array, for the NSCBC multi-dimensional metrics.  Builds at whatever
//  AMREX_SPACEDIM the AMReX it links against was configured with.
//
//  (Named fielddump rather than pltdump: the repository .gitignore carries a
//  `plt*` rule for plotfiles, which silently swallows any source file whose
//  name begins with "plt".)
//
//  The 2-D boundary tests need the whole field, not a line-out, because the
//  quantity of interest is the SHAPE of the wavefront.  fextract gives 1-D
//  slices only, so this exists.
//
//    fielddump <plotfile> <varname> <outfile>
//
//  Writes an ASCII header followed by the values, deliberately trivial to
//  parse:
//
//    1-D:  # nx xlo dx time                      then nx values
//    2-D:  # nx ny xlo ylo dx dy time            then nx*ny  values, j slowest
//    3-D:  # nx ny nz xlo ylo zlo dx dy dz time  then nx*ny*nz values, k
//    slowest
//
//  Under MPI the field is gathered onto the I/O rank, which alone writes.
//
//  The 2-D header is byte-for-byte what it always was, so every existing
//  reader keeps working; a reader that wants to handle both can branch on the
//  number of tokens on the header line.
// ============================================================================

#include <AMReX.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_MultiFab.H>

#include <cstdio>
#include <limits>
#include <string>
#include <vector>

int
main(int argc, char* argv[])
{
  amrex::Initialize(argc, argv, false);
  int rc = 0;
  {
    if (argc < 4) {
      amrex::Print() << "usage: fielddump <plotfile> <varname> <outfile>\n";
      amrex::Finalize();
      return 1;
    }
    const std::string pf(argv[1]);
    const std::string var(argv[2]);
    const std::string out(argv[3]);

    amrex::PlotFileData plotfile(pf);
    const int lev = 0; // these tests are single level by construction
    const amrex::Box dom = plotfile.probDomain(lev);
    const auto plo = plotfile.probLo();
    const auto dx = plotfile.cellSize(lev);

    bool found = false;
    for (const auto& n : plotfile.varNames()) {
      found = found || (n == var);
    }
    if (!found) {
      amrex::Print() << "fielddump: variable '" << var << "' not in " << pf
                     << "\n  available:";
      for (const auto& n : plotfile.varNames()) {
        amrex::Print() << " " << n;
      }
      amrex::Print() << "\n";
      amrex::Finalize();
      return 1;
    }

    const amrex::MultiFab mf = plotfile.get(lev, var);

    // Gather the whole level onto one box owned by the I/O rank: each rank
    // holds only its own boxes, and every rank writing the same file from
    // its share gives a mostly-NaN or torn file.
    const int ioproc = amrex::ParallelDescriptor::IOProcessorNumber();
    const amrex::BoxArray ba_one(dom);
    const amrex::DistributionMapping dm_one(amrex::Vector<int>{ioproc});
    // Host-accessible (pinned) memory: it is read on the host below, and in
    // a GPU AMReX build the default arena is device memory.
    amrex::MultiFab one(
      ba_one, dm_one, 1, 0,
      amrex::MFInfo().SetArena(amrex::The_Pinned_Arena()));
    one.setVal(std::numeric_limits<double>::quiet_NaN());
    one.ParallelCopy(mf, 0, 0, 1);
    amrex::Gpu::streamSynchronize();

    if (amrex::ParallelDescriptor::IOProcessor()) {
      const int nx = dom.length(0);
      const int ny = (AMREX_SPACEDIM > 1) ? dom.length(1) : 1;
      const int nz = (AMREX_SPACEDIM > 2) ? dom.length(2) : 1;
      const auto& arr = one.const_array(0);
      const amrex::IntVect d0 = dom.smallEnd();

      FILE* f = std::fopen(out.c_str(), "w");
      if (f == nullptr) {
        amrex::Print() << "fielddump: cannot open '" << out
                       << "' for writing\n";
        rc = 1;
      } else {
#if AMREX_SPACEDIM == 3
        std::fprintf(
          f,
          "# nx ny nz xlo ylo zlo dx dy dz time\n"
          "%d %d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
          nx, ny, nz, plo[0], plo[1], plo[2], dx[0], dx[1], dx[2],
          plotfile.time());
#elif AMREX_SPACEDIM == 2
        std::fprintf(
          f,
          "# nx ny xlo ylo dx dy time\n%d %d %.17g %.17g %.17g %.17g %.17g\n",
          nx, ny, plo[0], plo[1], dx[0], dx[1], plotfile.time());
#else
        std::fprintf(
          f, "# nx xlo dx time\n%d %.17g %.17g %.17g\n", nx, plo[0], dx[0],
          plotfile.time());
#endif
        // Last dimension slowest.
        for (int k = 0; k < nz; ++k) {
          for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
              amrex::IntVect iv(AMREX_D_DECL(i, j, k));
              iv += d0;
              std::fprintf(f, "%.17e ", arr(iv));
            }
            std::fprintf(f, "\n");
          }
        }
        std::fclose(f);
        amrex::Print() << "fielddump: wrote " << nx << " x " << ny << " x "
                       << nz << " '" << var << "' at t = " << plotfile.time()
                       << " to " << out << "\n";
      }
    }
    amrex::ParallelDescriptor::Bcast(&rc, 1, ioproc);
  }
  amrex::Finalize();
  return rc;
}
