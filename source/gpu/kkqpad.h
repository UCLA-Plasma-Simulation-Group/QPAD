/* Shared definitions for the Kokkos (GPU) kernels of QPAD              */
/*                                                                      */
/* Design, following the PIC skeleton codes (gpupbpic2 / kkpbpic2):     */
/*  - one MPI rank per GPU, and one rank per pipeline stage, so a rank  */
/*    owns the whole r grid and no transverse communication is needed   */
/*  - plasma particles are binned into tiles in r.  A team deposits     */
/*    into team scratch (GPU shared memory) and then adds its tile to   */
/*    the global array                                                  */
/*  - device data stay on the device.  Only pipeline messages and       */
/*    diagnostics go through (pinned) host memory                       */
/*                                                                      */
/* Array layout.  All arrays are C ordered (last index fastest):        */
/*   F1(i,mm,c)    one xi slice                                         */
/*   F2(k,i,mm,c)  all xi slices of this stage                          */
/* i = 0..nr+1 is the same radial index as in the Fortran arrays        */
/* (i = 1 is the axis, 0 and nr+1 are guard cells).                     */
/* mm = 0 is Re(m=0), mm = 2m-1 is Re(m), mm = 2m is Im(m).             */

#ifndef KKQPAD_H
#define KKQPAD_H

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <Kokkos_Core.hpp>

/* fields, solvers and beam particles are always double precision */
typedef double qreal;
/* plasma particles: double, or single with -DQPAD_GPU_SINGLE     */
#ifdef QPAD_GPU_SINGLE
typedef float preal;
#else
typedef double preal;
#endif

typedef Kokkos::DefaultExecutionSpace Exec;
typedef Exec::memory_space Mem;
#ifdef KOKKOS_HAS_SHARED_HOST_PINNED_SPACE
typedef Kokkos::SharedHostPinnedSpace PinMem;
#else
typedef Kokkos::HostSpace PinMem;
#endif
typedef Kokkos::LayoutRight LR;
typedef Kokkos::LayoutLeft LL;
typedef Kokkos::RangePolicy<Exec> Range;
typedef Kokkos::TeamPolicy<Exec> Policy;
typedef Policy::member_type Team;

typedef Kokkos::View<qreal ***, LR, Mem> F1;
typedef Kokkos::View<qreal ****, LR, Mem> F2;
typedef Kokkos::View<qreal **, LR, Mem> A2;
typedef Kokkos::View<qreal *, LR, Mem> A1;
typedef Kokkos::View<preal **, LL, Mem> Part;   /* (particle,column) */
typedef Kokkos::View<qreal **, LL, Mem> DPart;
typedef Kokkos::View<int *, LR, Mem> I1;

/* true if the kernels run on the host (OpenMP or Serial backend) */
constexpr bool on_host = std::is_same<Mem, Kokkos::HostSpace>::value;
/* threads per team in the deposit on the host.  Compile with           */
/* -DQPAD_TEST_TEAM=2 to test the multi-threaded path without a GPU     */
#ifdef QPAD_TEST_TEAM
constexpr int host_team = QPAD_TEST_TEAM;
#else
constexpr int host_team = 1;
#endif

/* plasma particle columns */
enum { PX = 0, PY, PPX, PPY, PPZ, PGAM, PPSI, PQ, NPCOL };
/* beam particle columns; the last three only with spin */
enum { BX = 0, BY, BZ, BPX, BPY, BPZ, BQ, BSX, BSY, BSZ };

/* field solver kinds, same numbers as in param.f03 */
enum { FK_PSI = 0, FK_EZ, FK_BZ, FK_BT, FK_BPLUS, FK_BMINUS, FK_VPOTZ,
       FK_VPOTP, FK_VPOTM, NFK };
/* pushers, same numbers as in param.f03 */
enum { PUSH_STD = 0, PUSH_ROBUST = 1, PUSH_STD_PGC = 4, PUSH_ROBUST_PGC = 5 };

KOKKOS_INLINE_FUNCTION int mode_of(int mm) { return (mm + 1)/2; }
/* sign of the mode-coupling terms: -1 for Re(m), +1 for Im(m) */
KOKKOS_INLINE_FUNCTION qreal sgn_of(int mm) { return (mm & 1) ? -1.0 : 1.0; }
/* the other part (Re <-> Im) of the same mode; mm = 0 has none */
KOKKOS_INLINE_FUNCTION int pair_of(int mm) {
   return mm == 0 ? 0 : ((mm & 1) ? mm + 1 : mm - 1);
}

/* message buffer: packed on the device, sent from pinned host memory */
struct Buffer {
   A1 d;
   Kokkos::View<qreal *, LR, PinMem> h;
   void need(size_t n) {
      if (d.extent(0) < n) {
         d = A1("buf", n);
         h = Kokkos::View<qreal *, LR, PinMem>("bufh", n);
      }
   }
   void to_host(size_t n) {
      if (n == 0) return;
      std::pair<size_t, size_t> r(0, n);
      Kokkos::deep_copy(Kokkos::subview(h, r), Kokkos::subview(d, r));
   }
   void to_device(size_t n) {
      if (n == 0) return;
      std::pair<size_t, size_t> r(0, n);
      Kokkos::deep_copy(Kokkos::subview(d, r), Kokkos::subview(h, r));
   }
};

struct Species {
   double qbm, ax_corr;
   int push, smooth, neutral;
   int npp;        /* particles in the arrays, including lost ones */
   int nact;       /* particles inside the box                     */
   int nsort;      /* sorts since the last reordering              */
   Part p, ptmp;
   I1 key, ord;    /* tile of a particle; particles in tile order  */
   I1 off, pos;    /* start of each tile in ord                    */
   F1 q, qn;       /* charge, neutralizing background              */
   F1 d;           /* cu(3), dcu(2), amu(3)                        */
   F1 x;           /* chi                                          */
   F2 q2;          /* charge, for diagnostics                      */
   Buffer send, recv, io;
};

struct Beam {
   double qbm, dt, amm, edge_r, edge_z, zlo, zhi;
   int push, evol, spin, ncol, npp;
   DPart p, ptmp;
   Kokkos::View<qreal ***, LR, Mem> q2;    /* (k,i,mm), k = 0..nz  */
   Buffer qsend, qrecv, send, recv, io;
};

struct Laser {
   double k0, ds;
   int iter;
   F2 a, s;        /* envelope and rhs, c = 0 real, 1 imaginary part.  */
                   /* k = 0,1 are the two upstream guard slices        */
   Kokkos::View<qreal ****, LR, Mem> coef;  /* (m,step,row,4)          */
   A2 diag;                                 /* (m,row) 1/c             */
   int nstep;
   Buffer send, recv;
};

struct State {
   int nr, nz, noff2, mmax, nmm, mx, ntile, chunk, reorder;
   double dr, dxi, relax;
   int has_vpotz, has_vpott;
   /* one slice */
   F1 e, b, bspe, bbeam, espe, psi, cu, amu, dcu, acu, qspe, qbeam, vpot;
   F1 l1;          /* laser on this slice: a_r, a_i, grad a_r, grad a_i */
   A2 brold;
   /* all slices */
   F2 e2, b2, bspe2, espe2, psi2, cu2, qspe2, vpot2, chi2;
   Kokkos::View<qreal ***, LR, Mem> qbeam2;
   /* tridiagonal solvers: parallel cyclic reduction */
   int nstep;
   Kokkos::View<qreal ****, LR, Mem> coef;  /* (matrix,step,row,2)     */
   A2 diag;                                 /* (matrix,row) 1/b        */
   Kokkos::View<qreal ***, LR, Mem> work;   /* (2,system,row)          */
   A2 sol;                                  /* (system,row)            */
   F1 smtmp;
   std::vector<Species> spe;
   std::vector<Beam> beam;
   std::vector<Laser> laser;
   Buffer fsend, frecv, bsend, brecv;
};

extern State *S;

/* start of a tile's part of the sorted list, team size for the deposit */
void sort_species(Species &s);
void smooth_f1(const F1 &f, int ntimes, int kind);

[[noreturn]] void kkq_abort(const char *msg);

#endif
