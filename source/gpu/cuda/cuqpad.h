/* Shared definitions for the native CUDA kernels of QPAD               */
/*                                                                      */
/* The kernels have the same Fortran interface (gpu_interface.f03) and  */
/* the same equations as the Kokkos ones in source/gpu/kkq*.cpp. A      */
/* change to the physics must be made in both.                          */
/*                                                                      */
/* Design, following the PIC skeleton codes (gpupbpic2):                */
/*  - one MPI rank per GPU, and one rank per pipeline stage, so a rank  */
/*    owns the whole r grid and no transverse communication is needed   */
/*  - plasma particles are binned into tiles in r.  A block of threads  */
/*    deposits into shared memory and then adds its tile to the global  */
/*    array                                                             */
/*  - tridiagonal systems are solved in shared memory, a block for each */
/*  - device data stay on the device.  Only pipeline messages and       */
/*    diagnostics go through (pinned) host memory                       */
/*  - everything runs in order on the default stream.  The host waits   */
/*    only when it needs a result: the residual of an iteration, the    */
/*    number of particles after a sort, and messages                    */
/*                                                                      */
/* Array layout.  All arrays are C ordered (last index fastest):        */
/*   F1(i,mm,c)    one xi slice                                         */
/*   F2(k,i,mm,c)  all xi slices of this stage                          */
/* i = 0..nr+1 is the same radial index as in the Fortran arrays        */
/* (i = 1 is the axis, 0 and nr+1 are guard cells).                     */
/* mm = 0 is Re(m=0), mm = 2m-1 is Re(m), mm = 2m is Im(m).             */
/* Particles are stored by column: Part(particle,column).               */

#ifndef CUQPAD_H
#define CUQPAD_H

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <type_traits>
#include <vector>
#include <cuda_runtime.h>

/* fields, solvers and beam particles are always double precision */
typedef double qreal;
/* plasma particles: double, or single with -DQPAD_GPU_SINGLE     */
#ifdef QPAD_GPU_SINGLE
typedef float preal;
#else
typedef double preal;
#endif

#define HD __host__ __device__ inline

[[noreturn]] void kkq_abort(const char *msg);
/* stops with the CUDA error message if ierr is not success */
void cuq_check(cudaError_t ierr, const char *where);

/* Starts a kernel, with nbytes of shared memory (extern __shared__).  */
/* Template arguments of the kernel are found from its arguments.      */
#ifndef CUQ_LAUNCH
#define CUQ_LAUNCH(name, nblock, nthread, nbytes, kernel, ...)            \
   do {                                                                   \
      kernel<<<(nblock), (nthread), (nbytes)>>>(__VA_ARGS__);             \
      cuq_check(cudaGetLastError(), name);                                \
   } while (0)
#endif
/* shared memory that a block can have on every GPU so far */
constexpr size_t max_shared = 48*1024;

/*--------------------------------------------------------------------*/
/* arrays on the device                                               */
/*--------------------------------------------------------------------*/

void *cuq_alloc(const char *name, size_t nbytes);   /* set to zero */
void cuq_free(void *p);
void *cuq_alloc_host(const char *name, size_t nbytes);   /* pinned */
void cuq_free_host(void *p);

/* A pointer with its extents. Copies refer to the same memory, so they */
/* can be passed to kernels by value; release() frees it.               */
template <class T, int N, bool COLUMN = false> struct Array {
   T *p = nullptr;
   int n[N] = {};
   Array() = default;
   template <class... I> explicit Array(const char *name, I... ext)
      : n{(int) ext...} {
      static_assert(sizeof...(I) == N, "wrong number of extents");
      if (size() > 0) p = (T *) cuq_alloc(name, bytes());
   }
   void release() {
      if (p) cuq_free(p);
      *this = Array();
   }
   HD int extent(int i) const { return n[i]; }
   size_t size() const {
      size_t s = 1;
      for (int i = 0; i < N; i++) s *= n[i];
      return s;
   }
   size_t bytes() const { return size()*sizeof(T); }
   template <class... I> HD T &operator()(I... idx) const {
      static_assert(sizeof...(I) == N, "wrong number of indices");
      const size_t l[N] = {(size_t) idx...};
      size_t k;
      if constexpr (COLUMN) {
         k = l[N-1];
         for (int i = N - 2; i >= 0; i--) k = k*n[i] + l[i];
      }
      else {
         k = l[0];
         for (int i = 1; i < N; i++) k = k*n[i] + l[i];
      }
      return p[k];
   }
};

typedef Array<qreal, 3> F1;
typedef Array<qreal, 4> F2;
typedef Array<qreal, 2> A2;
typedef Array<qreal, 1> A1;
typedef Array<qreal, 3> A3;
typedef Array<qreal, 4> A4;
typedef Array<preal, 2, true> Part;    /* (particle,column) */
typedef Array<qreal, 2, true> DPart;
typedef Array<int, 1> I1;

template <class V> void set_zero(const V &v) {
/* does not wait, and stays in order with the kernels */
   if (v.p) cuq_check(cudaMemsetAsync(v.p, 0, v.bytes()), "set_zero");
}
template <class V> void copy_to_device(const V &v, const void *h) {
   if (v.p) cuq_check(cudaMemcpy(v.p, h, v.bytes(), cudaMemcpyHostToDevice),
                      "copy_to_device");
}

/*--------------------------------------------------------------------*/
/* simple loops                                                       */
/*--------------------------------------------------------------------*/

template <class F>
__global__ void loop_kernel(F f, int first, int n) {
   const int l = blockIdx.x*blockDim.x + threadIdx.x;
   if (l < n) f(first + l);
}
template <class F>
__global__ void loop2_kernel(F f, int a, int b, int n, int nb) {
   const int l = blockIdx.x*blockDim.x + threadIdx.x;
   if (l < n) f(a + l/nb, b + l%nb);
}
inline int loop_threads(int n) {
/* few points: small blocks, to spread them over the GPU */
   return n < 8192 ? 64 : 256;
}
/* f(i) for i = a, ..., b-1 */
template <class F>
void loop(const char *name, int a, int b, const F &f) {
   const int n = b - a;
   if (n < 1) return;
   const int nt = loop_threads(n);
   CUQ_LAUNCH(name, (n + nt - 1)/nt, nt, 0, loop_kernel, f, a, n);
}
/* f(i,j) for i = a0, ..., a1-1 and j = b0, ..., b1-1 */
template <class F>
void loop2(const char *name, int a0, int a1, int b0, int b1, const F &f) {
   const int nb = b1 - b0, n = (a1 - a0)*nb;
   if (a1 <= a0 || nb < 1) return;
   const int nt = loop_threads(n);
   CUQ_LAUNCH(name, (n + nt - 1)/nt, nt, 0, loop2_kernel, f, a0, b0, n, nb);
}

/* plasma particle columns */
enum { PX = 0, PY, PPX, PPY, PPZ, PGAM, PPSI, PQ, NPCOL };
/* beam particle columns; the last three only with spin */
enum { BX = 0, BY, BZ, BPX, BPY, BPZ, BQ, BSX, BSY, BSZ };

/* field solver kinds, same numbers as in param.f03 */
enum { FK_PSI = 0, FK_EZ, FK_BZ, FK_BT, FK_BPLUS, FK_BMINUS, FK_VPOTZ,
       FK_VPOTP, FK_VPOTM, NFK };
/* pushers, same numbers as in param.f03 */
enum { PUSH_STD = 0, PUSH_ROBUST = 1, PUSH_STD_PGC = 4, PUSH_ROBUST_PGC = 5 };

HD int mode_of(int mm) { return (mm + 1)/2; }
/* sign of the mode-coupling terms: -1 for Re(m), +1 for Im(m) */
HD qreal sgn_of(int mm) { return (mm & 1) ? -1.0 : 1.0; }
/* the other part (Re <-> Im) of the same mode; mm = 0 has none */
HD int pair_of(int mm) {
   return mm == 0 ? 0 : ((mm & 1) ? mm + 1 : mm - 1);
}

/* message buffer: packed on the device, sent from pinned host memory */
struct Buffer {
   A1 d;
   qreal *h = nullptr;
   void need(size_t n) {
      if ((size_t) d.extent(0) >= n) return;
      if (n > 2147483647) kkq_abort("too many particles for one GPU");
      release();
      d = A1("buffer", n);
      h = (qreal *) cuq_alloc_host("buffer", n*sizeof(qreal));
   }
   void release() {
      d.release();
      if (h) cuq_free_host(h);
      h = nullptr;
   }
   /* both return after the copy is done */
   void to_host(size_t n) {
      if (n > 0) cuq_check(cudaMemcpy(h, d.p, n*sizeof(qreal),
                                      cudaMemcpyDeviceToHost), "to_host");
   }
   void to_device(size_t n) {
      if (n > 0) cuq_check(cudaMemcpy(d.p, h, n*sizeof(qreal),
                                      cudaMemcpyHostToDevice), "to_device");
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
   A3 q2;          /* (k,i,mm), k = 0..nz                          */
   I1 num;         /* counters for kkq_beam_split                  */
   Buffer qsend, qrecv, send, recv, io;
};

struct Laser {
   double k0, ds;
   int iter;
   F2 a, s;        /* envelope and rhs, c = 0 real, 1 imaginary part.  */
                   /* k = 0,1 are the two upstream guard slices        */
   A4 coef;                                 /* (m,step,row,4)          */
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
   A3 qbeam2;
   /* tridiagonal solvers: parallel cyclic reduction */
   int nstep;
   A4 coef;                                 /* (matrix,step,row,2)     */
   A2 diag;                                 /* (matrix,row) 1/b        */
   A3 work;                                 /* (2,system,row)          */
   A2 sol;                                  /* (system,row)            */
   qreal *res;     /* residuals, in pinned memory written by the kernel  */
   int *count;     /* counters, the same                                 */
   F1 smtmp;
   std::vector<Species> spe;
   std::vector<Beam> beam;
   std::vector<Laser> laser;
   Buffer fsend, frecv, bsend, brecv;
};

extern State *S;

void sort_species(Species &s);
void smooth_f1(const F1 &f, int ntimes, int kind);
/* replaces a(0:n-1) by the sum of the elements before each one, and    */
/* writes the total to S->count[slot], to be read after kkq_fence        */
void prefix_sum(const I1 &a, int n, int slot);
extern "C" void kkq_fence();

#endif
