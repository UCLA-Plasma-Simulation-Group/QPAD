/* QPAD native CUDA kernels: setup, field solvers, slices, messages    */
/* The equations are those of source/fields, for one rank in r.         */

#include "cuqpad.h"
#include <map>
#include <mpi.h>

State *S = nullptr;

void kkq_abort(const char *msg) {
   int rank = 0;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);
   fprintf(stderr, "[QPAD GPU, rank %d] %s\n", rank, msg);
   fflush(stderr);
   MPI_Abort(MPI_COMM_WORLD, 1);
   exit(1);
}

void cuq_check(cudaError_t ierr, const char *where) {
   if (ierr == cudaSuccess) return;
   char s[400];
   snprintf(s, sizeof(s), "CUDA error in %s: %s", where,
            cudaGetErrorString(ierr));
   kkq_abort(s);
}

/*--------------------------------------------------------------------*/
/* memory                                                             */
/*--------------------------------------------------------------------*/

/* everything that is allocated: true if on the device */
static std::map<void *, bool> memory;

void *cuq_alloc(const char *name, size_t nbytes) {
   void *p = nullptr;
   const cudaError_t ierr = cudaMalloc(&p, nbytes);
   if (ierr != cudaSuccess) {
      char s[400];
      snprintf(s, sizeof(s), "allocation of %.1f MB for %s on the GPU: %s",
               nbytes/1048576.0, name, cudaGetErrorString(ierr));
      kkq_abort(s);
   }
   cuq_check(cudaMemsetAsync(p, 0, nbytes), name);
   memory[p] = true;
   return p;
}

void *cuq_alloc_host(const char *name, size_t nbytes) {
   void *p = nullptr;
   cuq_check(cudaMallocHost(&p, nbytes), name);
   memset(p, 0, nbytes);
   memory[p] = false;
   return p;
}

static void free_memory(void *p, bool device) {
   cuq_check(device ? cudaFree(p) : cudaFreeHost(p), "free");
}

void cuq_free(void *p) {
/* kernels that have been started may still use it */
   kkq_fence();
   memory.erase(p);
   free_memory(p, true);
}
void cuq_free_host(void *p) {
   kkq_fence();
   memory.erase(p);
   free_memory(p, false);
}

/*--------------------------------------------------------------------*/
/* start and end                                                      */
/*--------------------------------------------------------------------*/

extern "C" void kkq_init(int *ndev, int *idev, int *nlocal, int *host) {
/* one device per MPI rank of this node */
   int locl;
   MPI_Comm comm;
   MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0,
                       MPI_INFO_NULL, &comm);
   MPI_Comm_rank(comm, &locl);
   MPI_Comm_size(comm, nlocal);
   MPI_Comm_free(&comm);
   *host = 0;
   *ndev = 0;
   const cudaError_t ierr = cudaGetDeviceCount(ndev);
   if (ierr != cudaSuccess && ierr != cudaErrorNoDevice)
      cuq_check(ierr, "cudaGetDeviceCount");
   if (*ndev < 1) kkq_abort("no GPU found on this node");
   *idev = locl % *ndev;
   cuq_check(cudaSetDevice(*idev), "cudaSetDevice");
}

extern "C" void kkq_finalize() {
   kkq_fence();
   delete S;
   S = nullptr;
   for (auto &m : memory) free_memory(m.first, m.second);
   memory.clear();
}

extern "C" void kkq_fence() {
/* wait for the kernels; an error inside a kernel shows up here */
   cuq_check(cudaDeviceSynchronize(), "kernels");
}

/*--------------------------------------------------------------------*/
/* tridiagonal matrices                                               */
/*--------------------------------------------------------------------*/

static void set_matrix(int kind, int m, int nr, double dr, double relax,
                       int open_bnd, std::vector<double> &a,
                       std::vector<double> &b, std::vector<double> &c) {
/* same matrix elements as set_struct_matrix in field_solver_class */
   double shift = 0.0, mt = m, jmax = nr, idr2 = 1.0/(dr*dr);
   bool axis_free;
   if (kind == FK_BPLUS || kind == FK_VPOTP) mt = m + 1;
   if (kind == FK_BMINUS || kind == FK_VPOTM) mt = m - 1;
   if (kind == FK_BPLUS || kind == FK_BMINUS) shift = relax;
   for (int i = 1; i < nr; i++) {
      double j = i;
      a[i] = 1.0 - 0.5/j;
      b[i] = -2.0 - (mt/j)*(mt/j) - shift;
      c[i] = 1.0 + 0.5/j;
   }
   if (kind == FK_BPLUS || kind == FK_VPOTP) axis_free = false;
   else if (kind == FK_BMINUS || kind == FK_VPOTM) axis_free = (m == 1);
   else axis_free = (m == 0);
   a[0] = 0.0;
   if (axis_free) {
      b[0] = -4.0 - shift;
      c[0] = 4.0;
   }
   else {
      /* the field vanishes on the axis */
      b[0] = 1.0;
      c[0] = 0.0;
      a[1] = 0.0;
   }
   if (open_bnd) {
      double f = 0.0;
      if (kind == FK_BPLUS || kind == FK_VPOTP || kind == FK_BMINUS ||
          kind == FK_VPOTM) f = 1.0 - (m + 1)/jmax;
      else if (m > 0) f = 1.0 - m/jmax;
      else if (kind == FK_BT) f = 1.0 + 1.0/(jmax*log(jmax*dr));
      b[nr-1] += f*c[nr-1];
   }
   c[nr-1] = 0.0;
   for (int i = 0; i < nr; i++) {
      a[i] *= idr2; b[i] *= idr2; c[i] *= idr2;
   }
}

static int log2_ceil(int n) {
   int k = 0;
   while ((1 << k) < n) k++;
   return k;
}

static void setup_solvers(int open_bnd) {
/* reduce the matrices once, and keep the coefficients on the device */
   int nr = S->nr, nmat = NFK*(S->mmax + 1);
   S->nstep = log2_ceil(nr);
   S->coef = A4("coef", nmat, S->nstep, nr, 2);
   S->diag = A2("diag", nmat, nr);
   std::vector<double> hc(S->coef.size()), hd(S->diag.size());
   std::vector<double> a(nr), b(nr), c(nr), a1(nr), b1(nr), c1(nr);
   for (int kind = 0; kind < NFK; kind++) {
      for (int m = 0; m <= S->mmax; m++) {
         int im = kind*(S->mmax + 1) + m;
         set_matrix(kind, m, nr, S->dr, S->relax, open_bnd, a, b, c);
         for (int l = 0; l < S->nstep; l++) {
            int st = 1 << l;
            for (int i = 0; i < nr; i++) {
               double al = 0.0, ga = 0.0;
               a1[i] = 0.0; c1[i] = 0.0; b1[i] = b[i];
               if (i >= st) {
                  al = -a[i]/b[i-st];
                  a1[i] = al*a[i-st];
                  b1[i] += al*c[i-st];
               }
               if (i + st < nr) {
                  ga = -c[i]/b[i+st];
                  c1[i] = ga*c[i+st];
                  b1[i] += ga*a[i+st];
               }
               hc[2*(i + (size_t) nr*(l + S->nstep*im))] = al;
               hc[2*(i + (size_t) nr*(l + S->nstep*im)) + 1] = ga;
            }
            a.swap(a1); b.swap(b1); c.swap(c1);
         }
         for (int i = 0; i < nr; i++) hd[i + (size_t) nr*im] = 1.0/b[i];
      }
   }
   copy_to_device(S->coef, hc.data());
   copy_to_device(S->diag, hd.data());
}

/* Solves many systems at once, one block of threads per system.       */
/* Src gives the matrix, mat(s), and the right side, (s,i), i = 1..nr  */
struct Tridiag {
   int nr, nstep;
   A4 coef;
   A2 diag, sol;
   A3 w;
};

/* SHARED::value: the work arrays are in shared memory, not in w */
template <class Src, class SHARED>
__global__ void tri_solve_kernel(Src src, Tridiag a, SHARED) {
   extern __shared__ double smem[];
   const int id = threadIdx.x, nt = blockDim.x, s = blockIdx.x, n = a.nr;
   const int im = src.mat(s);
   double *u = smem + nt, *v = u + n;
   if (!SHARED::value) {
      u = &a.w(0, s, 0);
      v = &a.w(1, s, 0);
   }
   for (int i = id; i < n; i += nt) u[i] = src(s, i + 1);
   __syncthreads();
   if (src.axis_sum(s)) {
      /* on-axis source from the condition that the total vanishes */
      double sum = 0.0;
      for (int i = id; i < n - 2; i += nt) sum += u[i]*i;
      smem[id] = sum;
      __syncthreads();
      for (int l = 1; l < nt; l *= 2) {
         if (id%(2*l) == 0 && id + l < nt) smem[id] += smem[id + l];
         __syncthreads();
      }
      if (id == 0) u[0] = src.axis_value(s, smem[0]);
      __syncthreads();
   }
   for (int l = 0; l < a.nstep; l++) {
      const int st = 1 << l;
      for (int i = id; i < n; i += nt) {
         double r = u[i];
         if (i >= st) r += a.coef(im, l, i, 0)*u[i - st];
         if (i + st < n) r += a.coef(im, l, i, 1)*u[i + st];
         v[i] = r;
      }
      __syncthreads();
      double *t = u;
      u = v;
      v = t;
   }
   for (int i = id; i < n; i += nt) a.sol(s, i + 1) = u[i]*a.diag(im, i);
}

template <class Src>
static void tri_solve(const char *name, int nsys, const Src &src) {
   const Tridiag a = {S->nr, S->nstep, S->coef, S->diag, S->sol, S->work};
   const int nt = S->nr > 128 ? 256 : 64;
   const size_t small = nt*sizeof(double),
                full = small + 2*S->nr*sizeof(double);
   if (full <= max_shared)
      CUQ_LAUNCH(name, nsys, nt, full, tri_solve_kernel, src, a,
                 std::true_type());
   else
      CUQ_LAUNCH(name, nsys, nt, small, tri_solve_kernel, src, a,
                 std::false_type());
}

/* right side c*f(i,mm,comp) */
struct SrcScale {
   F1 f;
   qreal c;
   int comp, m0;
   HD int mat(int s) const { return m0 + mode_of(s); }
   HD bool axis_sum(int) const { return false; }
   HD qreal axis_value(int, qreal) const { return 0.0; }
   HD qreal operator()(int s, int i) const {
      return c*f(i, s, comp);
   }
};

/* divergence of the transverse current, source of ez */
struct SrcEz {
   F1 cu;
   qreal idr;
   int nr, m0;
   HD int mat(int s) const { return m0 + mode_of(s); }
   HD bool axis_sum(int s) const { return s == 0; }
   HD qreal axis_value(int, qreal sum) const {
      return -8.0*(sum - 0.5*idr*(cu(nr-2, 0, 0) + cu(nr-1, 0, 0))*(nr - 2.5));
   }
   HD qreal operator()(int s, int i) const {
      const int m = mode_of(s), p = pair_of(s);
      const qreal h = 0.5*idr, g = m*sgn_of(s);
      if (i == 1) {
         if (m == 0 || (m & 1)) return 0.0;
         return 2.0*idr*cu(2, s, 0) + g*idr*cu(2, p, 1);
      }
      const qreal ir = idr/(i - 1);
      qreal d;
      if (i == nr) {
         if (m == 0) d = idr*(cu(nr, s, 0) - cu(nr-1, s, 0));
         else d = h*(3.0*cu(nr, s, 0) - 4.0*cu(nr-1, s, 0) + cu(nr-2, s, 0));
      }
      /* j_r(m=1) is multiplied by 8 on the axis: forward difference */
      else if (i == 2 && m == 1) d = idr*(cu(3, s, 0) - cu(2, s, 0));
      else d = h*(cu(i+1, s, 0) - cu(i-1, s, 0));
      return d + ir*cu(i, s, 0) + g*ir*cu(i, p, 1);
   }
};

/* source of bz */
HD qreal src_bz(const F1 &cu, qreal idr, int nr, int s,
                                    int i) {
   const int m = mode_of(s), p = pair_of(s);
   const qreal h = 0.5*idr, g = m*sgn_of(s);
   if (i == 1) {
      if (m & 1) return 0.0;
      return -2.0*idr*cu(2, s, 1) + g*idr*cu(2, p, 0);
   }
   const qreal ir = idr/(i - 1);
   qreal d;
   if (i == nr)
      d = h*(3.0*cu(nr, s, 1) - 4.0*cu(nr-1, s, 1) + cu(nr-2, s, 1));
   else if (i == 2 && m == 1) d = idr*(cu(3, s, 1) - cu(2, s, 1));
   else d = h*(cu(i+1, s, 1) - cu(i-1, s, 1));
   return -d - ir*cu(i, s, 1) + g*ir*cu(i, p, 0);
}

struct SrcBz {
   F1 cu;
   qreal idr;
   int nr, m0;
   HD int mat(int s) const { return m0 + mode_of(s); }
   HD bool axis_sum(int) const { return false; }
   HD qreal axis_value(int, qreal) const { return 0.0; }
   HD qreal operator()(int s, int i) const {
      return src_bz(cu, idr, nr, s, i);
   }
};

/* systems 0..nmm-1: b_plus, nmm..2nmm-1: b_minus, then bz.            */
/* For m = 0 the first two are br and bphi.                            */
struct SrcBIter {
   F1 cu, dcu, b;
   qreal idr, r2;      /* r2 = relax/dr**2 */
   int nr, nmm, mp, mn, mz;
   HD int mat(int s) const {
      if (s < nmm) return mp + mode_of(s);
      if (s < 2*nmm) return mn + mode_of(s - nmm);
      return mz + mode_of(s - 2*nmm);
   }
   HD bool axis_sum(int) const { return false; }
   HD qreal axis_value(int, qreal) const { return 0.0; }
   /* d(jz)/dr */
   HD qreal djz(int i, int mm) const {
      const qreal h = 0.5*idr;
      if (i == nr)
         return h*(3.0*cu(nr, mm, 2) - 4.0*cu(nr-1, mm, 2) + cu(nr-2, mm, 2));
      /* jz(m=0) is multiplied by 8 on the axis: forward difference */
      if (i == 2 && mm == 0) return idr*(cu(3, 0, 2) - cu(2, 0, 2));
      return h*(cu(i+1, mm, 2) - cu(i-1, mm, 2));
   }
   HD qreal operator()(int s, int i) const {
      if (s >= 2*nmm) return src_bz(cu, idr, nr, s - 2*nmm, i);
      const bool plus = s < nmm;
      const int mm = plus ? s : s - nmm, m = mode_of(mm), p = pair_of(mm);
      if (m == 0) {
         if (i == 1) return 0.0;
         if (plus) return -dcu(i, 0, 1) - b(i, 0, 0)*r2;
         return dcu(i, 0, 0) + djz(i, 0) - b(i, 0, 1)*r2;
      }
      const qreal g = sgn_of(mm);
      qreal s1, s2;
      if (i == 1) {
         if (m != 1) return 0.0;   /* not used: zero on the axis */
         s1 = -dcu(1, mm, 1) - g*idr*cu(2, p, 2);
         s2 = dcu(1, p, 0) + idr*cu(2, p, 2);
      }
      else {
         const qreal ir = idr/(i - 1);
         s1 = -dcu(i, mm, 1) - g*m*ir*cu(i, p, 2);
         s2 = dcu(i, p, 0) + djz(i, p);
      }
      if (plus) return s1 + g*s2 - (b(i, mm, 0) + g*b(i, p, 1))*r2;
      return s1 - g*s2 - (b(i, mm, 0) - g*b(i, p, 1))*r2;
   }
};

/* transverse potential: systems 0..nmm-1 plus, nmm..2nmm-1 minus */
struct SrcVpot {
   F1 cu;
   int nmm, mp, mn;
   HD int mat(int s) const {
      return s < nmm ? mp + mode_of(s) : mn + mode_of(s - nmm);
   }
   HD bool axis_sum(int) const { return false; }
   HD qreal axis_value(int, qreal) const { return 0.0; }
   HD qreal operator()(int s, int i) const {
      const bool plus = s < nmm;
      const int mm = plus ? s : s - nmm, p = pair_of(mm);
      if (mm == 0) return -cu(i, 0, plus ? 0 : 1);
      const qreal g = sgn_of(mm);
      return plus ? -cu(i, mm, 0) - g*cu(i, p, 1)
                  : -cu(i, mm, 0) + g*cu(i, p, 1);
   }
};

/* transverse e from b and psi */
HD void et_from_b(const F1 &e, const F1 &b, const F1 &psi,
                                      qreal idr, int nr, int i, int mm) {
   const int m = mode_of(mm), p = pair_of(mm);
   const qreal h = 0.5*idr, g = m*sgn_of(mm);
   if (i == 1) {
      if (m == 1) {
         e(1, mm, 0) = b(1, mm, 1) - idr*psi(2, mm, 0);
         e(1, mm, 1) = -b(1, mm, 0) - g*idr*psi(2, p, 0);
      }
      else {
         e(1, mm, 0) = 0.0;
         e(1, mm, 1) = 0.0;
      }
      return;
   }
   const qreal ir = idr/(i - 1);
   if (i == nr)
      e(i, mm, 0) = b(i, mm, 1) + h*(4.0*psi(nr-1, mm, 0) - psi(nr-2, mm, 0)
                                     - 3.0*psi(nr, mm, 0));
   else
      e(i, mm, 0) = b(i, mm, 1) - h*(psi(i+1, mm, 0) - psi(i-1, mm, 0));
   e(i, mm, 1) = -b(i, mm, 0) - g*ir*psi(i, p, 0);
}

/*--------------------------------------------------------------------*/
/* allocation                                                         */
/*--------------------------------------------------------------------*/

extern "C" void kkq_setup(int nr, int nz, int noff2, int mmax, double dr,
                          double dxi, double relax, int open_bnd, int nspe,
                          int nbeam, int nlaser, int tile, int chunk,
                          int reorder, int vpotz, int vpott) {
   if (nr < 8) kkq_abort("the r grid is too small");
   S = new State;
   State &s = *S;
   s.nr = nr; s.nz = nz; s.noff2 = noff2; s.mmax = mmax; s.nmm = 2*mmax + 1;
   s.dr = dr; s.dxi = dxi; s.relax = relax;
   s.mx = tile; s.ntile = (nr + tile - 1)/tile;
   s.chunk = chunk; s.reorder = reorder;
   s.has_vpotz = vpotz; s.has_vpott = vpott;
   const int n = nr + 2, nm = s.nmm;
   s.e = F1("e", n, nm, 3);       s.b = F1("b", n, nm, 3);
   s.bspe = F1("bspe", n, nm, 3); s.bbeam = F1("bbeam", n, nm, 3);
   s.espe = F1("espe", n, nm, 3); s.psi = F1("psi", n, nm, 1);
   s.cu = F1("cu", n, nm, 3);     s.amu = F1("amu", n, nm, 3);
   s.dcu = F1("dcu", n, nm, 2);   s.acu = F1("acu", n, nm, 2);
   s.qspe = F1("qspe", n, nm, 1); s.qbeam = F1("qbeam", n, nm, 1);
   s.brold = A2("brold", n, 2);
   s.smtmp = F1("smtmp", n, nm, 8);
   s.e2 = F2("e2", nz + 1, n, nm, 3);
   s.b2 = F2("b2", nz + 1, n, nm, 3);
   s.bspe2 = F2("bspe2", nz + 1, n, nm, 3);
   s.espe2 = F2("espe2", nz + 1, n, nm, 3);
   s.cu2 = F2("cu2", nz + 1, n, nm, 3);
   s.psi2 = F2("psi2", nz + 1, n, nm, 1);
   s.qspe2 = F2("qspe2", nz + 1, n, nm, 1);
   s.qbeam2 = A3("qbeam2", nz + 1, n, nm);
   if (vpotz || vpott) {
      s.vpot = F1("vpot", n, nm, 3);
      s.vpot2 = F2("vpot2", nz + 1, n, nm, 3);
   }
   s.l1 = F1("l1", nlaser > 0 ? n : 0, nm, 8);
   if (nlaser > 0) s.chi2 = F2("chi2", nz + 1, n, nm, 1);
   s.spe.resize(nspe);
   s.beam.resize(nbeam);
   s.laser.resize(nlaser);
   s.work = A3("work", 2, 3*nm, nr);
   s.sol = A2("sol", 3*nm, n);
   s.res = (qreal *) cuq_alloc_host("residual", 2*nr*sizeof(qreal));
   s.count = (int *) cuq_alloc_host("count", 8*sizeof(int));
   setup_solvers(open_bnd);
}

/*--------------------------------------------------------------------*/
/* slice operations, in the order of run_simulation                   */
/*--------------------------------------------------------------------*/

extern "C" void kkq_step_begin() {
/* clear the slice arrays at the start of a 3D step */
   State &s = *S;
   set_zero(s.b);
   set_zero(s.e);
   set_zero(s.bspe);
   set_zero(s.espe);
   set_zero(s.psi);
   set_zero(s.cu);
   set_zero(s.dcu);
}

extern "C" void kkq_beam_field(int j) {
/* b field of the beams on slice j */
   State &s = *S;
   const int nr = s.nr, nm = s.nmm;
   const qreal idr = 1.0/s.dr;
   F1 q = s.qbeam, b = s.bbeam;
   A2 x = s.sol;
   A3 q2 = s.qbeam2;
   loop("qbeam_slice", 0, nr + 2, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++) q(i, mm, 0) = q2(j - 1, i, mm);
   });
   SrcScale src = {q, -1.0, 0, FK_BT*(s.mmax + 1)};
   tri_solve("solve_beam_bt", nm, src);
   loop("get_beam_bt", 1, nr + 1, [=] __device__ (int i) {
      const qreal h = 0.5*idr;
      for (int mm = 0; mm < nm; mm++) {
         const int m = mode_of(mm), p = pair_of(mm);
         const qreal g = m*sgn_of(mm);
         if (i == 1) {
            b(1, mm, 0) = m == 1 ? g*idr*x(p, 2) : 0.0;
            b(1, mm, 1) = m == 1 ? -idr*x(mm, 2) : 0.0;
            continue;
         }
         b(i, mm, 0) = m == 0 ? 0.0 : g*idr/(i - 1)*x(p, i);
         b(i, mm, 1) = i == nr
            ? -h*(3.0*x(mm, nr) - 4.0*x(mm, nr-1) + x(mm, nr-2))
            : -h*(x(mm, i+1) - x(mm, i-1));
      }
   });
}

extern "C" void kkq_solve_psi() {
   State &s = *S;
   const int nm = s.nmm;
   F1 psi = s.psi;
   A2 x = s.sol;
   SrcScale src = {s.qspe, -1.0, 0, FK_PSI*(s.mmax + 1)};
   tri_solve("solve_psi", nm, src);
   loop("get_psi", 1, s.nr + 1, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++)
         psi(i, mm, 0) = (i == 1 && mm > 0) ? 0.0 : x(mm, i);
   });
}

extern "C" void kkq_solve_bz() {
/* bz from the current predicted for this slice */
   State &s = *S;
   const int nm = s.nmm;
   F1 b = s.bspe;
   A2 x = s.sol;
   SrcBz src = {s.cu, 1.0/s.dr, s.nr, FK_BZ*(s.mmax + 1)};
   tri_solve("solve_bz", nm, src);
   loop("get_bz", 1, s.nr + 1, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++)
         b(i, mm, 2) = (i == 1 && mm > 0) ? 0.0 : x(mm, i);
   });
}

static void solve_ez_et(bool store_espe) {
/* b = b_spe + b_beam; ez from cu; transverse e from b and psi.  Also   */
/* keeps the sums over modes of |br| used by the convergence test       */
   State &s = *S;
   const int nr = s.nr, nm = s.nmm;
   const qreal idr = 1.0/s.dr;
   F1 e = s.e, b = s.b, bs = s.bspe, bb = s.bbeam, psi = s.psi, es = s.espe;
   A2 x = s.sol, old = s.brold;
   SrcEz src = {s.cu, idr, nr, FK_EZ*(s.mmax + 1)};
   tri_solve("solve_ez", nm, src);
   loop("solve_et", 0, nr + 2, [=] __device__ (int i) {
      qreal sr = 0.0, si = 0.0;
      for (int mm = 0; mm < nm; mm++) {
         for (int c = 0; c < 3; c++) b(i, mm, c) = bs(i, mm, c) + bb(i, mm, c);
         /* the CPU code tests component 2 (bphi) */
         if (mm == 0 || (mm & 1)) sr += std::fabs(bs(i, mm, 1));
         else si += std::fabs(bs(i, mm, 1));
      }
      old(i, 0) = sr;
      old(i, 1) = si;
      if (i < 1 || i > nr) return;
      for (int mm = 0; mm < nm; mm++) {
         e(i, mm, 2) = (i == 1 && mm > 0) ? 0.0 : x(mm, i);
         et_from_b(e, b, psi, idr, nr, i, mm);
         if (store_espe) et_from_b(es, bs, psi, idr, nr, i, mm);
      }
   });
}

extern "C" void kkq_iter_fields() { solve_ez_et(false); }

extern "C" void kkq_iter_solve(double *rel, double *abs_res) {
/* new b_spe from the deposited sources, and its change */
   State &s = *S;
   const int nr = s.nr, nm = s.nmm;
   const qreal idr = 1.0/s.dr;
   F1 dcu = s.dcu, acu = s.acu, amu = s.amu, b = s.bspe;
   A2 x = s.sol, old = s.brold;
   loop("solve_dcu", 1, nr + 1, [=] __device__ (int i) {
      const qreal h = 0.5*idr;
      for (int mm = 0; mm < nm; mm++) {
         const int m = mode_of(mm), p = pair_of(mm);
         const qreal g = m*sgn_of(mm);
         for (int c = 0; c < 2; c++) {
            if (i == 1) {
               dcu(1, mm, c) = m != 1 ? 0.0
                  : acu(1, mm, c) - 2.0*idr*amu(2, mm, c)
                    - g*idr*amu(2, p, c + 1);
               continue;
            }
            const qreal ir = idr/(i - 1);
            qreal d;
            if (i == nr)
               d = h*(3.0*amu(nr, mm, c) - 4.0*amu(nr-1, mm, c)
                      + amu(nr-2, mm, c));
            /* amu(m=2) is multiplied by 8 on the axis */
            else if (i == 2 && m == 2) d = idr*(amu(3, mm, c) - amu(2, mm, c));
            else d = h*(amu(i+1, mm, c) - amu(i-1, mm, c));
            d = acu(i, mm, c) - d - ir*amu(i, mm, c);
            if (m > 0) d -= g*ir*amu(i, p, c + 1);
            dcu(i, mm, c) = d;
         }
      }
   });
   const int k = s.mmax + 1;
   SrcBIter src = {s.cu, dcu, b, idr, s.relax*idr*idr, nr, nm, FK_BPLUS*k,
                   FK_BMINUS*k, FK_BZ*k};
   tri_solve("solve_plasma_b", 3*nm, src);
   /* the kernel writes to host memory, and the host takes the maximum */
   qreal *res = s.res;
   loop("get_plasma_b", 1, nr + 1, [=] __device__ (int i) {
      qreal sr = 0.0, si = 0.0;
      for (int mm = 0; mm < nm; mm++) {
         const int m = mode_of(mm), p = pair_of(mm);
         const qreal g = sgn_of(mm);
         if (m == 0) {
            b(i, 0, 0) = i == 1 ? 0.0 : x(0, i);
            b(i, 0, 1) = i == 1 ? 0.0 : x(nm, i);
         }
         else if (i == 1 && m != 1) {
            b(1, mm, 0) = 0.0;
            b(1, mm, 1) = 0.0;
         }
         else {
            b(i, mm, 0) = 0.5*(x(mm, i) + x(nm + mm, i));
            b(i, mm, 1) = -g*0.5*(x(p, i) - x(nm + p, i));
         }
         b(i, mm, 2) = (i == 1 && m > 0) ? 0.0 : x(2*nm + mm, i);
         if (mm == 0 || (mm & 1)) sr += std::fabs(b(i, mm, 1));
         else si += std::fabs(b(i, mm, 1));
      }
      const qreal o2 = old(i, 0)*old(i, 0) + old(i, 1)*old(i, 1);
      sr = old(i, 0) - sr;
      si = old(i, 1) - si;
      res[2*(i - 1)] = sr*sr + si*si;
      res[2*(i - 1) + 1] = o2;
   });
   kkq_fence();
   qreal rmax = 0.0, omax = 0.0;
   for (int i = 0; i < nr; i++) {
      if (res[2*i] > rmax) rmax = res[2*i];
      if (res[2*i + 1] > omax) omax = res[2*i + 1];
   }
   *abs_res = sqrt(rmax);
   omax = sqrt(omax);
   *rel = omax > 2.220446049250313e-16 ? *abs_res/omax : 1.0e300;
}

extern "C" void kkq_slice_end(int j) {
/* store the sources, final fields, and predict cu on the next slice */
   State &s = *S;
   const int nr = s.nr, nm = s.nmm, k = j - 1, nspe = (int) s.spe.size();
   const qreal dxi = s.dxi;
   F1 cu = s.cu, dcu = s.dcu, qs = s.qspe, e = s.e, b = s.b, bs = s.bspe,
      es = s.espe, psi = s.psi;
   F2 cu2 = s.cu2, qs2 = s.qspe2, e2 = s.e2, b2 = s.b2, bs2 = s.bspe2,
      es2 = s.espe2, psi2 = s.psi2;
   for (int is = 0; is < nspe; is++) {
      F1 q = s.spe[is].q, d = s.spe[is].d;
      F2 q2 = s.spe[is].q2;
      loop("store_q", 0, nr + 2, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++) {
            q(i, mm, 0) += d(i, mm, 2);
            q2(k, i, mm, 0) = q(i, mm, 0);
         }
      });
   }
   solve_ez_et(true);
   if (s.has_vpotz) {
      F1 a = s.vpot;
      A2 x = s.sol;
      SrcScale src = {cu, -1.0, 2, FK_VPOTZ*(s.mmax + 1)};
      tri_solve("solve_az", nm, src);
      loop("get_az", 1, nr + 1, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++)
            a(i, mm, 2) = (i == 1 && mm > 0) ? 0.0 : x(mm, i);
      });
   }
   if (s.has_vpott) {
      F1 a = s.vpot;
      A2 x = s.sol;
      SrcVpot src = {cu, nm, FK_VPOTP*(s.mmax + 1), FK_VPOTM*(s.mmax + 1)};
      tri_solve("solve_at", 2*nm, src);
      loop("get_at", 1, nr + 1, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++) {
            const int m = mode_of(mm), p = pair_of(mm);
            if (m == 0) {
               a(i, 0, 0) = i == 1 ? 0.0 : x(0, i);
               a(i, 0, 1) = i == 1 ? 0.0 : x(nm, i);
            }
            else if (i == 1 && m != 1) {
               a(1, mm, 0) = 0.0;
               a(1, mm, 1) = 0.0;
            }
            else {
               a(i, mm, 0) = 0.5*(x(mm, i) + x(nm + mm, i));
               a(i, mm, 1) = -sgn_of(mm)*0.5*(x(p, i) - x(nm + p, i));
            }
         }
      });
   }
   if (s.has_vpotz || s.has_vpott) {
      F1 a = s.vpot;
      F2 a2 = s.vpot2;
      loop("store_a", 0, nr + 2, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++)
            for (int c = 0; c < 3; c++) a2(k, i, mm, c) = a(i, mm, c);
      });
   }
   loop("store_slice", 0, nr + 2, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++) {
         qs(i, mm, 0) += cu(i, mm, 2);
         qs2(k, i, mm, 0) = qs(i, mm, 0);
         psi2(k, i, mm, 0) = psi(i, mm, 0);
         for (int c = 0; c < 3; c++) {
            cu2(k, i, mm, c) = cu(i, mm, c);
            e2(k, i, mm, c) = e(i, mm, c);
            b2(k, i, mm, c) = b(i, mm, c);
            bs2(k, i, mm, c) = bs(i, mm, c);
            es2(k, i, mm, c) = es(i, mm, c);
         }
         for (int c = 0; c < 2; c++) cu(i, mm, c) += dxi*dcu(i, mm, c);
      }
   });
}

/*--------------------------------------------------------------------*/
/* smoothing of deposited quantities                                  */
/*--------------------------------------------------------------------*/

void smooth_f1(const F1 &f, int ntimes, int kind) {
/* 1-2-1 smoothing.  kind = 0: charge, 1: cu(3), dcu(2), amu(3) */
   const int nr = S->nr, nm = S->nmm, nc = (int) f.extent(2);
   F1 g = S->smtmp;
   for (int l = 0; l < ntimes; l++) {
      loop("smooth", 1, nr + 1, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++) for (int c = 0; c < nc; c++) {
            if (i > 2) {
               const qreal ir = 1.0/(i - 1);
               g(i, mm, c) = 0.5*f(i, mm, c) + 0.25*((1.0 - ir)*f(i-1, mm, c)
                                                   + (1.0 + ir)*f(i+1, mm, c));
            }
            else if (i == 2) {
               g(i, mm, c) = 0.5*f(2, mm, c) + 0.03125*f(1, mm, c)
                           + 0.5*f(3, mm, c);
            }
            else {
               /* quantities that do not vanish on the axis */
               const int m = mode_of(mm);
               bool ax;
               if (kind == 0) ax = m == 0;
               else if (m == 0) ax = c == 2 || c == 7;
               else ax = m == 1 && c != 2 && c != 7;
               g(i, mm, c) = ax ? 0.75*f(1, mm, c) + 2.0*f(2, mm, c) : 0.0;
            }
         }
      });
      loop("smooth_copy", 1, nr + 1, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++)
            for (int c = 0; c < nc; c++) f(i, mm, c) = g(i, mm, c);
      });
   }
}

/*--------------------------------------------------------------------*/
/* pipeline messages for fields                                       */
/*--------------------------------------------------------------------*/

static void pack_pair(const F1 &f, const F1 &g, Buffer &buf, bool out) {
/* two three-component slices in one message */
   const int n = S->nr + 2, nm = S->nmm;
   buf.need((size_t) 6*n*nm);
   A1 d = buf.d;
   if (!out) buf.to_device((size_t) 6*n*nm);
   loop("pack_slices", 0, n, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++) for (int c = 0; c < 3; c++) {
         const size_t l = c + 6*(mm + (size_t) nm*i);
         if (out) {
            d(l) = f(i, mm, c);
            d(l + 3) = g(i, mm, c);
         }
         else {
            f(i, mm, c) = d(l);
            g(i, mm, c) = d(l + 3);
         }
      }
   });
   if (out) buf.to_host((size_t) 6*n*nm);
}

/* forward message: predicted cu and plasma b on the last slice */
extern "C" double *kkq_fwd_pack(int *n) {
   pack_pair(S->cu, S->bspe, S->fsend, true);
   *n = 6*(S->nr + 2)*S->nmm;
   return S->fsend.h;
}
extern "C" double *kkq_fwd_recvbuf(int *n) {
   *n = 6*(S->nr + 2)*S->nmm;
   S->frecv.need(*n);
   return S->frecv.h;
}
extern "C" void kkq_fwd_unpack() { pack_pair(S->cu, S->bspe, S->frecv, false); }

/* backward message: e and b on the first slice */
extern "C" double *kkq_bwd_pack(int *n) {
   pack_pair(S->e, S->b, S->bsend, true);
   *n = 6*(S->nr + 2)*S->nmm;
   return S->bsend.h;
}
extern "C" double *kkq_bwd_recvbuf(int *n) {
   *n = 6*(S->nr + 2)*S->nmm;
   S->brecv.need(*n);
   return S->brecv.h;
}
extern "C" void kkq_bwd_unpack() {
/* goes to the guard slice of the 3D arrays */
   const int n = S->nr + 2, nm = S->nmm, k = S->nz;
   F2 e2 = S->e2, b2 = S->b2;
   S->brecv.to_device((size_t) 6*n*nm);
   A1 d = S->brecv.d;
   loop("unpack_guard", 0, n, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++) for (int c = 0; c < 3; c++) {
         const size_t l = c + 6*(mm + (size_t) nm*i);
         e2(k, i, mm, c) = d(l);
         b2(k, i, mm, c) = d(l + 3);
      }
   });
}

/*--------------------------------------------------------------------*/
/* copies to the Fortran arrays, for diagnostics                      */
/*--------------------------------------------------------------------*/

extern "C" void kkq_get_f2(int id, int idx, int mm, int dim, int nplane,
                           double *f) {
/* f is one mode of a 2D array: f(dim,0:nr+1,1:nplane) */
   State &s = *S;
   F2 a;
   int c0 = 0, k0 = 0;
   switch (id) {
      case 1: a = s.e2; break;
      case 2: a = s.b2; break;
      case 3: a = s.psi2; break;
      case 4: a = s.cu2; break;
      case 5: a = s.qspe2; break;
      case 6: a = s.espe2; break;
      case 7: a = s.bspe2; break;
      case 8: a = s.vpot2; break;
      case 9: a = s.chi2; break;
      case 10: a = s.spe[idx-1].q2; break;
      case 11: a = s.laser[idx-1].a; k0 = 2; break;
      case 12: a = s.laser[idx-1].a; k0 = 2; c0 = 1; break;
      case 13: break;
      default: kkq_abort("kkq_get_f2: unknown array");
   }
   const int n = s.nr + 2;
   A3 t("tmp", nplane, n, dim);
   if (id == 13) {
      A3 q2 = s.beam[idx-1].q2;
      loop2("get_f2", 0, nplane, 0, n,
         [=] __device__ (int k, int i) { t(k, i, 0) = q2(k, i, mm); });
   }
   else {
      loop2("get_f2", 0, nplane, 0, n, [=] __device__ (int k, int i) {
            for (int c = 0; c < dim; c++) t(k, i, c) = a(k + k0, i, mm, c + c0);
         });
   }
   cuq_check(cudaMemcpy(f, t.p, t.bytes(), cudaMemcpyDeviceToHost),
             "kkq_get_f2");
   t.release();
}
