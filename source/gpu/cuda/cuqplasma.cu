/* QPAD native CUDA kernels: plasma (2D) particles                     */
/* The equations are those of source/species/part2d_class.f03.          */
/* The deposits follow the tiled scheme of the PIC skeleton codes.      */

#include "cuqpad.h"

/*--------------------------------------------------------------------*/
/* interpolation                                                      */
/*--------------------------------------------------------------------*/

struct Loc { int i; preal w0, w1, c, s; };

HD Loc locate(preal x, preal y, preal idr, int nr) {
   Loc l;
   preal r = std::sqrt(x*x + y*y);
   l.c = r > 0 ? x/r : preal(1);
   l.s = r > 0 ? y/r : preal(0);
   r *= idr;
   int n = (int) r;
   if (n > nr - 1) n = nr - 1;
   l.w1 = r - n;
   l.w0 = preal(1) - l.w1;
   l.i = n + 1;
   return l;
}

/* nc components of f, starting with c0, at a particle */
HD void gather(const F1 &f, const Loc &l, int mmax,
                                   int c0, int nc, preal *v) {
   const int i = l.i;
   for (int c = 0; c < nc; c++)
      v[c] = preal(f(i, 0, c0+c))*l.w0 + preal(f(i+1, 0, c0+c))*l.w1;
   preal pr = 1, pi = 0;
   for (int m = 1; m <= mmax; m++) {
      const preal t = pr*l.c - pi*l.s;
      pi = pr*l.s + pi*l.c;
      pr = t;
      const preal a0 = 2*pr*l.w0, a1 = 2*pr*l.w1, b0 = 2*pi*l.w0,
                  b1 = 2*pi*l.w1;
      const int re = 2*m - 1, im = 2*m;
      for (int c = 0; c < nc; c++)
         v[c] += preal(f(i, re, c0+c))*a0 + preal(f(i+1, re, c0+c))*a1
               - preal(f(i, im, c0+c))*b0 - preal(f(i+1, im, c0+c))*b1;
   }
}

HD void rotate(preal *v, preal c, preal s) {
/* cylindrical to Cartesian components */
   const preal t = v[0]*c - v[1]*s;
   v[1] = v[0]*s + v[1]*c;
   v[0] = t;
}

/* Boris step: u0 is changed to the momentum after the push.           */
/* qe1, qe2 multiply e in the two half steps, bn is the scaled b field  */
HD void cross_add(preal *r, const preal *a,
                                      const preal *b) {
   r[0] += a[1]*b[2] - a[2]*b[1];
   r[1] += a[2]*b[0] - a[0]*b[2];
   r[2] += a[0]*b[1] - a[1]*b[0];
}
HD void rotate_b(preal *u, preal *b) {
   preal v[3] = {u[0], u[1], u[2]};
   cross_add(v, u, b);
   const preal f = preal(2)/(preal(1) + b[0]*b[0] + b[1]*b[1] + b[2]*b[2]);
   for (int k = 0; k < 3; k++) b[k] *= f;
   cross_add(u, v, b);
}
HD preal sq3(const preal *u) {
   return u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
}

/*--------------------------------------------------------------------*/
/* tiled deposit                                                      */
/*--------------------------------------------------------------------*/

/* Each block takes a fixed number of particles from the sorted list,  */
/* which may cover several tiles.  This balances the load even when    */
/* the plasma electrons pile up in a few cells.                        */
/* Op::NC quantities are deposited; op(j,loc,v) returns their values   */
/* times the charge for particle j.                                    */
struct Tiles {
   F1 d;
   I1 ord, off;
   int nact, chunk, mx, ntile, nr, nmm;
};

template <class Op>
__global__ void deposit_kernel(Op op, Tiles g) {
   extern __shared__ preal a[];     /* a(i,mm,c), i = 0..mx */
   constexpr int NC = Op::NC;
   const int id = threadIdx.x, nt = blockDim.x, nmm = g.nmm;
   const int lo = blockIdx.x*g.chunk;
   const int hi = lo + g.chunk < g.nact ? lo + g.chunk : g.nact;
   const int ni = NC*nmm, na = ni*(g.mx + 1);
   /* find the tile of the first particle */
   int k0 = 0, k1 = g.ntile;
   while (k1 - k0 > 1) {
      const int k = (k0 + k1)/2;
      if (g.off(k) <= lo) k0 = k; else k1 = k;
   }
   for (int tile = k0; tile < g.ntile && g.off(tile) < hi; tile++) {
      const int ja = g.off(tile) > lo ? g.off(tile) : lo;
      const int jb = g.off(tile + 1) < hi ? g.off(tile + 1) : hi;
      if (ja >= jb) continue;
      const int i0 = tile*g.mx + 1;
      for (int l = id; l < na; l += nt) a[l] = 0;
      __syncthreads();
      for (int l = ja + id; l < jb; l += nt) {
         Loc p;
         preal v[NC];
         op(g.ord(l), p, v);
         preal *a0 = a + ni*(p.i - i0), *a1 = a0 + ni;
         for (int c = 0; c < NC; c++) {
            atomicAdd(&a0[c], v[c]*p.w0);
            atomicAdd(&a1[c], v[c]*p.w1);
         }
         preal pr = 1, pi = 0;
         for (int m = 1; 2*m < nmm; m++) {
            const preal u = pr*p.c + pi*p.s;
            pi = pi*p.c - pr*p.s;
            pr = u;
            const int re = NC*(2*m - 1), im = NC*2*m;
            for (int c = 0; c < NC; c++) {
               const preal vr = v[c]*pr, vi = v[c]*pi;
               atomicAdd(&a0[re + c], vr*p.w0);
               atomicAdd(&a0[im + c], vi*p.w0);
               atomicAdd(&a1[re + c], vr*p.w1);
               atomicAdd(&a1[im + c], vi*p.w1);
            }
         }
      }
      __syncthreads();
      /* add to the global array: neighbors share a point, and a tile  */
      /* may be split between blocks                                   */
      for (int l = id; l < na; l += nt) {
         const int i = i0 + l/ni;
         const qreal v = a[l];
         if (i <= g.nr + 1 && v != 0.0)
            atomicAdd(&g.d(i, l%ni/NC, l%NC), v);
      }
      __syncthreads();
   }
}

template <class Op>
static void deposit(const char *name, const Species &s, const Op &op,
                    const F1 &d) {
   set_zero(d);
   if (s.nact == 0) return;
   const Tiles g = {d, s.ord, s.off, s.nact, S->chunk, S->mx, S->ntile, S->nr,
                    S->nmm};
   const size_t nb = (size_t) (S->mx + 1)*S->nmm*Op::NC*sizeof(preal);
   if (nb > max_shared)
      kkq_abort("a tile does not fit in shared memory: reduce gpu_tile");
   CUQ_LAUNCH(name, (s.nact + S->chunk - 1)/S->chunk, 128, nb, deposit_kernel,
              op, g);
}

struct OpCharge {
   static constexpr int NC = 1;
   Part p;
   preal idr;
   int nr;
   HD void operator()(int j, Loc &l, preal *v) const {
      l = locate(p(j, PX), p(j, PY), idr, nr);
      v[0] = p(j, PQ);
   }
};

/* plasma susceptibility */
struct OpChi {
   static constexpr int NC = 1;
   Part p;
   preal idr, qbm;
   int nr;
   HD void operator()(int j, Loc &l, preal *v) const {
      l = locate(p(j, PX), p(j, PY), idr, nr);
      v[0] = -qbm*p(j, PQ)/(preal(1) - qbm*p(j, PPSI));
   }
};

/* predicts the momentum and deposits cu(3), dcu(2), amu(3).           */
/* ROBUST: 1+psi from gamma - pz; PGC: with laser                       */
template <bool ROBUST, bool PGC> struct OpAmjd {
   static constexpr int NC = 8;
   Part p;
   F1 e, b, a;
   preal idr, qbm, qtmh, idt;
   int nr, mmax;
   HD void operator()(int j, Loc &l, preal *v) const {
      const preal one = 1, half = 0.5;
      preal ep[3], bp[3], w[3], u0[3], u[3], la[8], gc = 0;
      l = locate(p(j, PX), p(j, PY), idr, nr);
      gather(e, l, mmax, 0, 3, ep);
      gather(b, l, mmax, 0, 3, bp);
      /* wake field */
      w[0] = ep[0] - bp[1];
      w[1] = ep[1] + bp[0];
      w[2] = ep[2];
      /* momentum in cylindrical components */
      u0[0] = p(j, PPX)*l.c + p(j, PPY)*l.s;
      u0[1] = p(j, PPY)*l.c - p(j, PPX)*l.s;
      u0[2] = p(j, PPZ);
      if constexpr (PGC) {
         gather(a, l, mmax, 0, 8, la);
         gc = half*qbm*qbm*(la[0]*la[0] + la[1]*la[1]);
      }
      preal gam = std::sqrt(one + sq3(u0) + gc);
      if constexpr (PGC) {
         /* ponderomotive force */
         const preal f = half*qbm/gam;
         ep[0] -= f*(la[0]*la[2] + la[1]*la[5]);
         ep[1] -= f*(la[0]*la[3] + la[1]*la[6]);
         ep[2] += f*(la[0]*la[4] + la[1]*la[7]);
      }
      preal qb = 0;
      if constexpr (!ROBUST) qb = qtmh/(one - qbm*p(j, PPSI));
      preal qe = ROBUST ? qtmh*gam/(gam - u0[2]) : qb*gam;
      for (int k = 0; k < 3; k++) u[k] = u0[k] + ep[k]*qe;
      if constexpr (ROBUST) {
         if constexpr (!PGC) {
            /* the plain robust pusher uses the same factor in both halves */
            const preal g1 = std::sqrt(one + sq3(u));
            qb = qtmh/(g1 - u[2]);
         }
         else {
            const preal g1 = std::sqrt(one + sq3(u) + gc);
            qb = qtmh/(g1 - u[2]);
         }
      }
      for (int k = 0; k < 3; k++) bp[k] *= qb;
      rotate_b(u, bp);
      if constexpr (!ROBUST || PGC) {
         gam = std::sqrt(one + sq3(u) + gc);
         qe = ROBUST ? qtmh*gam/(gam - u[2]) : qb*gam;
      }
      for (int k = 0; k < 3; k++) u[k] += ep[k]*qe;
      /* time-centered values */
      preal du0 = idt*(u[0] - u0[0]), du1 = idt*(u[1] - u0[1]);
      for (int k = 0; k < 3; k++) u[k] = half*(u[k] + u0[k]);
      gam = std::sqrt(one + sq3(u) + gc);
      p(j, PGAM) = gam;
      preal ipsi;
      if constexpr (ROBUST) {
         ipsi = one/(gam - u[2]);
         p(j, PPSI) = (one - (gam - u[2]))/qbm;
      }
      else ipsi = one/(one - qbm*p(j, PPSI));
      const preal dpsi = qbm*(w[2] - (w[0]*u[0] + w[1]*u[1])*ipsi);
      du0 += u[0]*dpsi*ipsi;
      du1 += u[1]*dpsi*ipsi;
      const preal q = p(j, PQ)*ipsi;
      v[0] = q*u[0]; v[1] = q*u[1]; v[2] = q*u[2];
      v[3] = q*du0;  v[4] = q*du1;
      v[5] = q*u[0]*u[0]*ipsi;
      v[6] = q*u[0]*u[1]*ipsi;
      v[7] = q*u[1]*u[1]*ipsi;
   }
};

static void normalize_charge(const F1 &q, qreal axis) {
/* divide by r; axis multiplies the m = 0 value on the axis */
   const int nm = S->nmm;
   loop("norm_q", 0, S->nr + 2, [=] __device__ (int i) {
      const qreal ir = i > 1 ? 1.0/(i - 1) : 0.0;
      for (int mm = 0; mm < nm; mm++)
         q(i, mm, 0) = i > 1 ? q(i, mm, 0)*ir
                             : ((i == 1 && mm == 0) ? axis*q(1, 0, 0) : 0.0);
   });
}

static void deposit_q(Species &s) {
   OpCharge op = {s.p, preal(1.0/S->dr), S->nr};
   deposit("deposit_q", s, op, s.q);
   normalize_charge(s.q, 8.0);
}

extern "C" void kkq_deposit_q() {
/* charge (rho - jz) of all species, with the neutralizing background */
   State &g = *S;
   const int nm = g.nmm;
   F1 qs = g.qspe;
   set_zero(qs);
   for (auto &s : g.spe) {
      deposit_q(s);
      smooth_f1(s.q, s.smooth, 0);
      F1 q = s.q, qn = s.qn;
      loop("add_q", 0, g.nr + 2, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++)
            qs(i, mm, 0) += q(i, mm, 0) + qn(i, mm, 0);
      });
   }
}

extern "C" void kkq_deposit_amj() {
/* current, acceleration and momentum flux of all species */
   State &g = *S;
   const int nr = g.nr, nm = g.nmm;
   F1 cu = g.cu, acu = g.acu, amu = g.amu;
   bool first = true;
   if (g.spe.empty()) {
      set_zero(cu);
      set_zero(acu);
      set_zero(amu);
   }
   for (auto &s : g.spe) {
      const preal idr = 1.0/g.dr, qbm = s.qbm, qtmh = 0.5*s.qbm*g.dxi,
                  idt = 1.0/g.dxi;
      if (s.push == PUSH_STD) {
         OpAmjd<false, false> op = {s.p, g.e, g.b, g.l1, idr, qbm, qtmh, idt,
                                    nr, g.mmax};
         deposit("deposit_amj", s, op, s.d);
      }
      else if (s.push == PUSH_ROBUST) {
         OpAmjd<true, false> op = {s.p, g.e, g.b, g.l1, idr, qbm, qtmh, idt,
                                   nr, g.mmax};
         deposit("deposit_amj", s, op, s.d);
      }
      else if (s.push == PUSH_STD_PGC) {
         OpAmjd<false, true> op = {s.p, g.e, g.b, g.l1, idr, qbm, qtmh, idt,
                                   nr, g.mmax};
         deposit("deposit_amj", s, op, s.d);
      }
      else {
         OpAmjd<true, true> op = {s.p, g.e, g.b, g.l1, idr, qbm, qtmh, idt,
                                  nr, g.mmax};
         deposit("deposit_amj", s, op, s.d);
      }
      F1 d = s.d;
      const int nsm = s.smooth;
      const bool sum = nsm == 0;
      /* divide by r, with the on-axis conditions of each mode */
      loop("norm_amj", 0, nr + 2, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++) {
            const int m = mode_of(mm);
            for (int c = 0; c < 8; c++) {
               qreal f = 0.0;
               if (i > 1) f = 1.0/(i - 1);
               else if (i == 1) {
                  if (m == 0) f = c == 2 ? 8.0 : 0.0;
                  else if (m == 1) f = (c < 5 && c != 2) ? 8.0 : 0.0;
                  else if (m == 2) f = c > 4 ? 8.0 : 0.0;
               }
               d(i, mm, c) *= f;
            }
            if (!sum) continue;
            for (int c = 0; c < 3; c++) {
               cu(i, mm, c) = d(i, mm, c) + (first ? 0.0 : cu(i, mm, c));
               amu(i, mm, c) = d(i, mm, c + 5) + (first ? 0.0 : amu(i, mm, c));
            }
            for (int c = 0; c < 2; c++)
               acu(i, mm, c) = d(i, mm, c + 3) + (first ? 0.0 : acu(i, mm, c));
         }
      });
      if (!sum) {
         smooth_f1(d, nsm, 1);
         loop("sum_amj", 0, nr + 2, [=] __device__ (int i) {
            for (int mm = 0; mm < nm; mm++) {
               for (int c = 0; c < 3; c++) {
                  cu(i, mm, c) = d(i, mm, c) + (first ? 0.0 : cu(i, mm, c));
                  amu(i, mm, c) = d(i, mm, c + 5)
                                + (first ? 0.0 : amu(i, mm, c));
               }
               for (int c = 0; c < 2; c++)
                  acu(i, mm, c) = d(i, mm, c + 3)
                                + (first ? 0.0 : acu(i, mm, c));
            }
         });
      }
      first = false;
   }
}

extern "C" void kkq_deposit_chi(int j) {
/* plasma susceptibility on slice j, only needed with a laser */
   State &g = *S;
   if (g.laser.empty()) return;
   const int nm = g.nmm, k = j - 1;
   F2 chi = g.chi2;
   bool first = true;
   for (auto &s : g.spe) {
      OpChi op = {s.p, preal(1.0/g.dr), preal(s.qbm), g.nr};
      deposit("deposit_chi", s, op, s.x);
      normalize_charge(s.x, s.ax_corr);
      F1 x = s.x;
      loop("add_chi", 0, g.nr + 2, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++)
            chi(k, i, mm, 0) = x(i, mm, 0) + (first ? 0.0 : chi(k, i, mm, 0));
      });
      first = false;
   }
}

/*--------------------------------------------------------------------*/
/* sorting into tiles                                                 */
/*--------------------------------------------------------------------*/

__global__ void prefix_sum_kernel(I1 a, int n, int *total) {
/* one block: each thread takes a piece of the list */
   extern __shared__ int s[];       /* two arrays of nt */
   const int id = threadIdx.x, nt = blockDim.x, m = (n + nt - 1)/nt;
   const int lo = id*m < n ? id*m : n, hi = lo + m < n ? lo + m : n;
   int *u = s, *v = s + nt, sum = 0;
   for (int i = lo; i < hi; i++) sum += a(i);
   u[id] = sum;
   __syncthreads();
   for (int l = 1; l < nt; l *= 2) {
      v[id] = u[id] + (id >= l ? u[id - l] : 0);
      __syncthreads();
      int *t = u;
      u = v;
      v = t;
   }
   int k = u[id] - sum;             /* the sum of the pieces before */
   for (int i = lo; i < hi; i++) {
      const int l = a(i);
      a(i) = k;
      k += l;
   }
   if (id == nt - 1) *total = u[id];
}

void prefix_sum(const I1 &a, int n, int slot) {
   const int nt = 128;
   CUQ_LAUNCH("prefix_sum", 1, nt, 2*nt*sizeof(int), prefix_sum_kernel, a, n,
              S->count + slot);
}

void sort_species(Species &s) {
/* counting sort of an index list; particles outside the box go last   */
   State &g = *S;
   const int np = s.npp, nt = g.ntile, mx = g.mx, nr = g.nr;
   const preal idr = 1.0/g.dr;
   Part p = s.p;
   I1 key = s.key, ord = s.ord, off = s.off, pos = s.pos;
   set_zero(off);
   loop("sort_count", 0, np, [=] __device__ (int j) {
      const preal r = std::sqrt(p(j, PX)*p(j, PX) + p(j, PY)*p(j, PY))*idr;
      /* written so that NaN also counts as outside */
      const int k = r < preal(nr) ? (int) r/mx : nt;
      key(j) = k;
      atomicAdd(&off(k), 1);
   });
   prefix_sum(off, nt + 1, 0);
   int *nact = g.count + 4;
   loop("sort_copy", 0, nt + 1, [=] __device__ (int k) {
      pos(k) = off(k);
      if (k == nt) *nact = off(k);
   });
   loop("sort_place", 0, np, [=] __device__ (int j) {
      ord(atomicAdd(&pos(key(j)), 1)) = j;
   });
   kkq_fence();
   s.nact = *nact;
   /* from time to time, put the particles themselves in this order */
   if (++s.nsort >= g.reorder) {
      const int n = s.nact;
      Part q = s.ptmp;
      loop("reorder", 0, n, [=] __device__ (int l) {
         const int j = ord(l);
         for (int c = 0; c < NPCOL; c++) q(l, c) = p(j, c);
      });
      loop("reorder_id", 0, n, [=] __device__ (int l) {
         ord(l) = l;
      });
      s.ptmp = p;
      s.p = q;
      s.npp = n;
      s.nsort = 0;
   }
}

/*--------------------------------------------------------------------*/
/* push                                                               */
/*--------------------------------------------------------------------*/

extern "C" void kkq_interp_psi() {
/* psi at the particles, for the standard pushers */
   State &g = *S;
   const int nr = g.nr, mmax = g.mmax;
   const preal idr = 1.0/g.dr;
   F1 psi = g.psi;
   for (auto &s : g.spe) {
      if (s.push != PUSH_STD && s.push != PUSH_STD_PGC) continue;
      Part p = s.p;
      I1 ord = s.ord;
      loop("interp_psi", 0, s.nact, [=] __device__ (int l) {
         const int j = ord(l);
         const Loc c = locate(p(j, PX), p(j, PY), idr, nr);
         preal v[1];
         gather(psi, c, mmax, 0, 1, v);
         p(j, PPSI) = v[0];
      });
   }
}

template <bool ROBUST, bool PGC>
static void push(Species &s) {
   State &g = *S;
   const int nr = g.nr, mmax = g.mmax;
   const preal idr = 1.0/g.dr, dt = g.dxi, qbm = s.qbm, qtmh = 0.5*s.qbm*g.dxi;
   Part p = s.p;
   I1 ord = s.ord;
   F1 e = g.e, b = g.b, a = g.l1;
   loop("push_2d", 0, s.nact, [=] __device__ (int l) {
      const preal one = 1;
      const int j = ord(l);
      preal ep[3], bp[3], la[8] = {0}, gc = 0, u[3];
      const Loc c = locate(p(j, PX), p(j, PY), idr, nr);
      gather(e, c, mmax, 0, 3, ep);
      gather(b, c, mmax, 0, 3, bp);
      rotate(ep, c.c, c.s);
      rotate(bp, c.c, c.s);
      if (PGC) {
         gather(a, c, mmax, 0, 8, la);
         rotate(la + 2, c.c, c.s);
         rotate(la + 5, c.c, c.s);
         gc = preal(0.5)*qbm*qbm*(la[0]*la[0] + la[1]*la[1]);
         const preal f = preal(0.5)*qbm/p(j, PGAM);
         ep[0] -= f*(la[0]*la[2] + la[1]*la[5]);
         ep[1] -= f*(la[0]*la[3] + la[1]*la[6]);
         ep[2] += f*(la[0]*la[4] + la[1]*la[7]);
      }
      for (int k = 0; k < 3; k++) u[k] = p(j, PPX + k);
      preal qb, qe;
      if (ROBUST && !PGC) {
         const preal gam = std::sqrt(one + sq3(u));
         qb = qtmh/(gam - u[2]);
         qe = qb*gam;
      }
      else {
         qb = qtmh/(one - qbm*p(j, PPSI));
         qe = qb*p(j, PGAM);
      }
      for (int k = 0; k < 3; k++) {
         ep[k] *= qe;
         bp[k] *= qb;
         u[k] += ep[k];
      }
      rotate_b(u, bp);
      for (int k = 0; k < 3; k++) {
         u[k] += ep[k];
         p(j, PPX + k) = u[k];
      }
      if (PGC) {
         /* laser field at the new slice */
         const preal h = preal(0.5)*qbm*qbm, q = preal(0.25);
         preal t = la[4]*dt;
         gc += h*(la[0] + q*t)*t;
         t = la[7]*dt;
         gc += h*(la[1] + q*t)*t;
      }
      const preal gam = std::sqrt(one + sq3(u) + gc);
      p(j, PGAM) = gam;
      const preal dtc = dt/(gam - u[2]);
      p(j, PX) += u[0]*dtc;
      p(j, PY) += u[1]*dtc;
   });
}

extern "C" void kkq_push_plasma() {
/* advance to the next slice, drop lost particles and sort again */
   for (auto &s : S->spe) {
      if (s.push == PUSH_STD) push<false, false>(s);
      else if (s.push == PUSH_ROBUST) push<true, false>(s);
      else if (s.push == PUSH_STD_PGC) push<false, true>(s);
      else push<true, true>(s);
      sort_species(s);
   }
}

/*--------------------------------------------------------------------*/
/* setup and transfers                                                */
/*--------------------------------------------------------------------*/

static void size_species(Species &s, int n) {
   if (n <= (int) s.p.extent(0)) return;
   s.p.release();
   s.ptmp.release();
   s.key.release();
   s.ord.release();
   s.p = Part("p2d", n, (int) NPCOL);
   s.ptmp = Part("p2dt", n, (int) NPCOL);
   s.key = I1("key", n);
   s.ord = I1("ord", n);
}

extern "C" void kkq_spe_setup(int is, double qbm, int push, int smooth,
                              double ax_corr, int neutral, int npmax) {
   State &g = *S;
   Species &s = g.spe[is-1];
   const int n = g.nr + 2, nm = g.nmm;
   s.qbm = qbm; s.push = push; s.smooth = smooth; s.ax_corr = ax_corr;
   s.neutral = neutral; s.npp = 0; s.nact = 0; s.nsort = 0;
   if ((push == PUSH_STD_PGC || push == PUSH_ROBUST_PGC) && g.laser.empty() &&
       !g.l1.p)
      g.l1 = F1("l1", n, nm, 8);
   size_species(s, npmax);
   s.off = I1("off", g.ntile + 1);
   s.pos = I1("pos", g.ntile + 1);
   s.q = F1("q", n, nm, 1);
   s.qn = F1("qn", n, nm, 1);
   s.d = F1("d", n, nm, 8);
   if (!g.laser.empty()) s.x = F1("x", n, nm, 1);
   s.q2 = F2("q2", g.nz + 1, n, nm, 1);
}

extern "C" void kkq_spe_put(int is, int npp, const double *x, const double *pp,
                            const double *gam, const double *psi,
                            const double *q) {
/* new particles from the Fortran arrays; also sets the background */
   State &g = *S;
   Species &s = g.spe[is-1];
   size_species(s, npp + npp/4);
   s.io.need((size_t) npp*NPCOL + 1);
   qreal *h = s.io.h;
   const size_t n = npp;
   for (size_t j = 0; j < n; j++) {
      h[j + n*PX] = x[2*j];       h[j + n*PY] = x[2*j + 1];
      h[j + n*PPX] = pp[3*j];     h[j + n*PPY] = pp[3*j + 1];
      h[j + n*PPZ] = pp[3*j + 2]; h[j + n*PGAM] = gam[j];
      h[j + n*PPSI] = psi[j];     h[j + n*PQ] = q[j];
   }
   s.io.to_device(n*NPCOL);
   A1 d = s.io.d;
   Part p = s.p;
   loop("put_2d", 0, npp, [=] __device__ (int j) {
      for (int c = 0; c < NPCOL; c++) p(j, c) = d(j + n*c);
   });
   s.npp = npp;
   s.nsort = g.reorder;    /* put them in tile order right away */
   sort_species(s);
   if (s.neutral) {
      const int nm = g.nmm;
      F1 qn = s.qn, qq = s.q;
      deposit_q(s);
      loop("background", 0, g.nr + 2, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++) qn(i, mm, 0) = -qq(i, mm, 0);
      });
   }
}

/* all particles of a species in compact form.  With bg, they are       */
/* followed by the neutralizing background: it must be the one of the    */
/* plasma that the first stage started with.  If every stage made its    */
/* own from different random numbers, plasma and background would not    */
/* cancel in the m > 0 modes                                             */
static double *pack_species(Species &s, Buffer &b, bool bg, int *count) {
   const int n = s.nact, ni = S->nr + 2, nm = S->nmm;
   const int nb = bg ? ni*nm : 0;
   b.need((size_t) n*NPCOL + nb + 1);
   A1 d = b.d;
   Part p = s.p;
   I1 ord = s.ord;
   loop("pack_2d", 0, n, [=] __device__ (int l) {
      const int j = ord(l);
      for (int c = 0; c < NPCOL; c++) d(l + (size_t) n*c) = p(j, c);
   });
   if (bg) {
      F1 qn = s.qn;
      loop("pack_bg", 0, ni, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++)
            d((size_t) n*NPCOL + mm + nm*i) = qn(i, mm, 0);
      });
   }
   b.to_host((size_t) n*NPCOL + nb);
   *count = n*NPCOL + nb;
   return b.h;
}
extern "C" double *kkq_spe_pack(int is, int *count) {
   Species &s = S->spe[is-1];
   return pack_species(s, s.send, true, count);
}
extern "C" double *kkq_spe_recvbuf(int is, int count) {
   Species &s = S->spe[is-1];
   s.recv.need((size_t) count + 1);
   return s.recv.h;
}
extern "C" void kkq_spe_unpack(int is, int count, int use_bg) {
   Species &s = S->spe[is-1];
   const int ni = S->nr + 2, nm = S->nmm, n = (count - ni*nm)/NPCOL;
   size_species(s, n);
   s.recv.to_device(count);
   A1 d = s.recv.d;
   Part p = s.p;
   loop("unpack_2d", 0, n, [=] __device__ (int j) {
      for (int c = 0; c < NPCOL; c++) p(j, c) = d(j + (size_t) n*c);
   });
   if (use_bg) {
      F1 qn = s.qn;
      loop("unpack_bg", 0, ni, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++)
            qn(i, mm, 0) = d((size_t) n*NPCOL + mm + nm*i);
      });
   }
   s.npp = n;
   s.nsort = 0;
   sort_species(s);
}

/* copy to the Fortran arrays, for diagnostics */
extern "C" int kkq_spe_count(int is) { return S->spe[is-1].nact; }
extern "C" void kkq_spe_get(int is, double *x, double *pp, double *gam,
                            double *psi, double *q) {
   int count;
   Species &s = S->spe[is-1];
   const double *h = pack_species(s, s.io, false, &count);
   const size_t n = s.nact;
   for (size_t j = 0; j < n; j++) {
      x[2*j] = h[j + n*PX];       x[2*j + 1] = h[j + n*PY];
      pp[3*j] = h[j + n*PPX];     pp[3*j + 1] = h[j + n*PPY];
      pp[3*j + 2] = h[j + n*PPZ]; gam[j] = h[j + n*PGAM];
      psi[j] = h[j + n*PPSI];     q[j] = h[j + n*PQ];
   }
}
