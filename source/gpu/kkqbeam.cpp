/* QPAD GPU kernels: beam (3D) particles                                */
/* The equations are those of source/beam/part3d_class.f03.             */
/* Beams are pushed and deposited once per 3D step, so the deposit      */
/* simply uses atomic updates.                                          */

#include "kkqpad.h"

static void size_beam(Beam &b, int n) {
/* grow the arrays, keeping the particles */
   if (n <= (int) b.p.extent(0)) return;
   const int np = b.npp, nc = b.ncol;
   DPart q("p3d", n, nc), p = b.p;
   if (np > 0) {
      Kokkos::parallel_for("grow_3d", Range(0, np), KOKKOS_LAMBDA(int j) {
         for (int c = 0; c < nc; c++) q(j, c) = p(j, c);
      });
      Kokkos::fence();
   }
   b.p = q;
   b.ptmp = DPart();
   b.ptmp = DPart("p3dt", n, nc);
}

extern "C" void kkq_beam_setup(int ib, double qbm, double dt, int push,
                               int evol, int spin, double amm, double edge_r,
                               double edge_z, double zlo, double zhi) {
   State &g = *S;
   Beam &b = g.beam[ib-1];
   b.qbm = qbm; b.dt = dt; b.push = push; b.evol = evol; b.spin = spin;
   b.amm = amm; b.edge_r = edge_r; b.edge_z = edge_z;
   b.zlo = zlo; b.zhi = zhi;
   b.ncol = spin ? 10 : 7;
   b.npp = 0;
   b.q2 = Kokkos::View<qreal ***, LR, Mem>("qb2", g.nz + 1, g.nr + 2, g.nmm);
}

extern "C" void kkq_beam_put(int ib, int npp, const double *x, const double *pp,
                             const double *q, const double *sp) {
   Beam &b = S->beam[ib-1];
   const size_t n = npp;
   const int nc = b.ncol;
   b.npp = 0;
   size_beam(b, npp + npp/8 + 16);
   b.io.need(n*nc + 1);
   auto h = b.io.h;
   for (size_t j = 0; j < n; j++) {
      for (int c = 0; c < 3; c++) {
         h(j + n*(BX + c)) = x[3*j + c];
         h(j + n*(BPX + c)) = pp[3*j + c];
         if (b.spin) h(j + n*(BSX + c)) = sp[3*j + c];
      }
      h(j + n*BQ) = q[j];
   }
   b.io.to_device(n*nc);
   A1 d = b.io.d;
   DPart p = b.p;
   Kokkos::parallel_for("put_3d", Range(0, npp), KOKKOS_LAMBDA(int j) {
      for (int c = 0; c < nc; c++) p(j, c) = d(j + n*c);
   });
   b.npp = npp;
}

extern "C" int kkq_beam_count(int ib) { return S->beam[ib-1].npp; }

extern "C" void kkq_beam_get(int ib, double *x, double *pp, double *q,
                             double *sp) {
   Beam &b = S->beam[ib-1];
   const size_t n = b.npp;
   const int nc = b.ncol;
   b.io.need(n*nc + 1);
   A1 d = b.io.d;
   DPart p = b.p;
   Kokkos::parallel_for("get_3d", Range(0, b.npp), KOKKOS_LAMBDA(int j) {
      for (int c = 0; c < nc; c++) d(j + n*c) = p(j, c);
   });
   b.io.to_host(n*nc);
   auto h = b.io.h;
   for (size_t j = 0; j < n; j++) {
      for (int c = 0; c < 3; c++) {
         x[3*j + c] = h(j + n*(BX + c));
         pp[3*j + c] = h(j + n*(BPX + c));
         if (b.spin) sp[3*j + c] = h(j + n*(BSX + c));
      }
      q[j] = h(j + n*BQ);
   }
}

/*--------------------------------------------------------------------*/
/* charge deposit                                                     */
/*--------------------------------------------------------------------*/

extern "C" void kkq_beam_deposit(int ib) {
/* raw deposit, before the division by r */
   State &g = *S;
   Beam &b = g.beam[ib-1];
   const qreal idr = 1.0/g.dr, idz = 1.0/g.dxi;
   const int nr = g.nr, nz = g.nz, noff = g.noff2, mmax = g.mmax;
   DPart p = b.p;
   auto q2 = b.q2;
   if (ib == 1) Kokkos::deep_copy(g.qbeam2, 0.0);
   Kokkos::deep_copy(q2, 0.0);
   Kokkos::parallel_for("deposit_3d", Range(0, b.npp), KOKKOS_LAMBDA(int j) {
      const qreal x = p(j, BX), y = p(j, BY);
      qreal r = Kokkos::sqrt(x*x + y*y);
      const qreal cc = r > 0.0 ? x/r : 1.0, ss = r > 0.0 ? y/r : 0.0;
      r *= idr;
      const qreal z = p(j, BZ)*idz;
      const int n = (int) r, m0 = (int) Kokkos::floor(z), k = m0 - noff;
      if (n > nr - 1 || k < 0 || k > nz - 1) return;
      const qreal wr[2] = {1.0 - (r - n), r - n};
      const qreal wz[2] = {1.0 - (z - m0), z - m0};
      qreal pr = p(j, BQ), pi = 0.0;
      for (int m = 0; m <= mmax; m++) {
         if (m > 0) {
            const qreal t = pr*cc + pi*ss;
            pi = pi*cc - pr*ss;
            pr = t;
         }
         for (int kk = 0; kk < 2; kk++) for (int i = 0; i < 2; i++) {
            const qreal w = wr[i]*wz[kk];
            const int mm = m == 0 ? 0 : 2*m - 1;
            Kokkos::atomic_add(&q2(k + kk, n + 1 + i, mm), w*pr);
            if (m > 0) Kokkos::atomic_add(&q2(k + kk, n + 1 + i, mm + 1), w*pi);
         }
      }
   });
}

/* pipeline message: raw charge on the guard slice */
extern "C" double *kkq_beamq_pack(int ib, int *n) {
   State &g = *S;
   Beam &b = g.beam[ib-1];
   const int ni = g.nr + 2, nm = g.nmm, k = g.nz;
   *n = ni*nm;
   b.qsend.need(*n);
   A1 d = b.qsend.d;
   auto q2 = b.q2;
   Kokkos::parallel_for("pack_qb", Range(0, ni), KOKKOS_LAMBDA(int i) {
      for (int mm = 0; mm < nm; mm++) d(mm + nm*i) = q2(k, i, mm);
   });
   b.qsend.to_host(*n);
   return b.qsend.h.data();
}
extern "C" double *kkq_beamq_recvbuf(int ib, int *n) {
   *n = (S->nr + 2)*S->nmm;
   S->beam[ib-1].qrecv.need(*n);
   return S->beam[ib-1].qrecv.h.data();
}
extern "C" void kkq_beamq_unpack(int ib) {
   State &g = *S;
   Beam &b = g.beam[ib-1];
   const int ni = g.nr + 2, nm = g.nmm;
   b.qrecv.to_device((size_t) ni*nm);
   A1 d = b.qrecv.d;
   auto q2 = b.q2;
   Kokkos::parallel_for("unpack_qb", Range(0, ni), KOKKOS_LAMBDA(int i) {
      for (int mm = 0; mm < nm; mm++) q2(0, i, mm) += d(mm + nm*i);
   });
}

extern "C" void kkq_beamq_finish(int ib) {
/* divide by r and add to the total beam charge.  The guard slice is   */
/* left alone, the next stage takes care of it                         */
   State &g = *S;
   const int nr = g.nr, nz = g.nz, nm = g.nmm;
   auto q2 = g.beam[ib-1].q2, qt = g.qbeam2;
   Kokkos::parallel_for("norm_qb",
      Kokkos::MDRangePolicy<Exec, Kokkos::Rank<2>>({0, 0}, {nz + 1, nr + 2}),
      KOKKOS_LAMBDA(int k, int i) {
         for (int mm = 0; mm < nm; mm++) {
            if (k < nz) {
               if (i > 1) q2(k, i, mm) /= i - 1;
               else q2(k, i, mm) = (i == 1 && mm == 0) ? 8.0*q2(k, 1, 0) : 0.0;
            }
            qt(k, i, mm) += q2(k, i, mm);
         }
      });
}

/*--------------------------------------------------------------------*/
/* push                                                               */
/*--------------------------------------------------------------------*/

KOKKOS_INLINE_FUNCTION void gather3d(const F2 &f, int n, int k, const qreal *w,
                                     qreal cc, qreal ss, int mmax, qreal *v) {
   for (int c = 0; c < 3; c++)
      v[c] = f(k, n, 0, c)*w[0] + f(k, n+1, 0, c)*w[1]
           + f(k+1, n, 0, c)*w[2] + f(k+1, n+1, 0, c)*w[3];
   qreal pr = 1.0, pi = 0.0;
   for (int m = 1; m <= mmax; m++) {
      const qreal t = pr*cc - pi*ss;
      pi = pr*ss + pi*cc;
      pr = t;
      const int re = 2*m - 1, im = 2*m;
      for (int c = 0; c < 3; c++) {
         v[c] += 2.0*pr*(f(k, n, re, c)*w[0] + f(k, n+1, re, c)*w[1]
                       + f(k+1, n, re, c)*w[2] + f(k+1, n+1, re, c)*w[3]);
         v[c] -= 2.0*pi*(f(k, n, im, c)*w[0] + f(k, n+1, im, c)*w[1]
                       + f(k+1, n, im, c)*w[2] + f(k+1, n+1, im, c)*w[3]);
      }
   }
   const qreal t = v[0]*cc - v[1]*ss;
   v[1] = v[0]*ss + v[1]*cc;
   v[0] = t;
}

KOKKOS_INLINE_FUNCTION void cross_add(qreal *r, const qreal *a,
                                      const qreal *b) {
   r[0] += a[1]*b[2] - a[2]*b[1];
   r[1] += a[2]*b[0] - a[0]*b[2];
   r[2] += a[0]*b[1] - a[1]*b[0];
}

KOKKOS_INLINE_FUNCTION void push_spin(qreal *s, const qreal *ep,
                                      const qreal *bp, const qreal *pold,
                                      const qreal *pnew, qreal gam, qreal a) {
   qreal v[3], om[3], st[3], ve[3] = {0.0, 0.0, 0.0}, vb = 0.0;
   for (int c = 0; c < 3; c++) {
      v[c] = 0.5*(pold[c] + pnew[c])/gam;
      om[c] = (a + 1.0/gam)*bp[c]*gam;
      vb += v[c]*bp[c];
   }
   cross_add(ve, v, ep);
   const qreal f1 = -(a + 1.0/(1.0 + gam)), f2 = -a*gam*gam/(1.0 + gam)*vb;
   for (int c = 0; c < 3; c++) om[c] += f1*ve[c] + f2*v[c];
   for (int c = 0; c < 3; c++) st[c] = s[c];
   cross_add(st, s, om);
   const qreal f = 2.0/(1.0 + om[0]*om[0] + om[1]*om[1] + om[2]*om[2]);
   for (int c = 0; c < 3; c++) om[c] *= f;
   cross_add(s, st, om);
}

extern "C" void kkq_beam_push(int ib) {
   State &g = *S;
   Beam &b = g.beam[ib-1];
   const qreal idr = 1.0/g.dr, idz = 1.0/g.dxi, dt = b.dt,
               qtmh = 0.5*b.qbm*b.dt, amm = b.amm;
   const int nr = g.nr, nz = g.nz, noff = g.noff2, mmax = g.mmax;
   const bool boris = b.push == 2, spin = b.spin;
   DPart p = b.p;
   F2 e2 = g.e2, b2 = g.b2;
   Kokkos::parallel_for("push_3d", Range(0, b.npp), KOKKOS_LAMBDA(int j) {
      const qreal x = p(j, BX), y = p(j, BY);
      qreal r = Kokkos::sqrt(x*x + y*y);
      const qreal cc = r > 0.0 ? x/r : 1.0, ss = r > 0.0 ? y/r : 0.0;
      r *= idr;
      const qreal z = p(j, BZ)*idz;
      int n = (int) r, m0 = (int) z;
      if (n > nr - 1) n = nr - 1;
      int k = m0 - noff;
      if (k < 0) k = 0;
      if (k > nz - 1) k = nz - 1;
      const qreal wr = r - n, wz = z - m0;
      const qreal w[4] = {(1.0 - wr)*(1.0 - wz), wr*(1.0 - wz), (1.0 - wr)*wz,
                          wr*wz};
      qreal ep[3], bp[3], pold[3], u[3], s[3] = {0.0, 0.0, 0.0};
      gather3d(e2, n + 1, k, w, cc, ss, mmax, ep);
      gather3d(b2, n + 1, k, w, cc, ss, mmax, bp);
      for (int c = 0; c < 3; c++) {
         pold[c] = p(j, BPX + c);
         ep[c] *= qtmh;
         bp[c] *= qtmh;
         if (spin) s[c] = p(j, BSX + c);
      }
      if (boris) {
         for (int c = 0; c < 3; c++) u[c] = pold[c] + ep[c];
         const qreal gam = Kokkos::sqrt(1.0 + u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
         for (int c = 0; c < 3; c++) bp[c] /= gam;
         if (spin) push_spin(s, ep, bp, pold, pold, gam, amm);
         qreal v[3] = {u[0], u[1], u[2]};
         cross_add(v, u, bp);
         const qreal f = 2.0/(1.0 + bp[0]*bp[0] + bp[1]*bp[1] + bp[2]*bp[2]);
         for (int c = 0; c < 3; c++) bp[c] *= f;
         cross_add(u, v, bp);
         for (int c = 0; c < 3; c++) u[c] += ep[c];
      }
      else {
         const qreal f[3] = {ep[0] - bp[1], ep[1] + bp[0], ep[2]};
         for (int c = 0; c < 3; c++) u[c] = pold[c] + f[c];
         const qreal gam = Kokkos::sqrt(1.0 + u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
         for (int c = 0; c < 3; c++) u[c] += f[c];
         if (spin) {
            for (int c = 0; c < 3; c++) bp[c] /= gam;
            push_spin(s, ep, bp, pold, u, gam, amm);
         }
      }
      const qreal dtg = dt/Kokkos::sqrt(1.0 + u[0]*u[0] + u[1]*u[1]
                                        + u[2]*u[2]);
      p(j, BX) = x + u[0]*dtg;
      p(j, BY) = y + u[1]*dtg;
      /* z is xi here */
      p(j, BZ) = p(j, BZ) - u[2]*dtg + dt;
      for (int c = 0; c < 3; c++) {
         p(j, BPX + c) = u[c];
         if (spin) p(j, BSX + c) = s[c];
      }
   });
}

/*--------------------------------------------------------------------*/
/* exchange along the pipeline                                        */
/*--------------------------------------------------------------------*/

extern "C" double *kkq_beam_recvbuf(int ib, int count) {
   Beam &b = S->beam[ib-1];
   b.recv.need((size_t) count + 1);
   return b.recv.h.data();
}

extern "C" void kkq_beam_append(int ib, int count) {
/* add the particles received from the previous stage */
   Beam &b = S->beam[ib-1];
   const int nc = b.ncol, n = count/nc, n0 = b.npp;
   if (n == 0) return;
   if (n0 + n > (int) b.p.extent(0)) size_beam(b, n0 + n + (n0 + n)/4);
   b.recv.to_device(count);
   A1 d = b.recv.d;
   DPart p = b.p;
   Kokkos::parallel_for("append_3d", Range(0, n), KOKKOS_LAMBDA(int j) {
      for (int c = 0; c < nc; c++) p(n0 + j, c) = d(j + (size_t) n*c);
   });
   b.npp = n0 + n;
}

struct Destination {
/* 0: stays, 1: next stage, 2: lost, 3: previous stage (an error) */
   DPart p;
   qreal er, ez, zlo, zhi;
   KOKKOS_INLINE_FUNCTION int operator()(int j) const {
      const qreal r = Kokkos::sqrt(p(j, BX)*p(j, BX) + p(j, BY)*p(j, BY));
      const qreal z = p(j, BZ);
      if (!(r < er) || !(z < ez)) return 2;
      if (z >= zhi) return 1;
      return z < zlo ? 3 : 0;
   }
};

extern "C" double *kkq_beam_split(int ib, int *count) {
/* drop lost particles, and take out the ones for the next stage */
   Beam &b = S->beam[ib-1];
   const int np = b.npp, nc = b.ncol;
   const double er = b.edge_r, ez = b.edge_z, zlo = b.zlo, zhi = b.zhi;
   DPart p = b.p, q = b.ptmp;
   int nstay = 0, ngo = 0, nback = 0;
   const Destination dest = {p, er, ez, zlo, zhi};
   Kokkos::parallel_reduce("count_3d", Range(0, np),
      KOKKOS_LAMBDA(int j, int &a, int &c) {
         const int k = dest(j);
         if (k == 1) a++;
         if (k == 3) c++;
      }, ngo, nback);
   if (nback > 0)
      kkq_abort("beam particles moved forward past their pipeline stage");
   b.send.need((size_t) ngo*nc + 1);
   A1 d = b.send.d;
   const int ng = ngo;
   if (ngo > 0) {
      Kokkos::parallel_scan("pack_3d", Range(0, np),
         KOKKOS_LAMBDA(int j, int &l, bool last) {
            if (dest(j) != 1) return;
            if (last)
               for (int c = 0; c < nc; c++) d(l + (size_t) ng*c) = p(j, c);
            l++;
         });
      b.send.to_host((size_t) ngo*nc);
   }
   Kokkos::parallel_scan("compact_3d", Range(0, np),
      KOKKOS_LAMBDA(int j, int &l, bool last) {
         if (dest(j) != 0) return;
         if (last) for (int c = 0; c < nc; c++) q(l, c) = p(j, c);
         l++;
      }, nstay);
   Kokkos::fence();
   b.p = q;
   b.ptmp = p;
   b.npp = nstay;
   *count = ngo*nc;
   return b.send.h.data();
}
