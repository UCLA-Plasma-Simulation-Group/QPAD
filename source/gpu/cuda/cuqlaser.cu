/* QPAD native CUDA kernels: laser envelope                            */
/* The equations are those of source/laser/field_laser_class.f03.       */

#include "cuqpad.h"

/* a(k,...) and s(k,...): slice j of the Fortran arrays is k = j + 1    */

extern "C" void kkq_laser_setup(int il, double k0, double ds, int iter) {
/* pentadiagonal matrix of the envelope equation, for the unknowns      */
/* (ar_1, ai_1, ar_2, ai_2, ...), reduced as in fpcr_penta_class        */
   State &g = *S;
   Laser &l = g.laser[il-1];
   const int nr = g.nr, n = 2*nr, nm = g.nmm;
   const double dr2 = g.dr*g.dr, dsq = 0.25*ds, w = 1.5*dr2/g.dxi,
                eps = 2.220446049250313e-16;
   l.k0 = k0; l.ds = ds; l.iter = iter;
   l.a = F2("a", g.nz + 3, nr + 2, nm, 2);
   l.s = F2("s", g.nz + 3, nr + 2, nm, 2);
   l.nstep = 0;
   while ((1 << l.nstep) < n) l.nstep++;
   l.coef = A4("lcoef", g.mmax + 1, l.nstep,
                                              n, 4);
   l.diag = A2("ldiag", g.mmax + 1, n);
   std::vector<double> hc(l.coef.size()), hd(l.diag.size());
   typedef std::vector<double> V;
   for (int m = 0; m <= g.mmax; m++) {
      V a(n), b(n), c(n), d(n), e(n), a1(n), b1(n), c1(n), d1(n), e1(n);
      for (int i = 0; i < n; i++) {
         const int j = i/2;
         const bool re = i%2 == 0;
         if (j == 0) {
            if (m == 0) {
               a[i] = re ? 0.0 : eps;
               b[i] = re ? eps : k0*dr2;
               c[i] = ds + w;
               d[i] = re ? -k0*dr2 : 0.0;
               e[i] = -ds;
            }
            else {
               a[i] = b[i] = d[i] = e[i] = eps;
               c[i] = 1.0;
            }
            continue;
         }
         a[i] = -dsq*(1.0 - 0.5/j);
         b[i] = re ? 0.0 : k0*dr2;
         c[i] = dsq*(2.0 + (double) (m*m)/((double) j*j)) + w;
         d[i] = re ? -k0*dr2 : 0.0;
         e[i] = j == nr - 1 ? 0.0 : -dsq*(1.0 + 0.5/j);
      }
      for (int s = 0; s < l.nstep; s++) {
         const int st = 1 << s;
         auto at = [&](const V &v, int i, double out) {
            return i >= 0 && i < n ? v[i] : out;
         };
         for (int i = 0; i < n; i++) {
            const int m1 = i - st, m2 = i - 2*st, p1 = i + st, p2 = i + 2*st;
            const double am1 = at(a, m1, 0), bm1 = at(b, m1, 1),
               cm1 = at(c, m1, 2), dm1 = at(d, m1, 1), em1 = at(e, m1, 0),
               am2 = at(a, m2, 0), bm2 = at(b, m2, 1), cm2 = at(c, m2, 2),
               dm2 = at(d, m2, 1), em2 = at(e, m2, 0),
               ap1 = at(a, p1, 0), bp1 = at(b, p1, 1), cp1 = at(c, p1, 2),
               dp1 = at(d, p1, 1), ep1 = at(e, p1, 0),
               ap2 = at(a, p2, 0), bp2 = at(b, p2, 1), cp2 = at(c, p2, 2),
               dp2 = at(d, p2, 1), ep2 = at(e, p2, 0);
            double t = am1*cp1*dm2*dp2 - am1*bp2*dm2*ep1 + ap1*bm2*dp2*em1
                     + bm2*bp2*cm1*ep1 - bm2*cm1*cp1*dp2;
            double fm2 = 0, fm1 = 0, fp1 = 0, fp2 = 0;
            if (fabs(t) > 1e-40) {
               t = 1.0/t;
               const double u = ap1*d[i]*dp2 + b[i]*bp2*ep1 - b[i]*cp1*dp2;
               const double v = am1*d[i]*dm2 + b[i]*bm2*em1 - d[i]*bm2*cm1;
               fm2 = am1*u*t;  fm1 = -bm2*u*t;
               fp1 = -dp2*v*t; fp2 = ep1*v*t;
            }
            double *h = &hc[4*(i + (size_t) n*(s + l.nstep*m))];
            h[0] = fm2; h[1] = fm1; h[2] = fp1; h[3] = fp2;
            a1[i] = fm2*am2;
            b1[i] = fm2*cm2 + fm1*bm1 + a[i];
            c1[i] = fm2*em2 + fm1*dm1 + c[i] + fp1*bp1 + fp2*ap2;
            d1[i] = e[i] + fp1*dp1 + fp2*cp2;
            e1[i] = fp2*ep2;
         }
         a.swap(a1); b.swap(b1); c.swap(c1); d.swap(d1); e.swap(e1);
      }
      for (int i = 0; i < n; i++) hd[i + (size_t) n*m] = 1.0/c[i];
   }
   copy_to_device(l.coef, hc.data());
   copy_to_device(l.diag, hd.data());
   if (g.work.extent(2) < n) {
      g.work.release();
      g.work = A3("work", 2, 3*nm, n);
   }
   if (g.sol.extent(1) < n + 2) {
      g.sol.release();
      g.sol = A2("sol", 3*nm, n + 2);
   }
}

extern "C" void kkq_laser_put(int il, int part, int mm, const double *f) {
/* one mode of ar (part = 0) or ai (1): f(1,0:nr+1,-1:nz+1) */
   State &g = *S;
   F2 a = g.laser[il-1].a;
   const int nk = g.nz + 3, n = g.nr + 2;
   A2 t("tmp", nk, n);
   copy_to_device(t, f);
   loop2("put_laser", 0, nk, 0, n,
      [=] __device__ (int k, int i) { a(k, i, mm, part) = t(k, i); });
   t.release();
}

extern "C" void kkq_laser_slice(int j) {
/* sum of all lasers and their gradients on slice j */
   State &g = *S;
   const int nr = g.nr, nm = g.nmm, nl = (int) g.laser.size(), k = j + 1;
   const qreal idrh = 0.5/g.dr, idzh = 0.5/g.dxi, idr = 1.0/g.dr;
   F1 l1 = g.l1;
   for (int il = 0; il < nl; il++) {
      F2 a = g.laser[il].a;
      const bool first = il == 0;
      loop("laser_slice", 0, nr + 2, [=] __device__ (int i) {
         for (int mm = 0; mm < nm; mm++) {
            const int m = mode_of(mm), p = pair_of(mm);
            const qreal s = m*sgn_of(mm);
            for (int c = 0; c < 2; c++) {
               qreal gr = 0.0, gp = 0.0, gz = 0.0;
               if (i >= 1 && i <= nr) {
                  gz = idzh*(3.0*a(k, i, mm, c) - 4.0*a(k-1, i, mm, c)
                             + a(k-2, i, mm, c));
                  if (i > 1) {
                     gr = idrh*(a(k, i+1, mm, c) - a(k, i-1, mm, c));
                     gp = s*idr/(i - 1)*a(k, i, p, c);
                  }
                  else if (m & 1) {
                     gr = idr*a(k, 2, mm, c);
                     gp = s*idr*a(k, 2, p, c);
                  }
               }
               const qreal v[4] = {a(k, i, mm, c), gr, gp, gz};
               const int cc[4] = {c, 2 + 3*c, 3 + 3*c, 4 + 3*c};
               for (int q = 0; q < 4; q++)
                  l1(i, mm, cc[q]) = v[q] + (first ? 0.0 : l1(i, mm, cc[q]));
            }
         }
      });
   }
}

/* product chi*a of mode m, on one point.  For mm = 0 or odd the real   */
/* part, otherwise the imaginary part                                   */
HD qreal chi_a(const F2 &chi, const F2 &a, int kc, int ka,
                                   int i, int mm, int c, int mmax) {
   const int m = mode_of(mm);
   const bool im = mm > 0 && (mm & 1) == 0;
   qreal sum = 0.0;
   for (int k = m - mmax; k <= mmax; k++) {
      const int n1 = k < 0 ? -k : k, n2 = m - k < 0 ? k - m : m - k;
      const int r1 = n1 == 0 ? 0 : 2*n1 - 1, r2 = n2 == 0 ? 0 : 2*n2 - 1;
      /* imaginary parts, with the sign for negative modes */
      const qreal x1 = n1 == 0 ? 0.0 : (k < 0 ? -1.0 : 1.0)*chi(kc, i, 2*n1, 0);
      const qreal x2 = n2 == 0 ? 0.0 : (m < k ? -1.0 : 1.0)*a(ka, i, 2*n2, c);
      if (im) sum += x1*a(ka, i, r2, c) + chi(kc, i, r1, 0)*x2;
      else sum += chi(kc, i, r1, 0)*a(ka, i, r2, c) - x1*x2;
   }
   return sum;
}

extern "C" void kkq_laser_rhs(int il) {
/* explicit part of the right side, from the old envelope */
   State &g = *S;
   Laser &l = g.laser[il-1];
   const int nr = g.nr, nz = g.nz, nm = g.nmm, mmax = g.mmax;
   const qreal dr2 = g.dr*g.dr, z = 0.5*dr2/g.dxi, kap = l.k0*dr2, ds = l.ds,
               dsq = 0.25*l.ds, x = dsq*dr2;
   F2 a = l.a, s = l.s, chi = g.chi2;
   loop2("laser_rhs", 0, nz, 1, nr + 1, [=] __device__ (int kc, int i) {
         const int k = kc + 2;
         for (int mm = 0; mm < nm; mm++) {
            const int m = mode_of(mm);
            qreal bm, bp, al;
            if (i == 1) {
               bm = 0.0; bp = ds; al = -ds;
            }
            else {
               const qreal ik = 1.0/(i - 1);
               bm = dsq*(1.0 - 0.5*ik);
               bp = i == nr ? 0.0 : dsq*(1.0 + 0.5*ik);
               al = -dsq*(2.0 + m*m*ik*ik);
            }
            for (int c = 0; c < 2; c++) {
               qreal v = 0.0;
               if (i > 1 || m == 0) {
                  v = z*(3.0*a(k, i, mm, c) - 4.0*a(k-1, i, mm, c)
                         + a(k-2, i, mm, c))
                    + (c == 0 ? -kap*a(k, i, mm, 1) : kap*a(k, i, mm, 0))
                    + bm*a(k, i-1, mm, c) + al*a(k, i, mm, c)
                    + bp*a(k, i+1, mm, c);
               }
               s(k, i, mm, c) = v + x*chi_a(chi, a, kc, k, i, mm, c, mmax);
            }
         }
      });
}

struct Pentadiag {
   A4 coef;
   A3 w;
   A2 diag, sol;
   F2 a, rhs, chi;
   qreal z, x;
   int n, nstep, mmax, kc;
};

/* one block of threads per system, as in tri_solve_kernel */
template <class SHARED>
__global__ void penta_solve_kernel(Pentadiag g, SHARED) {
   extern __shared__ double smem[];
   const int id = threadIdx.x, nt = blockDim.x, n = g.n;
   const int mm = blockIdx.x, m = mode_of(mm), k = g.kc + 2;
   double *u = smem, *v = u + n;
   if (!SHARED::value) {
      u = &g.w(0, mm, 0);
      v = &g.w(1, mm, 0);
   }
   for (int l = id; l < n; l += nt) {
      const int i = l/2 + 1, c = l%2;
      u[l] = g.rhs(k, i, mm, c)
           + g.x*chi_a(g.chi, g.a, g.kc, k, i, mm, c, g.mmax)
           + g.z*(4.0*g.a(k-1, i, mm, c) - g.a(k-2, i, mm, c));
   }
   __syncthreads();
   for (int s = 0; s < g.nstep; s++) {
      const int st = 1 << s;
      for (int l = id; l < n; l += nt) {
         double r = u[l];
         if (l >= st) r += g.coef(m, s, l, 1)*u[l - st];
         if (l >= 2*st) r += g.coef(m, s, l, 0)*u[l - 2*st];
         if (l + st < n) r += g.coef(m, s, l, 2)*u[l + st];
         if (l + 2*st < n) r += g.coef(m, s, l, 3)*u[l + 2*st];
         v[l] = r;
      }
      __syncthreads();
      double *t = u;
      u = v;
      v = t;
   }
   for (int l = id; l < n; l += nt) g.sol(mm, l) = u[l]*g.diag(m, l);
}

extern "C" void kkq_laser_solve(int il) {
/* march through the slices; each depends on the two before it */
   State &g = *S;
   Laser &l = g.laser[il-1];
   const int nr = g.nr, nm = g.nmm;
   const qreal dr2 = g.dr*g.dr;
   F2 a = l.a;
   A2 x = g.sol;
   Pentadiag f = {l.coef, g.work, l.diag, g.sol, l.a, l.s, g.chi2,
                   0.5*dr2/g.dxi, 0.25*l.ds*dr2, 2*nr, l.nstep, g.mmax, 0};
   const size_t nb = 2*f.n*sizeof(double);
   for (int kc = 0; kc < g.nz; kc++) {
      const int k = kc + 2;
      f.kc = kc;
      for (int it = 0; it < l.iter; it++) {
         if (nb <= max_shared)
            CUQ_LAUNCH("solve_laser", nm, 256, nb, penta_solve_kernel, f,
                       std::true_type());
         else
            CUQ_LAUNCH("solve_laser", nm, 256, 0, penta_solve_kernel, f,
                       std::false_type());
         loop("get_laser", 1, nr + 1, [=] __device__ (int i) {
            for (int mm = 0; mm < nm; mm++) for (int c = 0; c < 2; c++)
               a(k, i, mm, c) = (i == 1 && mm > 0) ? 0.0
                                                   : x(mm, 2*(i - 1) + c);
         });
      }
   }
}

/* pipeline message: the last two slices of this stage */
extern "C" double *kkq_laser_pack(int il, int *n) {
   State &g = *S;
   Laser &l = g.laser[il-1];
   const int ni = g.nr + 2, nm = g.nmm, nz = g.nz;
   *n = 4*ni*nm;
   l.send.need(*n);
   A1 d = l.send.d;
   F2 a = l.a;
   loop("pack_laser", 0, ni, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++) for (int c = 0; c < 4; c++)
         d(c + 4*(mm + nm*i)) = a(nz + c/2, i, mm, c%2);
   });
   l.send.to_host(*n);
   return l.send.h;
}
extern "C" double *kkq_laser_recvbuf(int il, int *n) {
   *n = 4*(S->nr + 2)*S->nmm;
   S->laser[il-1].recv.need(*n);
   return S->laser[il-1].recv.h;
}
extern "C" void kkq_laser_unpack(int il) {
   State &g = *S;
   Laser &l = g.laser[il-1];
   const int ni = g.nr + 2, nm = g.nmm;
   l.recv.to_device((size_t) 4*ni*nm);
   A1 d = l.recv.d;
   F2 a = l.a;
   loop("unpack_laser", 0, ni, [=] __device__ (int i) {
      for (int mm = 0; mm < nm; mm++) for (int c = 0; c < 4; c++)
         a(c/2, i, mm, c%2) = d(c + 4*(mm + nm*i));
   });
}
