/** # Jet base every step, read from the reconstructed surface 
Surface: in every radial column of the finest cell size, the highest cell with f >= 1/2 below z = 0.75, then the f = 1/2 crossing
interpolated between it and the cell directly above. Base: lowest column off the axis (r > 2 cells, r < 1.9); no use of r_base of the log, which is cut at r = 1.2.
n: vertex of the parabola through seven columns; w: least-squares parabola over |r - r_j| < max(3.5 h, 0.12 r_j).
Q = 2 pi int_0^{r_j} u_z r dr on the plane through the base, linear between two cell rows; the profile uses the same two rows. jetbase-<i0>.log: one row per step.
profile-<i0>.bin, every 2e-3 in t and every 2 % in r_w: int i, int n; double t, h, r_w, z_w; float z_s[n]; float u_z[n] on the plane z_w. Each start writes its own
jetbase-<i0>.log and profile-<i0>.bin; rows of an earlier start with i >= i0 of a later one are superseded. Both are flushed before every checkpoint. */
#define JB_R 2.4
static double * jbTop, * jbD, * jbH, * jbU; static int jbN = 0;
static FILE * jbLog = NULL, * jbPro = NULL;
static void jbStop (const char * why) { fprintf (stderr, "jetbase: %s\n", why);
#if _MPI
  MPI_Abort (MPI_COMM_WORLD, 5);
#endif
  exit (5); }
static void jbFlush (void) { if (jbLog && (fflush (jbLog) || fflush (jbPro))) jbStop ("write failed"); }
static void jbReduce (double * a, int n, int sum) {
#if _MPI
  if (sum) MPI_Allreduce (MPI_IN_PLACE, a, n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  else MPI_Allreduce (MPI_IN_PLACE, a, n, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
}
static int jbFit (const double * x, const double * y, int n, double * p) {   // y = p0 x^2 + p1 x + p2
  double s[5] = {0}, b[3] = {0};
  for (int k = 0; k < n; k++) { double q = 1.; for (int m = 0; m < 5; m++) { s[m] += q; if (m < 3) b[m] += q*y[k]; q *= x[k]; } }
  double M[3][4] = {{s[4],s[3],s[2],b[2]},{s[3],s[2],s[1],b[1]},{s[2],s[1],s[0],b[0]}};
  for (int c = 0; c < 3; c++) {
    int pv = c; for (int r = c + 1; r < 3; r++) if (fabs(M[r][c]) > fabs(M[pv][c])) pv = r;
    if (fabs(M[pv][c]) < 1e-300) return 0;
    for (int k = 0; k < 4; k++) { double w = M[c][k]; M[c][k] = M[pv][k]; M[pv][k] = w; }
    for (int r = 0; r < 3; r++) if (r != c) { double w = M[r][c]/M[c][c]; for (int k = c; k < 4; k++) M[r][k] -= w*M[c][k]; }
  }
  for (int k = 0; k < 3; k++) p[k] = M[k][3]/M[k][k];
  return p[0] > 0.;
}
static double jbDisc (double R, double Z, double h, double * liq, double * dmax) {   // flux/(2 pi) through the disc of radius R at height Z
  double zc = (floor((Z - X0)/h - 0.5) + 0.5)*h + X0 + 1e-9, w = (Z - zc)/h, q0 = 0., q1 = 0., l0 = 0., l1 = 0., a0 = 0., a1 = 0., dm = 0.;
  foreach (reduction(+:q0) reduction(+:q1) reduction(+:l0) reduction(+:l1) reduction(+:a0) reduction(+:a1) reduction(max:dm))
    if (y - Delta/2. < R) {
      double ro = min(R, y + Delta/2.), ri = y - Delta/2., W = (sq(ro) - sq(ri))/2.;
      if (fabs(x - zc) < Delta/2.)     { q0 += u.x[]*W; l0 += f[]*W; a0 += W; if (Delta > dm) dm = Delta; }
      if (fabs(x - zc - h) < Delta/2.) { q1 += u.x[]*W; l1 += f[]*W; a1 += W; }
    }
  *liq = ((1. - w)*l0 + w*l1)/(sq(R)/2.); *dmax = dm;
  if (fabs(a0/(sq(R)/2.) - 1.) > 2e-3 || fabs(a1/(sq(R)/2.) - 1.) > 2e-3) return nodata;
  return (1. - w)*q0 + w*q1;
}
event jetBase (i++) {
  int lm = 0; foreach (reduction(max:lm)) if (level > lm) lm = level;
  double h = L0/(1 << lm); int n = JB_R/h;
  if (n > jbN) { jbTop = realloc(jbTop, n*sizeof(double)); jbD = realloc(jbD, n*sizeof(double)); jbH = realloc(jbH, n*sizeof(double)); jbU = realloc(jbU, n*sizeof(double)); jbN = n; if (!jbTop || !jbD || !jbH || !jbU) jbStop ("no memory"); }
  double * T = jbTop, * D = jbD, * H = jbH, * up = jbU;
  for (int j = 0; j < n; j++) T[j] = -1e30, D[j] = -1., H[j] = 0., up[j] = 0.;
#define COLUMNS int j0 = rint((y - Delta/2.)/h), j1 = min(n, j0 + (int) rint(Delta/h)); for (int j = j0; j < j1; j++)
  foreach (serial) if (f[] >= 0.5 && x < 0.75) { COLUMNS if (x > T[j]) T[j] = x; }
  jbReduce (T, n, 0);
  foreach (serial) if (f[] >= 0.5 && x < 0.75) { COLUMNS if (fabs(x - T[j]) < 1e-9) D[j] = Delta; }
  jbReduce (D, n, 0);
  foreach (serial) if (f[] >= 0.5 && x < 0.75) { COLUMNS if (fabs(x - T[j]) < 1e-9) H[j] = f[]; }
  jbReduce (H, n, 0);
  foreach (serial) if (f[] < 0.5 && f[] > 1e-6 && x < 0.75) { COLUMNS if (D[j] > 0. && fabs(x - T[j] - (D[j] + Delta)/2.) < 0.3*h) up[j] = f[]; }
  jbReduce (up, n, 0);
  for (int j = 0; j < n; j++) H[j] = D[j] > 0. ? T[j] + (H[j] > up[j] ? D[j]*(H[j] - 0.5)/max(H[j] - up[j], 1e-9) : 0.) : 1e30;
#define RC(j) (((j) + 0.5)*h)
  int k = -1; for (int j = 0; j < n; j++) if (D[j] > 0. && RC(j) > 2.*D[j] && RC(j) < 1.9 && (k < 0 || H[j] < H[k])) k = j;
  double rn = nodata, zn = nodata, rw = nodata, zw = nodata, Rc = nodata;
  if (k >= 0) {
    double dl = D[k]; int m = rint(dl/h), c0 = k/m, okn = 0; double x7[7], y7[7], p[3];
    for (int it = 0; it < 12 && c0 >= 3; it++) {      // seven columns of the local cell size centred on the lowest one
      int b = 0;
      for (int q = 0; q < 7; q++) { double s = 0.; int ng = 0; for (int j = 0; j < m; j++) { int jj = (c0 + q - 3)*m + j; if (jj < n && D[jj] > 0.) s += H[jj], ng++; } x7[q] = q - 3; y7[q] = ng ? s/ng : 1e30; if (y7[q] < y7[b]) b = q; }
      if (b == 3) { okn = 1; break; }
      c0 += b - 3;
    }
    if (okn && y7[0] < 1e3 && y7[1] < 1e3 && y7[2] < 1e3 && y7[4] < 1e3 && y7[5] < 1e3 && y7[6] < 1e3 && jbFit (x7, y7, 7, p) && fabs(p[1]/(2.*p[0])) <= 1.5) { rn = (c0 + 0.5)*dl - dl*p[1]/(2.*p[0]); zn = p[2] - sq(p[1])/(4.*p[0]); }
    double R = rn < nodata ? rn : RC(k); double * xs = malloc(n*sizeof(double)), * ys = malloc(n*sizeof(double)); int okw = 0;
    for (int it = 0; it < 8; it++) {
      double w = max(3.5*dl, 0.12*R); int ns = 0;
      for (int j = 0; j < n; j++) if (D[j] > 0. && fabs(RC(j) - R) < w) { xs[ns] = RC(j) - R; ys[ns++] = H[j]; }
      okw = ns > 3 && jbFit (xs, ys, ns, p); if (!okw) break;
      double d = clamp(-p[1]/(2.*p[0]), -w/2., w/2.); R += d; if (fabs(d) < 1e-6) break;
    }
    if (okw) { rw = R; zw = p[2] - sq(p[1])/(4.*p[0]); Rc = 1./(2.*p[0]); }
    free (xs); free (ys);
  }
  double qn = nodata, qw = nodata, ln = 0., lw = 0., dn = 0., dw = 0.;
  if (rn < nodata) qn = jbDisc (rn, zn, h, &ln, &dn);
  if (rw < nodata) qw = jbDisc (rw, zw, h, &lw, &dw);
  double rise = -1e30, rrim = 0.; if (k >= 0) for (int j = k; j < n; j++) if (D[j] > 0. && H[j] - H[k] > rise) rise = H[j] - H[k], rrim = RC(j);
  /** Besides every 2e-3 in t, a surface record every 2 % in r_w and a full frame (f, u) every 4 % (8 % beyond 0.3). A crossing counts when it holds on a
  second step, on a base of more than 4 local cells; frames are at least 8 steps apart. Frame name: base-<i0>-<i>-<t>; frames of an earlier start with i >= i0 of a later one are superseded. */
  static double tnext = -1., rsave = 0., rshot = 0.; static int nshot = 0, ishot = 0, istart = -1, csave = 0, cshot = 0; double * U = NULL;
  if (istart < 0) istart = i;
  int good = rw < nodata && k >= 0 && rw > 4.*D[k] && rw < 1.9 && qw < nodata;
#define JBCOUNT(c, ref, lim) { double q = good && ref > 0. ? log(rw/ref) : 0.; int g = q > (lim) ? 1 : q < -(lim) ? -1 : 0; c = g*c > 0 ? c + g : g; }   // steps in a row beyond the limit, same side
  JBCOUNT (csave, rsave, 0.02) JBCOUNT (cshot, rshot, rw < 0.3 ? 0.04 : 0.08)
  int save = rw < nodata && (t >= tnext - 1e-12 || abs(csave) >= 2), shot = good && nshot < 400 && (rshot <= 0. || (abs(cshot) >= 2 && i - ishot >= 8));
  if (save && good) rsave = rw, csave = 0;
  if (save) {
    U = calloc(n, sizeof(double));
    double zc = (floor((zw - X0)/h - 0.5) + 0.5)*h + X0 + 1e-9, w = (zw - zc)/h;
    foreach (serial) {
      double c = (fabs(x - zc) < Delta/2. ? 1. - w : 0.) + (fabs(x - zc - h) < Delta/2. ? w : 0.);
      if (c != 0.) { COLUMNS U[j] += c*u.x[]; }
    }
    jbReduce (U, n, 1); tnext = (floor(t/2e-3 + 1e-9) + 1.)*2e-3;
  }
  if (pid() == 0) {
    double c = 2.*pi; FILE * fb = jbLog, * fs = jbPro;
    if (!fb) { char nm[80]; sprintf (nm, "jetbase-%d.log", i); fb = jbLog = fopen(nm, "w"); sprintf (nm, "profile-%d.bin", i); fs = jbPro = fopen(nm, "wb");
      if (!fb || !fs) jbStop ("cannot open the record files"); fprintf (fb, "# start i0 %d t0 %.10g\n# i t dt level_base level_max z_axis r_low z_low | r_n z_n Q_n liq_n | r_w z_w Q_w liq_w cellmax_w Rc_w | rise_out r_rim\n", i, t); }
#define ND(a) ((a) < nodata ? (a) : -1000.)
    fprintf (fb, "%d %.10g %.6g %d %d %.6g %.8g %.8g %.8g %.8g %.8g %.6g %.8g %.8g %.8g %.6g %.6g %.6g %.6g %.6g\n", i, t, dt, k < 0 ? -1 : (int) rint(log(L0/D[k])/log(2.)), lm,
      D[0] > 0. ? H[0] : -1000., k < 0 ? -1000. : RC(k), k < 0 ? -1000. : H[k], ND(rn), ND(zn), qn < nodata ? c*qn : -1000., ln, ND(rw), ND(zw), qw < nodata ? c*qw : -1000., lw, dw, ND(Rc), rise, rrim);
    if (save) {
      float * a = malloc(2*n*sizeof(float)); for (int j = 0; j < n; j++) a[j] = D[j] > 0. ? H[j] : NAN, a[n + j] = U[j];
      double hd[4] = {t, h, rw, zw}; int hi[2] = {i, n}; fwrite (hi, sizeof(int), 2, fs); fwrite (hd, sizeof(double), 4, fs); fwrite (a, sizeof(float), 2*n, fs); free (a);
    }
    if (i % 50 == 0 || save) jbFlush ();
  }
  free (U);
  if (shot) { rshot = rw; nshot++; ishot = i; cshot = 0; char nm[120]; sprintf (nm, "intermediate/base-%d-%d-%.8f", istart, i, t); put (nm, {f, u.x, u.y}); }
}
