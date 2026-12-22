// fmbdKernel: the model evaluation of fmbd.System in C++ (MEX).
//
// A one-to-one port of the private MATLAB functions anchorKin, jointKin,
// rotationCoords, axisTwist, coord, stretch, elasticTerms, forces,
// constraints, massMatrix, retract and the outputs of System.simulation.
// The MATLAB versions are the reference; tests compare the two.
//
//   [F, Kt, Ct, M, g, G] = fmbdKernel('eval', P, q, nu, u, tangents)
//   [F, Kt, Ct, M]       = fmbdKernel('forces', P, q, nu, u, tangents)
//   [g, G]               = fmbdKernel('constraints', P, q, reduce)
//   M                    = fmbdKernel('mass', P, q)
//   y                    = fmbdKernel('outputs', P, q, nu, nuDot)
//   [psiJ, psiR]         = fmbdKernel('turns', P, q)
//   q                    = fmbdKernel('retract', P, q, dq)
//   [q, nu, nuDot, a, lambda, info, y] = fmbdKernel('step', P, q, nu, nuDot, a, lambda, u, params[, D, y0])
//   [v, Jv] = fmbdKernel('coord', P, q, kind, idx)       kind 1 joint, 2 reference point, 3 node set
//   [delta, Jd] = fmbdKernel('stretch', P, q, t)          transmission t
//   K = fmbdKernel('stiffness', P, q, nu, u, lambda, cols) -d(F - G'*lambda)/dq, central differences
//   v = fmbdKernel('version')
//       one time step of System.simulation; params = [h alphaM alphaF gam bet ca tol maxIter],
//       info = [iterations, last Newton change], y = the outputs after the step
//
// P is the packed model (private pack.m), q the configuration struct (r, R,
// e, psiJ, psiR). Build with fmbd.buildKernel.

#include "mex.h"
#include <cmath>
#include <cstring>
#include <string>
#include <algorithm>
#include <vector>

namespace {

const double PI = 3.14159265358979323846;

// ---------------------------------------------------------------------------
// small 3-vectors and 3x3 matrices (column-major, as in MATLAB)

struct V3 {
    double v[3] = {0, 0, 0};
    double& operator[](int i) { return v[i]; }
    double operator[](int i) const { return v[i]; }
};

struct M3 {
    double a[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    double& operator()(int i, int j) { return a[i + 3*j]; }
    double operator()(int i, int j) const { return a[i + 3*j]; }
};

M3 eye3() { M3 m; m(0,0) = m(1,1) = m(2,2) = 1; return m; }
V3 vec(const double* p) { V3 x; x[0] = p[0]; x[1] = p[1]; x[2] = p[2]; return x; }
M3 mat(const double* p) { M3 m; std::memcpy(m.a, p, 9*sizeof(double)); return m; }
V3 operator+(const V3& a, const V3& b) { V3 c; for (int i = 0; i < 3; ++i) c[i] = a[i] + b[i]; return c; }
V3 operator-(const V3& a, const V3& b) { V3 c; for (int i = 0; i < 3; ++i) c[i] = a[i] - b[i]; return c; }
V3 operator*(double s, const V3& a) { V3 c; for (int i = 0; i < 3; ++i) c[i] = s*a[i]; return c; }
M3 operator+(const M3& A, const M3& B) { M3 C; for (int i = 0; i < 9; ++i) C.a[i] = A.a[i] + B.a[i]; return C; }
M3 operator-(const M3& A, const M3& B) { M3 C; for (int i = 0; i < 9; ++i) C.a[i] = A.a[i] - B.a[i]; return C; }
M3 operator*(double s, const M3& A) { M3 C; for (int i = 0; i < 9; ++i) C.a[i] = s*A.a[i]; return C; }
M3 operator*(const M3& A, const M3& B) {
    M3 C;
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
            for (int i = 0; i < 3; ++i) C(i,j) += A(i,k)*B(k,j);
    return C;
}
V3 operator*(const M3& A, const V3& x) {
    V3 y;
    for (int k = 0; k < 3; ++k)
        for (int i = 0; i < 3; ++i) y[i] += A(i,k)*x[k];
    return y;
}
M3 tr(const M3& A) { M3 B; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) B(i,j) = A(j,i); return B; }
double dot(const V3& a, const V3& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
double norm(const V3& a) { return std::sqrt(dot(a, a)); }
V3 cross(const V3& a, const V3& b) {
    V3 c;
    c[0] = a[1]*b[2] - a[2]*b[1];
    c[1] = a[2]*b[0] - a[0]*b[2];
    c[2] = a[0]*b[1] - a[1]*b[0];
    return c;
}
M3 hat(const V3& v) {
    M3 S;
    S(0,1) = -v[2]; S(0,2) = v[1];
    S(1,0) = v[2];  S(1,2) = -v[0];
    S(2,0) = -v[1]; S(2,1) = v[0];
    return S;
}
M3 outer(const V3& a, const V3& b) { M3 C; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C(i,j) = a[i]*b[j]; return C; }
M3 inv3(const M3& A) {
    M3 C;
    C(0,0) = A(1,1)*A(2,2) - A(1,2)*A(2,1);
    C(0,1) = A(0,2)*A(2,1) - A(0,1)*A(2,2);
    C(0,2) = A(0,1)*A(1,2) - A(0,2)*A(1,1);
    C(1,0) = A(1,2)*A(2,0) - A(1,0)*A(2,2);
    C(1,1) = A(0,0)*A(2,2) - A(0,2)*A(2,0);
    C(1,2) = A(0,2)*A(1,0) - A(0,0)*A(1,2);
    C(2,0) = A(1,0)*A(2,1) - A(1,1)*A(2,0);
    C(2,1) = A(0,1)*A(2,0) - A(0,0)*A(2,1);
    C(2,2) = A(0,0)*A(1,1) - A(0,1)*A(1,0);
    double det = A(0,0)*C(0,0) + A(0,1)*C(1,0) + A(0,2)*C(2,0);
    return (1.0/det)*C;
}

// SO(3), Eqs. (1.3): expso3, logso3, dexp (as the private MATLAB functions)
M3 expso3(const V3& p) {
    double th = norm(p);
    M3 P = hat(p), P2 = P*P;
    if (th < 1e-8) return eye3() + P + 0.5*P2;
    return eye3() + (std::sin(th)/th)*P + ((1 - std::cos(th))/(th*th))*P2;
}
V3 logso3(const M3& R) {
    V3 s;
    s[0] = (R(2,1) - R(1,2))/2;
    s[1] = (R(0,2) - R(2,0))/2;
    s[2] = (R(1,0) - R(0,1))/2;
    double c = (R(0,0) + R(1,1) + R(2,2) - 1)/2;
    double sn = norm(s);
    double th = std::atan2(sn, c);
    if (th < 1e-8) return s;
    if (PI - th > 1e-6) return (th/sn)*s;
    M3 B = 0.5*(R + eye3()); // near pi: axis from R + I
    int i = 0;
    for (int k = 1; k < 3; ++k) if (B(k,k) > B(i,i)) i = k;
    V3 n;
    for (int k = 0; k < 3; ++k) n[k] = B(k,i)/std::sqrt(B(i,i));
    if (dot(n, s) < 0) n = -1.0*n;
    return th*n;
}
M3 dexp(const V3& p) {
    double th = norm(p);
    M3 P = hat(p), P2 = P*P;
    if (th < 1e-6) return eye3() - 0.5*P + (1.0/6)*P2;
    return eye3() - ((1 - std::cos(th))/(th*th))*P + ((th - std::sin(th))/(th*th*th))*P2;
}

// twist about axis k (0, 1, 2), continuous near psiRef; row: dpsi/dt = row*w
double axisTwist(const M3& R, int k, double psiRef, V3* row) {
    int i = (k + 1) % 3, j = (k + 2) % 3;
    double N = R(j,i) - R(i,j), D = R(i,i) + R(j,j);
    double psi = std::atan2(N, D);
    psi += 2*PI*std::round((psiRef - psi)/(2*PI));
    if (row) {
        *row = V3();
        double n2 = N*N + D*D;
        if (n2 >= 1e-24) {
            for (int m = 0; m < 3; ++m) {
                V3 e; e[m] = 1;
                M3 dR = R*hat(e);
                (*row)[m] = (D*(dR(j,i) - dR(i,j)) - N*(dR(i,i) + dR(j,j)))/n2;
            }
        }
    }
    return psi;
}

// tilt and twist about axis 3 (rotationCoords): c = [sx; sy; psi], dc/dt = Jinv*w
void rotationCoords(const M3& R, double psiRef, V3& c, M3& Jinv) {
    double psi = axisTwist(R, 2, psiRef, nullptr);
    M3 Tz = eye3();
    Tz(0,0) = std::cos(psi); Tz(0,1) = -std::sin(psi);
    Tz(1,0) = std::sin(psi); Tz(1,1) = std::cos(psi);
    V3 sv = logso3(R*tr(Tz));
    sv[2] = 0;
    c[0] = sv[0]; c[1] = sv[1]; c[2] = psi;
    M3 A = tr(Tz)*dexp(sv);
    A(0,2) = 0; A(1,2) = 0; A(2,2) = 1;
    Jinv = inv3(A);
}

// ---------------------------------------------------------------------------
// dense matrices (column-major)

struct Mat {
    int r = 0, c = 0;
    std::vector<double> d;
    Mat() {}
    Mat(int rows, int cols) : r(rows), c(cols), d(size_t(rows)*cols, 0.0) {}
    double& operator()(int i, int j) { return d[i + size_t(r)*j]; }
    double operator()(int i, int j) const { return d[i + size_t(r)*j]; }
    V3 col3(int j) const { V3 x; for (int i = 0; i < 3; ++i) x[i] = (*this)(i,j); return x; }
    void setCol3(int j, const V3& x) { for (int i = 0; i < 3; ++i) (*this)(i,j) = x[i]; }
};

// ---------------------------------------------------------------------------
// the packed model (pack.m) and the configuration

const mxArray* field(const mxArray* s, const char* name) {
    const mxArray* f = mxGetField(s, 0, name);
    if (!f) mexErrMsgIdAndTxt("fmbd:kernel", "Packed model or state misses the field %s.", name);
    return f;
}
const double* dbl(const mxArray* s, const char* name, int* n = nullptr) {
    const mxArray* f = field(s, name);
    if (n) *n = int(mxGetNumberOfElements(f));
    return mxGetNumberOfElements(f) ? mxGetDoubles(f) : nullptr;
}

struct Model {
    int nv, nU, nA, nJ, nR, nN, nT, nL, nKeep, nIn, nOut;
    const double *g;
    const double *uElastic, *uM, *uCol, *uNe, *uECol, *uJ, *uOff, *uData;
    const double *aBody, *aFrame, *aX0, *aOff, *aData;
    const double *jA, *jB, *ja, *jb, *jQA, *jQB, *jFree, *jK, *jC, *jNp, *jPairs;
    const double *rAnchor, *rS, *rX0;
    const double *nBody, *nU0, *nX0, *nOff, *nData;
    const double *tK, *tC, *tN, *tStart, *tmKind, *tmIdx, *tmDir, *tmCoef;
    const double *lJoint, *lDir, *lValue, *keep;
    const double *inKind, *inIdx, *inDir, *outKind, *outIdx, *outDir, *outType;

    explicit Model(const mxArray* P) {
        if (!mxIsStruct(P)) mexErrMsgIdAndTxt("fmbd:kernel", "P must be the packed model.");
        nv = int(mxGetScalar(field(P, "nv")));
        g = dbl(P, "g");
        uElastic = dbl(P, "uElastic", &nU); uM = dbl(P, "uM"); uCol = dbl(P, "uCol");
        uNe = dbl(P, "uNe"); uECol = dbl(P, "uECol"); uJ = dbl(P, "uJ"); uOff = dbl(P, "uOff");
        uData = dbl(P, "uData");
        aBody = dbl(P, "aBody", &nA); aFrame = dbl(P, "aFrame"); aX0 = dbl(P, "aX0");
        aOff = dbl(P, "aOff"); aData = dbl(P, "aData");
        jA = dbl(P, "jA", &nJ); jB = dbl(P, "jB"); ja = dbl(P, "ja"); jb = dbl(P, "jb");
        jQA = dbl(P, "jQA"); jQB = dbl(P, "jQB"); jFree = dbl(P, "jFree"); jK = dbl(P, "jK");
        jC = dbl(P, "jC"); jNp = dbl(P, "jNp"); jPairs = dbl(P, "jPairs");
        rAnchor = dbl(P, "rAnchor", &nR); rS = dbl(P, "rS"); rX0 = dbl(P, "rX0");
        nBody = dbl(P, "nBody", &nN); nU0 = dbl(P, "nU0"); nX0 = dbl(P, "nX0");
        nOff = dbl(P, "nOff"); nData = dbl(P, "nData");
        tK = dbl(P, "tK", &nT); tC = dbl(P, "tC"); tN = dbl(P, "tN"); tStart = dbl(P, "tStart");
        tmKind = dbl(P, "tmKind"); tmIdx = dbl(P, "tmIdx"); tmDir = dbl(P, "tmDir");
        tmCoef = dbl(P, "tmCoef");
        lJoint = dbl(P, "lJoint", &nL); lDir = dbl(P, "lDir"); lValue = dbl(P, "lValue");
        keep = dbl(P, "keep", &nKeep);
        inKind = dbl(P, "inKind", &nIn); inIdx = dbl(P, "inIdx"); inDir = dbl(P, "inDir");
        outKind = dbl(P, "outKind", &nOut); outIdx = dbl(P, "outIdx"); outDir = dbl(P, "outDir");
        outType = dbl(P, "outType");
    }
    int col(int u) const { return int(uCol[u]) - 1; }   // first column of unit u (0-based)
    bool frozen(int u) const { return uCol[u] == 0; }   // fixed to the ground: no columns
    int ne(int u) const { return int(uNe[u]); }
    int ecol(int u) const { return int(uECol[u]) - 1; } // first modal coordinate of unit u
};

struct Config {
    int nU;
    std::vector<double> r, R, e, psiJ, psiR;
    V3 rr(int u) const { return vec(&r[3*u]); }
    M3 RR(int u) const { return mat(&R[9*u]); }
};

std::vector<double> copyField(const mxArray* q, const char* name, size_t n, bool required) {
    std::vector<double> v(n, 0.0);
    const mxArray* f = mxGetField(q, 0, name);
    if (!f) {
        if (required) mexErrMsgIdAndTxt("fmbd:kernel", "The configuration misses the field %s.", name);
        return v;
    }
    if (mxGetNumberOfElements(f) != n)
        mexErrMsgIdAndTxt("fmbd:kernel", "Field %s of the configuration has %d values, %d expected.",
                          name, int(mxGetNumberOfElements(f)), int(n));
    if (n) std::memcpy(v.data(), mxGetDoubles(f), n*sizeof(double));
    return v;
}

Config readConfig(const Model& m, const mxArray* q) {
    if (!mxIsStruct(q)) mexErrMsgIdAndTxt("fmbd:kernel", "q must be a configuration struct.");
    int ne = 0;
    for (int u = 0; u < m.nU; ++u) ne += m.ne(u);
    Config c;
    c.nU = m.nU;
    c.r = copyField(q, "r", 3*size_t(m.nU), true);
    c.R = copyField(q, "R", 9*size_t(m.nU), true);
    c.e = copyField(q, "e", size_t(ne), true);
    c.psiJ = copyField(q, "psiJ", size_t(m.nJ), false);
    c.psiR = copyField(q, "psiR", 3*size_t(m.nR), false);
    return c;
}

// retract: positions add, rotations update on the right, modal coordinates add
Config retract(const Model& m, const Config& q, const std::vector<double>& dq) {
    Config p = q;
    for (int u = 0; u < m.nU; ++u) {
        if (m.frozen(u)) continue;
        int c = m.col(u);
        for (int i = 0; i < 3; ++i) p.r[3*u + i] += dq[c + i];
        V3 w; for (int i = 0; i < 3; ++i) w[i] = dq[c + 3 + i];
        M3 R = q.RR(u)*expso3(w);
        std::memcpy(&p.R[9*u], R.a, 9*sizeof(double));
        for (int k = 0; k < m.ne(u); ++k) p.e[m.ecol(u) + k] += dq[c + 6 + k];
    }
    return p;
}

// ---------------------------------------------------------------------------
// kinematics, evaluated once per configuration. Jacobians are kept only on
// the columns they touch: an anchor on the columns of its unit, a joint on
// those of its two anchors. SJ holds those columns and the dense block.

struct Anchor { V3 r; M3 R; int c0 = 0, w = 0; Mat Jv, Jw; }; // Jacobians on columns c0 .. c0+w-1
struct SJ { std::vector<int> cols; Mat J; };                  // rows x cols.size()
struct Joint { double coords[6]; SJ Jc, G; std::vector<double> g; };
struct Coord { int n = 0; double v[6]; SJ J; };

std::vector<int> range(int c0, int w) { std::vector<int> c(w); for (int l = 0; l < w; ++l) c[l] = c0 + l; return c; }

class Kinematics {
public:
    Kinematics(const Model& m, const Config& q)
        : m_(m), q_(q), anchors_(m.nA + 1), anchorDone_(m.nA + 1, false), joints_(m.nJ), done_(m.nJ, false) {}

    // anchor k (0 = ground): position, rotation and the Jacobians of the
    // velocity (world) and the angular velocity (anchor frame), anchorKin
    const Anchor& anchor(int k) {
        Anchor& a = anchors_[k];
        if (anchorDone_[k]) return a;
        anchorDone_[k] = true;
        if (k == 0) { a.R = eye3(); return a; }
        int ia = k - 1, u = int(m_.aBody[ia]) - 1, ne = m_.ne(u);
        if (m_.frozen(u)) { a.r = q_.rr(u); a.R = q_.RR(u); return a; } // no velocities: w = 0
        a.c0 = m_.col(u);
        a.w = 6 + ne;
        a.Jv = Mat(3, a.w);
        a.Jw = Mat(3, a.w);
        V3 r = q_.rr(u);
        M3 R = q_.RR(u);
        for (int i = 0; i < 3; ++i) a.Jv(i, i) = 1;
        if (m_.aFrame[ia] != 0) {
            a.r = r; a.R = R;
            for (int i = 0; i < 3; ++i) a.Jw(i, 3 + i) = 1;
            return a;
        }
        const double* Psi = m_.aData + size_t(m_.aOff[ia]); // 6 x ne
        V3 ut = vec(&m_.aX0[3*ia]), psi;
        for (int j = 0; j < ne; ++j) {
            double eta = q_.e[m_.ecol(u) + j];
            for (int i = 0; i < 3; ++i) { ut[i] += Psi[i + 6*j]*eta; psi[i] += Psi[3 + i + 6*j]*eta; }
        }
        M3 E = expso3(psi);
        a.r = r + R*ut;
        a.R = R*E;
        M3 RU = -1.0*(R*hat(ut)), Et = tr(E), T = dexp(psi);
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 3; ++i) { a.Jv(i, 3 + j) = RU(i,j); a.Jw(i, 3 + j) = Et(i,j); }
        for (int j = 0; j < ne; ++j) {
            a.Jv.setCol3(6 + j, R*vec(&Psi[6*j]));
            a.Jw.setCol3(6 + j, T*vec(&Psi[3 + 6*j]));
        }
        return a;
    }

    // joint j (0-based): coordinates [d; tilt; twist] with Jacobian, and the
    // rotation constraints with Jacobian, jointKin
    const Joint& joint(int j) {
        if (done_[j]) return joints_[j];
        Joint& J = joints_[j];
        const Anchor& A = anchor(int(m_.jA[j]));
        const Anchor& B = anchor(int(m_.jB[j]));

        // the columns of A and of B (one range when they share the unit)
        std::vector<int> cols, la, lb;
        bool shared = A.w > 0 && B.w > 0 && A.c0 == B.c0;
        for (int l = 0; l < A.w; ++l) { cols.push_back(A.c0 + l); la.push_back(l); lb.push_back(shared ? l : -1); }
        if (!shared)
            for (int l = 0; l < B.w; ++l) { cols.push_back(B.c0 + l); la.push_back(-1); lb.push_back(l); }
        const int nc = int(cols.size());

        V3 a = vec(&m_.ja[3*j]), b = vec(&m_.jb[3*j]);
        M3 QA = mat(&m_.jQA[9*j]), QB = mat(&m_.jQB[9*j]);
        V3 D = (B.r + B.R*b) - (A.r + A.R*a);
        M3 RBb = B.R*hat(b), RAa = A.R*hat(a);
        M3 Rrel = tr(QA)*tr(A.R)*B.R*QB;
        V3 RAtD = tr(A.R)*D;
        V3 d = tr(QA)*RAtD;
        double psiRef = q_.psiJ[j];
        V3 phi; M3 Jinv;
        rotationCoords(Rrel, psiRef, phi, Jinv);
        M3 H = hat(RAtD), QAt = tr(QA), RAt = tr(A.R), QBt = tr(QB), RQ = tr(Rrel)*QAt;

        J.Jc.cols = cols;
        J.Jc.J = Mat(6, nc);
        for (int l = 0; l < nc; ++l) {
            V3 jvA, jwA, jvB, jwB;
            if (la[l] >= 0) { jvA = A.Jv.col3(la[l]); jwA = A.Jw.col3(la[l]); }
            if (lb[l] >= 0) { jvB = B.Jv.col3(lb[l]); jwB = B.Jw.col3(lb[l]); }
            V3 JD = (jvB - RBb*jwB) - (jvA - RAa*jwA);
            V3 jd = QAt*(H*jwA + RAt*JD);
            V3 jphi = Jinv*(QBt*jwB - RQ*jwA);
            for (int i = 0; i < 3; ++i) { J.Jc.J(i, l) = jd[i]; J.Jc.J(3 + i, l) = jphi[i]; }
        }
        for (int i = 0; i < 3; ++i) { J.coords[i] = d[i]; J.coords[3 + i] = phi[i]; }

        int np = int(m_.jNp[j]);
        J.g.assign(np, 0.0);
        J.G.cols = cols;
        J.G.J = Mat(np, nc);
        for (int p = 0; p < np; ++p) {
            int i1 = int(m_.jPairs[0 + 2*p + 6*j]) - 1, i2 = int(m_.jPairs[1 + 2*p + 6*j]) - 1;
            V3 ua, wb;
            for (int i = 0; i < 3; ++i) { ua[i] = QA(i, i1); wb[i] = QB(i, i2); }
            V3 uw = A.R*ua, ww = B.R*wb;
            J.g[p] = dot(uw, ww);
            V3 c1 = cross(tr(B.R)*uw, wb), c2 = cross(tr(A.R)*ww, ua);
            for (int l = 0; l < nc; ++l) {
                double v = 0;
                if (lb[l] >= 0) v -= dot(c1, B.Jw.col3(lb[l]));
                if (la[l] >= 0) v -= dot(c2, A.Jw.col3(la[l]));
                J.G.J(p, l) = v;
            }
        }
        done_[j] = true;
        return J;
    }

    // coordinates of a joint (1), reference point (2) or node set (3), coord
    Coord coord(int kind, int idx) {
        Coord c;
        if (kind == 1) { // the free joint coordinates
            const Joint& J = joint(idx - 1);
            const double* free = &m_.jFree[6*(idx - 1)];
            int rows = 0;
            for (int i = 0; i < 6; ++i) rows += free[i] != 0;
            const int nc = int(J.Jc.cols.size());
            c.n = rows;
            c.J.cols = J.Jc.cols;
            c.J.J = Mat(rows, nc);
            int r = 0;
            for (int i = 0; i < 6; ++i) {
                if (free[i] == 0) continue;
                c.v[r] = J.coords[i];
                for (int l = 0; l < nc; ++l) c.J.J(r, l) = J.Jc.J(i, l);
                ++r;
            }
        } else if (kind == 2) { // displacement, and the twist about each world axis
            int k = idx - 1;
            const Anchor& A = anchor(int(m_.rAnchor[k]));
            V3 s = vec(&m_.rS[3*k]), x0 = vec(&m_.rX0[3*k]);
            V3 p = A.r + A.R*s - x0;
            M3 RS = A.R*hat(s);
            V3 rows[3];
            for (int ax = 0; ax < 3; ++ax) c.v[3 + ax] = axisTwist(A.R, ax, q_.psiR[3*k + ax], &rows[ax]);
            for (int i = 0; i < 3; ++i) c.v[i] = p[i];
            c.n = 6;
            c.J.cols = range(A.c0, A.w);
            c.J.J = Mat(6, A.w);
            for (int l = 0; l < A.w; ++l) {
                V3 jw = A.Jw.col3(l), jv = A.Jv.col3(l) - RS*jw;
                for (int i = 0; i < 3; ++i) { c.J.J(i, l) = jv[i]; c.J.J(3 + i, l) = dot(rows[i], jw); }
            }
        } else { // node set: the mean displacement of its nodes
            int k = idx - 1, u = int(m_.nBody[k]) - 1, ne = m_.ne(u);
            const double* Phi = m_.nData + size_t(m_.nOff[k]); // 3 x ne
            M3 R = q_.RR(u);
            V3 uu = vec(&m_.nU0[3*k]);
            for (int j = 0; j < ne; ++j)
                for (int i = 0; i < 3; ++i) uu[i] += Phi[i + 3*j]*q_.e[m_.ecol(u) + j];
            V3 p = q_.rr(u) + R*uu - vec(&m_.nX0[3*k]);
            c.n = 3;
            c.J.cols = range(m_.col(u), 6 + ne);
            c.J.J = Mat(3, 6 + ne);
            for (int i = 0; i < 3; ++i) { c.v[i] = p[i]; c.J.J(i, i) = 1; }
            M3 RU = -1.0*(R*hat(uu));
            for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) c.J.J(i, 3 + j) = RU(i,j);
            for (int j = 0; j < ne; ++j) c.J.J.setCol3(6 + j, R*vec(&Phi[3*j]));
        }
        return c;
    }

    // transmission stretch delta = sum c_i s_i and its Jacobian (full row), stretch
    double stretch(int t, std::vector<double>& Jd) {
        Jd.assign(m_.nv, 0.0);
        double delta = 0;
        int t0 = int(m_.tStart[t]);
        for (int i = 0; i < int(m_.tN[t]); ++i) {
            int k = t0 + i, dir = int(m_.tmDir[k]) - 1;
            double coef = m_.tmCoef[k];
            Coord c = coord(int(m_.tmKind[k]), int(m_.tmIdx[k]));
            delta += coef*c.v[dir];
            for (int l = 0; l < int(c.J.cols.size()); ++l) Jd[c.J.cols[l]] += coef*c.J.J(dir, l);
        }
        return delta;
    }

private:
    const Model& m_;
    const Config& q_;
    std::vector<Anchor> anchors_;
    std::vector<bool> anchorDone_;
    std::vector<Joint> joints_;
    std::vector<bool> done_;
};

// ---------------------------------------------------------------------------
// elastic unit: mass matrix, forces and velocity tangent, elasticTerms

void elasticTerms(const Model& m, int u, const M3& R, const double* eta, const double* nu,
                  bool withForces, bool withTangent, Mat& Mb, std::vector<double>& Fb, Mat& Cb) {
    const int ne = m.ne(u), n1 = 1 + ne, nb = 6 + ne;
    const double* s = m.uData + size_t(m.uOff[u]);
    const double* Q9 = s + 3*n1;
    const double* CRx = Q9 + 9*n1*n1;
    const double* Qaz = CRx + 3*ne*n1;
    const double* Qju = Qaz + 9*n1*ne;
    const double* Qjz = Qju + 9*ne*n1;
    const double* Mee = Qjz + 9*ne*ne;
    const double* Kc = Mee + ne*ne;
    const double* Dc = Kc + ne*ne;
    const double mass = m.uM[u];

    std::vector<double> xi(n1);
    xi[0] = 1;
    for (int j = 0; j < ne; ++j) xi[1 + j] = eta[j];

    // first moment S and inertia J, Eq. (3.6)
    V3 S;
    for (int a = 0; a < n1; ++a) for (int i = 0; i < 3; ++i) S[i] += s[i + 3*a]*xi[a];
    M3 Quu;
    for (int b = 0; b < n1; ++b)
        for (int a = 0; a < n1; ++a) {
            double w = xi[a]*xi[b];
            for (int v = 0; v < 9; ++v) Quu.a[v] += Q9[v + 9*(a + n1*b)]*w;
        }
    M3 J = (Quu(0,0) + Quu(1,1) + Quu(2,2))*eye3() - Quu;
    J = 0.5*(J + tr(J));

    // mass matrix, Eq. (4.1)
    Mat MwE(3, ne); // M_omega,eta = reshape(CRx*xi, 3, ne)
    for (int a = 0; a < n1; ++a)
        for (int j = 0; j < ne; ++j)
            for (int i = 0; i < 3; ++i) MwE(i, j) += CRx[(i + 3*j) + 3*ne*a]*xi[a];
    M3 RS = -1.0*(R*hat(S));
    Mb = Mat(nb, nb);
    for (int i = 0; i < 3; ++i) Mb(i, i) = mass;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) { Mb(i, 3 + j) = RS(i,j); Mb(3 + j, i) = RS(i,j); Mb(3 + i, 3 + j) = J(i,j); }
    for (int j = 0; j < ne; ++j) {
        V3 RS1 = R*vec(&s[3*(1 + j)]);
        for (int i = 0; i < 3; ++i) {
            Mb(i, 6 + j) = RS1[i]; Mb(6 + j, i) = RS1[i];
            Mb(3 + i, 6 + j) = MwE(i, j); Mb(6 + j, 3 + i) = MwE(i, j);
        }
        for (int k = 0; k < ne; ++k) Mb(6 + j, 6 + k) = Mee[j + ne*k];
    }
    for (int i = 0; i < nb; ++i) // M = (M + M')/2
        for (int j = i + 1; j < nb; ++j) { double v = 0.5*(Mb(i,j) + Mb(j,i)); Mb(i,j) = v; Mb(j,i) = v; }
    if (!withForces) return;

    V3 w = vec(&nu[3]);
    const double* ed = nu + 6;

    // velocity forces on the frame, Eqs. (4.2) and (4.3)
    M3 Quz;
    for (int j = 0; j < ne; ++j)
        for (int a = 0; a < n1; ++a) {
            double f = xi[a]*ed[j];
            for (int v = 0; v < 9; ++v) Quz.a[v] += Qaz[v + 9*(a + n1*j)]*f;
        }
    M3 W1 = -1.0*(Quu*hat(w)), W2 = Quz;
    double trW1 = W1(0,0) + W1(1,1) + W1(2,2), trW2 = W2(0,0) + W2(1,1) + W2(2,2);
    V3 av;
    for (int j = 0; j < ne; ++j) for (int i = 0; i < 3; ++i) av[i] += s[i + 3*(1 + j)]*ed[j];
    V3 hv = R*(cross(w, cross(w, S)) + 2*cross(w, av));
    V3 hOm = trW1*w - tr(W1)*w + 2*(trW2*w - tr(W2)*w);

    // velocity forces on the modes, Eq. (4.4)
    Mat QjuM(9, ne), QjzM(9, ne);
    for (int a = 0; a < n1; ++a)
        for (int j = 0; j < ne; ++j)
            for (int v = 0; v < 9; ++v) QjuM(v, j) += Qju[(v + 9*j) + 9*ne*a]*xi[a];
    for (int k = 0; k < ne; ++k)
        for (int j = 0; j < ne; ++j)
            for (int v = 0; v < 9; ++v) QjzM(v, j) += Qjz[(v + 9*j) + 9*ne*k]*ed[k];
    std::vector<double> trQju(ne), hEta(ne);
    std::vector<V3> crQjz(ne);
    const int cA[3] = {7, 2, 3}, cB[3] = {5, 6, 1}; // cr(Q) = Q([8 3 4]) - Q([6 7 2])
    double ww = dot(w, w);
    for (int j = 0; j < ne; ++j) {
        trQju[j] = QjuM(0, j) + QjuM(4, j) + QjuM(8, j);
        for (int i = 0; i < 3; ++i) crQjz[j][i] = QjzM(cA[i], j) - QjzM(cB[i], j);
        double q = 0;
        for (int p = 0; p < 3; ++p) for (int r = 0; r < 3; ++r) q += w[p]*w[r]*QjuM(p + 3*r, j);
        hEta[j] = q - ww*trQju[j] - 2*dot(w, crQjz[j]);
    }

    // gravity, elasticity and damping, Eq. (4.5)
    V3 g = vec(m.g), gb = tr(R)*g, Sg = cross(S, gb);
    Fb.assign(nb, 0.0);
    for (int i = 0; i < 3; ++i) { Fb[i] = mass*g[i] - hv[i]; Fb[3 + i] = Sg[i] - hOm[i]; }
    for (int j = 0; j < ne; ++j) {
        double f = dot(vec(&s[3*(1 + j)]), gb) - hEta[j];
        for (int k = 0; k < ne; ++k) f -= Kc[j + ne*k]*eta[k] + Dc[j + ne*k]*ed[k];
        Fb[6 + j] = f;
    }
    if (!withTangent) return;

    // velocity tangent, exact (the forces are quadratic in nu)
    Cb = Mat(nb, nb);
    M3 I3 = eye3();
    M3 C11 = R*((dot(w, S))*I3 + outer(w, S) - 2*outer(S, w) - 2*hat(av));
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Cb(i, 3 + j) = C11(i,j);
    M3 RW = 2*(R*hat(w));
    for (int j = 0; j < ne; ++j) Cb.setCol3(6 + j, RW*vec(&s[3*(1 + j)]));
    V3 cq;
    cq[0] = Quu(1,2) - Quu(2,1); cq[1] = Quu(2,0) - Quu(0,2); cq[2] = Quu(0,1) - Quu(1,0);
    V3 QuuTw = tr(Quu)*w;
    M3 Cww = (-dot(cq, w))*I3 - outer(w, cq) + hat(QuuTw) - hat(w)*tr(Quu) + 2*(trW2*I3 - tr(W2));
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Cb(3 + i, 3 + j) = Cww(i,j);
    for (int j = 0; j < ne; ++j) {
        M3 Qj;
        for (int v = 0; v < 9; ++v) Qj.a[v] = QjuM(v, j);
        V3 QjW = Qj*w, QjTW = tr(Qj)*w;
        for (int i = 0; i < 3; ++i) {
            Cb(3 + i, 6 + j) = 2*(w[i]*trQju[j] - QjW[i]);
            Cb(6 + j, 3 + i) = QjW[i] + QjTW[i] - 2*trQju[j]*w[i] - 2*crQjz[j][i];
        }
        for (int k = 0; k < ne; ++k) {
            double c = 0;
            for (int i = 0; i < 3; ++i) {
                const double* Q = Qjz + 9*j + 9*ne*k; // Q_{j+1,k+1}
                c += w[i]*(Q[cA[i]] - Q[cB[i]]);
            }
            Cb(6 + j, 6 + k) = -2*c + Dc[j + ne*k];
        }
    }
}

// ---------------------------------------------------------------------------
// forces, constraints, mass matrix and outputs

// F += (generalised force of input i)*value
void addInput(const Model& m, Kinematics& kin, int i, double value, std::vector<double>& F) {
    int kind = int(m.inKind[i]), idx = int(m.inIdx[i]), dir = int(m.inDir[i]);
    if (kind == 2 && dir > 3) { // moment in world axes on a reference point
        const Anchor& A = kin.anchor(int(m.rAnchor[idx - 1]));
        V3 mu;
        mu[dir - 4] = value;
        V3 mb = tr(A.R)*mu;
        for (int l = 0; l < A.w; ++l) F[A.c0 + l] += dot(A.Jw.col3(l), mb);
    } else { // force or torque on a joint coordinate, point or node set
        Coord c = kin.coord(kind, idx);
        for (int l = 0; l < int(c.J.cols.size()); ++l) F[c.J.cols[l]] += c.J.J(dir - 1, l)*value;
    }
}

void forces(const Model& m, const Config& q, Kinematics& kin, const double* nu, const double* u,
            bool tangents, std::vector<double>& F, Mat& Kt, Mat& Ct, Mat& M) {
    const int n = m.nv;
    F.assign(n, 0.0);
    Kt = Mat(n, n); Ct = Mat(n, n); M = Mat(n, n);
    V3 g = vec(m.g);

    // inertia, gravity and elasticity of each unit
    for (int i = 0; i < m.nU; ++i) {
        int c = m.col(i), ne = m.ne(i), nb = 6 + ne;
        M3 R = q.RR(i);
        if (m.uElastic[i] != 0) {
            Mat Mb, Cb;
            std::vector<double> Fb;
            elasticTerms(m, i, R, &q.e[m.ecol(i)], nu + c, true, tangents, Mb, Fb, Cb);
            for (int a = 0; a < nb; ++a) {
                F[c + a] = Fb[a];
                for (int b = 0; b < nb; ++b) {
                    M(c + a, c + b) = Mb(a, b);
                    if (tangents) Ct(c + a, c + b) = Cb(a, b);
                }
            }
            if (tangents) {
                const double* Kc = m.uData + size_t(m.uOff[i]) + 3*(1 + ne) + 9*(1 + ne)*(1 + ne)
                                   + 3*ne*(1 + ne) + 9*(1 + ne)*ne + 9*ne*(1 + ne) + 9*ne*ne + ne*ne;
                for (int a = 0; a < ne; ++a)
                    for (int b = 0; b < ne; ++b) Kt(c + 6 + a, c + 6 + b) = Kc[a + ne*b];
            }
        } else if (!m.frozen(i)) {
            double mass = m.uM[i];
            M3 J = mat(&m.uJ[9*i]);
            V3 w = vec(nu + c + 3);
            for (int a = 0; a < 3; ++a) {
                M(c + a, c + a) = mass;
                F[c + a] = mass*g[a];
                for (int b = 0; b < 3; ++b) M(c + 3 + a, c + 3 + b) = J(a,b);
            }
            V3 gyro = cross(w, J*w);
            M3 Cw = hat(w)*J - hat(J*w);
            for (int a = 0; a < 3; ++a) {
                F[c + 3 + a] = -gyro[a];
                for (int b = 0; b < 3; ++b) Ct(c + 3 + a, c + 3 + b) = Cw(a,b);
            }
        }
    }

    // springs and dampers on the joint coordinates, Eq. (6.1)
    for (int j = 0; j < m.nJ; ++j) {
        bool any = false;
        for (int i = 0; i < 6; ++i)
            any = any || (m.jFree[i + 6*j] != 0 && (m.jK[i + 6*j] != 0 || m.jC[i + 6*j] != 0));
        if (!any) continue;
        const Joint& J = kin.joint(j);
        const std::vector<int>& cols = J.Jc.cols;
        const int nc = int(cols.size());
        for (int i = 0; i < 6; ++i) {
            double k = m.jK[i + 6*j], c = m.jC[i + 6*j];
            if (m.jFree[i + 6*j] == 0 || (k == 0 && c == 0)) continue;
            double rate = 0;
            for (int l = 0; l < nc; ++l) rate += J.Jc.J(i, l)*nu[cols[l]];
            double f = k*J.coords[i] + c*rate;
            for (int a = 0; a < nc; ++a) {
                double ja = J.Jc.J(i, a);
                if (ja == 0) continue;
                F[cols[a]] -= ja*f;
                for (int b = 0; b < nc; ++b) {
                    double jab = ja*J.Jc.J(i, b);
                    Kt(cols[a], cols[b]) += k*jab;
                    Ct(cols[a], cols[b]) += c*jab;
                }
            }
        }
    }

    // elastic transmissions: spring and damper on the stretch
    std::vector<double> Jd;
    std::vector<int> nz;
    for (int t = 0; t < m.nT; ++t) {
        if (std::isnan(m.tK[t])) continue;
        double k = m.tK[t], c = m.tC[t];
        double delta = kin.stretch(t, Jd), rate = 0;
        nz.clear();
        for (int col = 0; col < n; ++col) if (Jd[col] != 0) { nz.push_back(col); rate += Jd[col]*nu[col]; }
        for (int a : nz) {
            F[a] -= Jd[a]*(k*delta + c*rate);
            for (int b : nz) { Kt(a, b) += k*Jd[a]*Jd[b]; Ct(a, b) += c*Jd[a]*Jd[b]; }
        }
    }

    // inputs
    for (int i = 0; i < m.nIn; ++i) addInput(m, kin, i, u[i], F);
}

void constraints(const Model& m, Kinematics& kin, bool reduce, std::vector<double>& g, Mat& G) {
    const int n = m.nv;
    std::vector<double> gAll;
    std::vector<std::vector<double>> rows;
    std::vector<double> row(n);
    auto addRow = [&](double value) { gAll.push_back(value); rows.push_back(row); };
    auto setRow = [&](const std::vector<int>& cols, const Mat& J, int i) {
        std::fill(row.begin(), row.end(), 0.0);
        for (int l = 0; l < int(cols.size()); ++l) row[cols[l]] = J(i, l);
    };

    // joints: locked translations and rotation constraints
    for (int j = 0; j < m.nJ; ++j) {
        const Joint& J = kin.joint(j);
        for (int i = 0; i < 3; ++i) {
            if (m.jFree[i + 6*j] != 0) continue;
            setRow(J.Jc.cols, J.Jc.J, i);
            addRow(J.coords[i]);
        }
        for (int p = 0; p < int(J.g.size()); ++p) {
            setRow(J.G.cols, J.G.J, p);
            addRow(J.g[p]);
        }
    }

    // rigid transmissions: stretch = 0
    for (int t = 0; t < m.nT; ++t) {
        if (!std::isnan(m.tK[t])) continue;
        double delta = kin.stretch(t, row);
        addRow(delta);
    }

    // supported joint coordinates
    for (int l = 0; l < m.nL; ++l) {
        Coord c = kin.coord(1, int(m.lJoint[l]));
        int dir = int(m.lDir[l]) - 1;
        setRow(c.J.cols, c.J.J, dir);
        addRow(c.v[dir] - m.lValue[l]);
    }

    std::vector<int> pick;
    if (reduce) for (int k = 0; k < m.nKeep; ++k) pick.push_back(int(m.keep[k]) - 1);
    else for (int k = 0; k < int(gAll.size()); ++k) pick.push_back(k);
    g.assign(pick.size(), 0.0);
    G = Mat(int(pick.size()), n);
    for (int k = 0; k < int(pick.size()); ++k) {
        g[k] = gAll[pick[k]];
        for (int col = 0; col < n; ++col) G(k, col) = rows[pick[k]][col];
    }
}

void massMatrix(const Model& m, const Config& q, Mat& M) {
    M = Mat(m.nv, m.nv);
    for (int i = 0; i < m.nU; ++i) {
        int c = m.col(i), nb = 6 + m.ne(i);
        if (m.uElastic[i] != 0) {
            Mat Mb, Cb;
            std::vector<double> Fb;
            elasticTerms(m, i, q.RR(i), &q.e[m.ecol(i)], nullptr, false, false, Mb, Fb, Cb);
            for (int a = 0; a < nb; ++a) for (int b = 0; b < nb; ++b) M(c + a, c + b) = Mb(a, b);
        } else if (!m.frozen(i)) {
            M3 J = mat(&m.uJ[9*i]);
            for (int a = 0; a < 3; ++a) {
                M(c + a, c + a) = m.uM[i];
                for (int b = 0; b < 3; ++b) M(c + 3 + a, c + 3 + b) = J(a,b);
            }
        }
    }
}

std::vector<double> outputs(const Model& m, const Config& q, const double* nu, const double* nuDot) {
    const int n = m.nv;
    Kinematics kin(m, q);
    std::vector<double> y(m.nOut, 0.0);
    double nn = 0;
    for (int i = 0; i < n; ++i) nn += nu[i]*nu[i];
    nn = std::sqrt(nn);
    std::vector<Config> shifted; // q retracted by -+ e*nu, for dJ/dt (made on first use)
    std::vector<Kinematics> kinShifted;
    double e = nn > 0 ? 1e-6/nn : 0;
    for (int i = 0; i < m.nOut; ++i) {
        int kind = int(m.outKind[i]), idx = int(m.outIdx[i]), dir = int(m.outDir[i]) - 1;
        int type = int(m.outType[i]);
        Coord c = kin.coord(kind, idx);
        if (type == 1) { y[i] = c.v[dir]; continue; }
        const double* rate = type == 2 ? nu : nuDot;
        const std::vector<int>& cols = c.J.cols;
        double v = 0;
        for (int l = 0; l < int(cols.size()); ++l) v += c.J.J(dir, l)*rate[cols[l]];
        if (type == 3 && nn > 0) { // + dJ/dt*nu by central differences along nu
            if (shifted.empty()) {
                std::vector<double> dq(n);
                for (int k = 0; k < n; ++k) dq[k] = e*nu[k];
                shifted.push_back(retract(m, q, dq));
                for (int k = 0; k < n; ++k) dq[k] = -e*nu[k];
                shifted.push_back(retract(m, q, dq));
                kinShifted.emplace_back(m, shifted[0]);
                kinShifted.emplace_back(m, shifted[1]);
            }
            Coord cp = kinShifted[0].coord(kind, idx), cm = kinShifted[1].coord(kind, idx);
            for (int l = 0; l < int(cols.size()); ++l)
                v += (cp.J.J(dir, l) - cm.J.J(dir, l))*nu[cols[l]]/(2*e);
        }
        y[i] = v;
    }
    return y;
}

// ---------------------------------------------------------------------------
// the time step (generalised-alpha), as integrate and predict in simulation.m

// Solve A x = b in place (b becomes x) by LU with partial pivoting, as
// MATLAB's backslash for square systems. A is overwritten.
void solve(Mat& A, std::vector<double>& b) {
    const int N = A.r;
    for (int k = 0; k < N; ++k) {
        int p = k;
        double best = std::fabs(A(k, k));
        for (int i = k + 1; i < N; ++i)
            if (std::fabs(A(i, k)) > best) { best = std::fabs(A(i, k)); p = i; }
        if (p != k) {
            for (int j = 0; j < N; ++j) std::swap(A(k, j), A(p, j));
            std::swap(b[k], b[p]);
        }
        double piv = A(k, k);
        for (int i = k + 1; i < N; ++i) {
            double f = A(i, k)/piv;
            if (f == 0) continue;
            A(i, k) = f;
            for (int j = k + 1; j < N; ++j) A(i, j) -= f*A(k, j);
            b[i] -= f*b[k];
        }
    }
    for (int k = N - 1; k >= 0; --k) {
        double v = b[k];
        for (int j = k + 1; j < N; ++j) v -= A(k, j)*b[j];
        b[k] = v/A(k, k);
    }
}

struct Params { double h, alphaM, alphaF, gam, bet, ca, tol; int maxIter; };

// configuration and velocities after the step for the accelerations nuDotNew,
// Eqs. (7.2) and (7.3)
void predict(const Model& m, const Params& P, const Config& q, const std::vector<double>& nu,
             const std::vector<double>& nuDot, const std::vector<double>& a,
             const std::vector<double>& nuDotNew, Config& qNew, std::vector<double>& nuNew,
             std::vector<double>& aNew) {
    const int n = m.nv;
    const double h = P.h;
    aNew.resize(n);
    nuNew.resize(n);
    std::vector<double> dq(n);
    for (int i = 0; i < n; ++i) {
        aNew[i] = ((1 - P.alphaF)*nuDotNew[i] + P.alphaF*nuDot[i] - P.alphaM*a[i])/(1 - P.alphaM);
        dq[i] = h*(nu[i] + h*(0.5 - P.bet)*a[i] + h*P.bet*aNew[i]);
        nuNew[i] = nu[i] + h*(1 - P.gam)*a[i] + h*P.gam*aNew[i];
    }
    qNew = retract(m, q, dq);
}

// the twist angles of q as the branch references (updateTurns)
void updateTurns(const Model& m, Config& q) {
    Kinematics kin(m, q);
    std::vector<double> psiJ(m.nJ), psiR(3*m.nR);
    for (int j = 0; j < m.nJ; ++j) psiJ[j] = kin.joint(j).coords[5];
    for (int k = 0; k < m.nR; ++k) {
        Coord c = kin.coord(2, k + 1);
        for (int i = 0; i < 3; ++i) psiR[3*k + i] = c.v[3 + i];
    }
    q.psiJ = psiJ;
    q.psiR = psiR;
}

// One step from t to t + h: Newton iterations on the new accelerations and
// multipliers, Eqs. (4.6) and (7.4), then the velocities projected onto the
// constraints, Eq. (7.5). Returns the number of iterations and the last change.
// With feedback D (nIn x nOut, or null), the inputs are u + D*(y - y0), y the
// position and velocity outputs at the new state, as in simulation.m.
void step(const Model& m, const Params& P, Config& q, std::vector<double>& nu,
          std::vector<double>& nuDot, std::vector<double>& a, std::vector<double>& lambda,
          const double* u, const double* D, const double* y0, int& iterations, double& change) {
    const int n = m.nv, nc = int(lambda.size());
    const double h = P.h, ck = h*h*P.bet*P.ca, cc = h*P.gam*P.ca;
    std::vector<double> nuDotNew = nuDot, nuNew, aNew, F, g, rhs(n + nc), uIt(u, u + m.nIn);
    std::vector<int> fed; // outputs fed back: position or velocity, with a gain
    if (D)
        for (int j = 0; j < m.nOut; ++j) {
            bool any = false;
            for (int i = 0; i < m.nIn; ++i) any = any || D[i + m.nIn*j] != 0;
            if (any && m.outType[j] != 3) fed.push_back(j);
        }
    Mat Kt, Ct, Kt1, Ct1, M, G;
    Config qNew;
    double previous = INFINITY;
    change = INFINITY;
    int it;
    for (it = 1; it <= P.maxIter; ++it) {
        predict(m, P, q, nu, nuDot, a, nuDotNew, qNew, nuNew, aNew);
        Kinematics kin(m, qNew);
        std::vector<Coord> cy;
        for (int i = 0; i < m.nIn; ++i) uIt[i] = u[i];
        for (int j : fed) {
            cy.push_back(kin.coord(int(m.outKind[j]), int(m.outIdx[j])));
            const Coord& c = cy.back();
            int dir = int(m.outDir[j]) - 1;
            double y = 0;
            if (m.outType[j] == 1) y = c.v[dir];
            else for (int l = 0; l < int(c.J.cols.size()); ++l) y += c.J.J(dir, l)*nuNew[c.J.cols[l]];
            for (int i = 0; i < m.nIn; ++i) uIt[i] += D[i + m.nIn*j]*(y - y0[j]);
        }
        forces(m, qNew, kin, nuNew.data(), uIt.data(), it == 1, F, Kt1, Ct1, M);
        if (it == 1) { // tangents once per step (modified Newton)
            Kt = Kt1; Ct = Ct1;
            // the feedback as a spring and damper: -B*D*dy/dq, -B*D*dy/dnu
            std::vector<double> Bi(n);
            for (int i = 0; i < m.nIn && !fed.empty(); ++i) {
                std::fill(Bi.begin(), Bi.end(), 0.0);
                addInput(m, kin, i, 1.0, Bi);
                for (int k = 0; k < int(fed.size()); ++k) {
                    int j = fed[k], dir = int(m.outDir[j]) - 1;
                    double d = D[i + m.nIn*j];
                    if (d == 0) continue;
                    Mat& T = m.outType[j] == 1 ? Kt : Ct;
                    const SJ& J = cy[k].J;
                    for (int r = 0; r < n; ++r) {
                        if (Bi[r] == 0) continue;
                        for (int l = 0; l < int(J.cols.size()); ++l) T(r, J.cols[l]) -= Bi[r]*d*J.J(dir, l);
                    }
                }
            }
        }
        constraints(m, kin, true, g, G);
        if (int(g.size()) != nc) mexErrMsgIdAndTxt("fmbd:kernel", "lambda has %d values, %d constraints.", nc, int(g.size()));

        // residual, Eq. (4.6), and iteration matrix, Eq. (7.4)
        Mat S(n + nc, n + nc);
        for (int i = 0; i < n; ++i) {
            double r = -F[i];
            for (int j = 0; j < n; ++j) {
                r += M(i, j)*nuDotNew[j];
                S(i, j) = M(i, j) + cc*Ct(i, j) + ck*Kt(i, j);
            }
            for (int k = 0; k < nc; ++k) { r += G(k, i)*lambda[k]; S(i, n + k) = G(k, i); S(n + k, i) = G(k, i); }
            rhs[i] = -r;
        }
        for (int k = 0; k < nc; ++k) rhs[n + k] = -g[k]/ck;
        solve(S, rhs); // dx = -S\residual
        double dn = 0, nd = 0;
        for (int i = 0; i < n; ++i) { nuDotNew[i] += rhs[i]; dn += rhs[i]*rhs[i]; }
        for (int k = 0; k < nc; ++k) lambda[k] += rhs[n + k];
        for (int i = 0; i < n; ++i) nd += nuDotNew[i]*nuDotNew[i];
        change = std::sqrt(dn)/(1 + std::sqrt(nd));
        bool converged = change <= P.tol;
        bool atRoundOff = change >= previous && change < 1e3*P.tol;
        if (converged || atRoundOff) break;
        previous = change;
    }
    iterations = std::min(it, P.maxIter);

    // accept the step, and keep the twist angles continuous
    predict(m, P, q, nu, nuDot, a, nuDotNew, qNew, nuNew, aNew);
    q = qNew;
    nu = nuNew;
    a = aNew;
    nuDot = nuDotNew;
    updateTurns(m, q);

    // project the velocities onto the constraints, Eq. (7.5)
    if (nc > 0) {
        Kinematics kin(m, q);
        constraints(m, kin, true, g, G);
        massMatrix(m, q, M);
        Mat S(n + nc, n + nc);
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) S(i, j) = M(i, j);
        for (int k = 0; k < nc; ++k) {
            double Gnu = 0;
            for (int i = 0; i < n; ++i) { S(i, n + k) = G(k, i); S(n + k, i) = G(k, i); Gnu += G(k, i)*nu[i]; }
            rhs[n + k] = -Gnu;
        }
        solve(S, rhs);
        for (int i = 0; i < n; ++i) nu[i] += rhs[i];
    }
}

// a copy of the configuration struct q with r, R, e, psiJ and psiR replaced
mxArray* configToMx(const mxArray* qIn, const Config& q) {
    mxArray* out = mxDuplicateArray(qIn);
    const char* names[5] = {"r", "R", "e", "psiJ", "psiR"};
    const std::vector<double>* values[5] = {&q.r, &q.R, &q.e, &q.psiJ, &q.psiR};
    for (int f = 0; f < 5; ++f) {
        mxArray* a = mxGetField(out, 0, names[f]);
        if (!a || mxGetNumberOfElements(a) != values[f]->size()) continue;
        if (!values[f]->empty()) std::memcpy(mxGetDoubles(a), values[f]->data(), values[f]->size()*sizeof(double));
    }
    return out;
}

// ---------------------------------------------------------------------------
// MEX interface

mxArray* toMx(const std::vector<double>& v) {
    mxArray* a = mxCreateDoubleMatrix(v.size(), 1, mxREAL);
    if (!v.empty()) std::memcpy(mxGetDoubles(a), v.data(), v.size()*sizeof(double));
    return a;
}
mxArray* toMx(const Mat& A) {
    mxArray* a = mxCreateDoubleMatrix(A.r, A.c, mxREAL);
    if (!A.d.empty()) std::memcpy(mxGetDoubles(a), A.d.data(), A.d.size()*sizeof(double));
    return a;
}
const double* vecArg(const mxArray* a, int n, const char* name) {
    if (!mxIsDouble(a) || mxIsComplex(a) || int(mxGetNumberOfElements(a)) != n)
        mexErrMsgIdAndTxt("fmbd:kernel", "%s must be a real vector with %d values.", name, n);
    return n ? mxGetDoubles(a) : nullptr;
}

} // namespace

// Interface version: raise it with every change to the commands or the
// packed model, together with kernelVersion in build.m.
constexpr int kVersion = 3;

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (nrhs == 1 && mxIsChar(prhs[0])) { // fmbdKernel('version')
        plhs[0] = mxCreateDoubleScalar(kVersion);
        return;
    }
    if (nrhs < 3 || !mxIsChar(prhs[0]))
        mexErrMsgIdAndTxt("fmbd:kernel", "Usage: fmbdKernel(command, P, q, ...).");
    char buf[32];
    mxGetString(prhs[0], buf, sizeof(buf));
    const std::string cmd(buf);
    const Model m(prhs[1]);
    const Config q = readConfig(m, prhs[2]);
    const int n = m.nv;

    if (cmd == "eval" || cmd == "forces") {
        if (nrhs < 6) mexErrMsgIdAndTxt("fmbd:kernel", "%s needs P, q, nu, u, tangents.", buf);
        const double* nu = vecArg(prhs[3], n, "nu");
        const double* u = vecArg(prhs[4], m.nIn, "u");
        bool tangents = mxIsLogicalScalarTrue(prhs[5]) || (mxIsDouble(prhs[5]) && mxGetScalar(prhs[5]) != 0);
        Kinematics kin(m, q);
        std::vector<double> F;
        Mat Kt, Ct, M;
        forces(m, q, kin, nu, u, tangents, F, Kt, Ct, M);
        plhs[0] = toMx(F);
        if (nlhs > 1) plhs[1] = toMx(Kt);
        if (nlhs > 2) plhs[2] = toMx(Ct);
        if (nlhs > 3) plhs[3] = toMx(M);
        if (cmd == "eval" && nlhs > 4) {
            std::vector<double> g;
            Mat G;
            constraints(m, kin, true, g, G);
            plhs[4] = toMx(g);
            if (nlhs > 5) plhs[5] = toMx(G);
        }
    } else if (cmd == "constraints") {
        bool reduce = nrhs < 4 || mxIsLogicalScalarTrue(prhs[3]) ||
                      (mxIsDouble(prhs[3]) && mxGetScalar(prhs[3]) != 0);
        Kinematics kin(m, q);
        std::vector<double> g;
        Mat G;
        constraints(m, kin, reduce, g, G);
        plhs[0] = toMx(g);
        if (nlhs > 1) plhs[1] = toMx(G);
    } else if (cmd == "mass") {
        Mat M;
        massMatrix(m, q, M);
        plhs[0] = toMx(M);
    } else if (cmd == "outputs") {
        if (nrhs < 5) mexErrMsgIdAndTxt("fmbd:kernel", "outputs needs P, q, nu, nuDot.");
        plhs[0] = toMx(outputs(m, q, vecArg(prhs[3], n, "nu"), vecArg(prhs[4], n, "nuDot")));
    } else if (cmd == "step") {
        if (nrhs < 9) mexErrMsgIdAndTxt("fmbd:kernel", "step needs P, q, nu, nuDot, a, lambda, u, params.");
        const double* nu0 = vecArg(prhs[3], n, "nu");
        const double* nd0 = vecArg(prhs[4], n, "nuDot");
        const double* a0 = vecArg(prhs[5], n, "a");
        int nc = int(mxGetNumberOfElements(prhs[6]));
        const double* l0 = vecArg(prhs[6], nc, "lambda");
        const double* u = vecArg(prhs[7], m.nIn, "u");
        const double* pp = vecArg(prhs[8], 8, "params");
        Params P{pp[0], pp[1], pp[2], pp[3], pp[4], pp[5], pp[6], int(pp[7])};
        Config qs = q;
        std::vector<double> nu(nu0, nu0 + n), nuDot(nd0, nd0 + n), a(a0, a0 + n), lambda(l0, l0 + nc);
        const double *D = nullptr, *y0 = nullptr; // optional implicit feedback
        if (nrhs > 10 && !mxIsEmpty(prhs[9])) {
            D = vecArg(prhs[9], m.nIn*m.nOut, "D");
            y0 = vecArg(prhs[10], m.nOut, "y0");
        }
        int iterations;
        double change;
        step(m, P, qs, nu, nuDot, a, lambda, u, D, y0, iterations, change);
        plhs[0] = configToMx(prhs[2], qs);
        if (nlhs > 1) plhs[1] = toMx(nu);
        if (nlhs > 2) plhs[2] = toMx(nuDot);
        if (nlhs > 3) plhs[3] = toMx(a);
        if (nlhs > 4) plhs[4] = toMx(lambda);
        if (nlhs > 5) {
            plhs[5] = mxCreateDoubleMatrix(1, 2, mxREAL);
            mxGetDoubles(plhs[5])[0] = iterations;
            mxGetDoubles(plhs[5])[1] = change;
        }
        if (nlhs > 6) plhs[6] = toMx(outputs(m, qs, nu.data(), nuDot.data()));
    } else if (cmd == "coord") {
        if (nrhs < 5) mexErrMsgIdAndTxt("fmbd:kernel", "coord needs P, q, kind, idx.");
        Kinematics kin(m, q);
        Coord c = kin.coord(int(mxGetScalar(prhs[3])), int(mxGetScalar(prhs[4])));
        mxArray* v = mxCreateDoubleMatrix(c.n, 1, mxREAL);
        mxArray* J = mxCreateDoubleMatrix(c.n, n, mxREAL);
        for (int i = 0; i < c.n; ++i) {
            mxGetDoubles(v)[i] = c.v[i];
            for (int l = 0; l < int(c.J.cols.size()); ++l)
                mxGetDoubles(J)[i + size_t(c.n)*c.J.cols[l]] = c.J.J(i, l);
        }
        plhs[0] = v;
        if (nlhs > 1) plhs[1] = J; else mxDestroyArray(J);
    } else if (cmd == "stretch") {
        if (nrhs < 4) mexErrMsgIdAndTxt("fmbd:kernel", "stretch needs P, q, t.");
        int t = int(mxGetScalar(prhs[3])) - 1;
        if (t < 0 || t >= m.nT) mexErrMsgIdAndTxt("fmbd:kernel", "No transmission %d.", t + 1);
        Kinematics kin(m, q);
        std::vector<double> Jd;
        double delta = kin.stretch(t, Jd);
        plhs[0] = mxCreateDoubleScalar(delta);
        if (nlhs > 1) {
            plhs[1] = mxCreateDoubleMatrix(1, n, mxREAL);
            for (int col = 0; col < n && col < int(Jd.size()); ++col) mxGetDoubles(plhs[1])[col] = Jd[col];
        }
    } else if (cmd == "stiffness") {
        if (nrhs < 7) mexErrMsgIdAndTxt("fmbd:kernel", "stiffness needs P, q, nu, u, lambda, cols.");
        const double* nu = vecArg(prhs[3], n, "nu");
        const double* u = vecArg(prhs[4], m.nIn, "u");
        int nc = int(mxGetNumberOfElements(prhs[5]));
        const double* lambda = vecArg(prhs[5], nc, "lambda");
        int ncols = int(mxGetNumberOfElements(prhs[6]));
        const double* cols = vecArg(prhs[6], ncols, "cols");
        const double e = 1e-5; // ~ eps^(1/3), as stiffness.m
        Mat K(n, n), Kt, Ct, M, G;
        std::vector<double> F, g, dq(n, 0.0), r[2];
        for (int k = 0; k < ncols; ++k) {
            int j = int(cols[k]) - 1;
            if (j < 0 || j >= n) mexErrMsgIdAndTxt("fmbd:kernel", "Column %d out of range.", j + 1);
            for (int side = 0; side < 2; ++side) {
                dq[j] = side == 0 ? e : -e;
                Config qs = retract(m, q, dq);
                Kinematics kin(m, qs);
                forces(m, qs, kin, nu, u, false, F, Kt, Ct, M);
                constraints(m, kin, true, g, G);
                if (int(g.size()) != nc) mexErrMsgIdAndTxt("fmbd:kernel", "lambda has %d values, %d constraints.", nc, int(g.size()));
                r[side] = F;
                for (int c = 0; c < nc; ++c)
                    for (int i = 0; i < n; ++i) r[side][i] -= G(c, i)*lambda[c];
            }
            dq[j] = 0;
            for (int i = 0; i < n; ++i) K(i, j) = -(r[0][i] - r[1][i])/(2*e);
        }
        plhs[0] = toMx(K);
    } else if (cmd == "retract") {
        if (nrhs < 4) mexErrMsgIdAndTxt("fmbd:kernel", "retract needs P, q, dq.");
        const double* dq = vecArg(prhs[3], n, "dq");
        Config p = retract(m, q, std::vector<double>(dq, dq + n));
        plhs[0] = configToMx(prhs[2], p);
    } else if (cmd == "turns") {
        Kinematics kin(m, q);
        mxArray* pj = mxCreateDoubleMatrix(1, m.nJ, mxREAL);
        for (int j = 0; j < m.nJ; ++j) mxGetDoubles(pj)[j] = kin.joint(j).coords[5];
        mxArray* pr = mxCreateDoubleMatrix(3, m.nR, mxREAL);
        for (int k = 0; k < m.nR; ++k) {
            Coord c = kin.coord(2, k + 1);
            for (int i = 0; i < 3; ++i) mxGetDoubles(pr)[3*k + i] = c.v[3 + i];
        }
        plhs[0] = pj;
        if (nlhs > 1) plhs[1] = pr; else mxDestroyArray(pr);
    } else {
        mexErrMsgIdAndTxt("fmbd:kernel", "Unknown command %s.", buf);
    }
}
