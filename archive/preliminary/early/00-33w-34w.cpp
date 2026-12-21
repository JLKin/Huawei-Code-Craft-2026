// Full file with GJK + EPA (2D) integrated.
// Replaces the SAT-driven distanceByGJKPath with a proper GJK intersection test
// and EPA penetration-vector solver. Kept original code structure and preprocessing switch.
//
// Notes:
// - Preprocessing still builds gjkPartsA / gjkPartsB and gjkPairs.
// - distanceByGJKPath(v) now runs GJK per candidate convex pair and, if intersecting,
//   runs EPA to compute minimal translation vector (apply to polyB) to separate.
// - If no intersection for all pairs, returns {0,0} (same semantic as original).
// - Tuning constants: GJK_MAX_ITERS, EPA_MAX_ITERS, EPA_EPS.

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <vector>

using namespace std;

using Real = double;
static const Real EPS = 1e-12;
static const Real EPS_BOUNDARY = 1e-10;
static const Real EPS_ZERO = 5e-8;
static const Real INF = 1e100;

struct Vec2 {
    Real x, y;
    Vec2(Real x = 0, Real y = 0) : x(x), y(y) {}
    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(Real s) const { return {x * s, y * s}; }
    Vec2 operator/(Real s) const { return {x / s, y / s}; }
    Vec2 operator-() const { return {-x, -y}; }
    bool operator==(const Vec2& o) const {
        return fabs(x - o.x) <= EPS_BOUNDARY && fabs(y - o.y) <= EPS_BOUNDARY;
    }
    Real dot(const Vec2& o) const { return x * o.x + y * o.y; }
    Real cross(const Vec2& o) const { return x * o.y - y * o.x; }
    Real len2() const { return x * x + y * y; }
    Real len() const { return sqrt(len2()); }
};

static inline int sgn(Real v, Real eps = EPS) {
    if (v > eps) return 1;
    if (v < -eps) return -1;
    return 0;
}

struct AABB {
    Real xmin, ymin, xmax, ymax;
    AABB() : xmin(INF), ymin(INF), xmax(-INF), ymax(-INF) {}
    void add(const Vec2& p) {
        xmin = min(xmin, p.x);
        ymin = min(ymin, p.y);
        xmax = max(xmax, p.x);
        ymax = max(ymax, p.y);
    }
    bool valid() const { return xmin <= xmax + EPS_BOUNDARY && ymin <= ymax + EPS_BOUNDARY; }
    bool contains(const Vec2& p, Real eps = EPS_BOUNDARY) const {
        return p.x >= xmin - eps && p.x <= xmax + eps && p.y >= ymin - eps && p.y <= ymax + eps;
    }
    bool overlaps(const AABB& o) const {
        return xmin <= o.xmax + EPS_BOUNDARY && xmax >= o.xmin - EPS_BOUNDARY &&
               ymin <= o.ymax + EPS_BOUNDARY && ymax >= o.ymin - EPS_BOUNDARY;
    }
};

struct Seg { Vec2 a, b; };

struct VKey {
    long long x = 0, y = 0;
    bool operator==(const VKey& o) const { return x == o.x && y == o.y; }
};

struct VKeyHash {
    size_t operator()(const VKey& k) const {
        return (size_t)k.x * 1315423911u ^ (size_t)k.y * 2654435761u;
    }
};

static inline Real cross(const Vec2& a, const Vec2& b, const Vec2& c) {
    return (b - a).cross(c - a);
}

Real polygonArea(const vector<Vec2>& poly) {
    Real area = 0;
    int n = (int)poly.size();
    for (int i = 0; i < n; ++i) area += poly[i].cross(poly[(i + 1) % n]);
    return area * 0.5;
}

bool pointOnSeg(const Vec2& a, const Vec2& b, const Vec2& p, Real eps = EPS_BOUNDARY) {
    Vec2 ab = b - a, ap = p - a, bp = p - b;
    if (fabs(ab.cross(ap)) > eps) return false;
    return ap.dot(bp) <= eps;
}

Vec2 closestPointOnSeg(const Vec2& a, const Vec2& b, const Vec2& p) {
    Vec2 ab = b - a;
    Real d = ab.len2();
    if (d <= EPS * EPS) return a;
    Real t = (p - a).dot(ab) / d;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    return a + ab * t;
}

inline Real pointAABBDist2(const Vec2& p, const AABB& box) {
    Real dx = 0.0, dy = 0.0;
    if (p.x < box.xmin) dx = box.xmin - p.x;
    else if (p.x > box.xmax) dx = p.x - box.xmax;
    if (p.y < box.ymin) dy = box.ymin - p.y;
    else if (p.y > box.ymax) dy = p.y - box.ymax;
    return dx * dx + dy * dy;
}

vector<Vec2> normalizePolygon(vector<Vec2> poly) {
    vector<Vec2> v;
    for (const auto& p : poly) {
        if (v.empty() || !(p == v.back())) v.push_back(p);
    }
    if (v.size() >= 2 && v.front() == v.back()) v.pop_back();

    bool changed = true;
    while (changed && v.size() >= 3) {
        changed = false;
        vector<Vec2> nv;
        int n = (int)v.size();
        for (int i = 0; i < n; ++i) {
            Vec2 a = v[(i + n - 1) % n];
            Vec2 b = v[i];
            Vec2 c = v[(i + 1) % n];
            if ((b - a).len2() <= EPS * EPS) {
                changed = true;
                continue;
            }
            if (fabs((b - a).cross(c - b)) <= EPS_BOUNDARY && (c - a).len2() > EPS * EPS) {
                changed = true;
                continue;
            }
            nv.push_back(b);
        }
        v.swap(nv);
    }
    if (v.size() >= 3 && polygonArea(v) < 0) reverse(v.begin(), v.end());
    return v;
}

bool isConvex(const vector<Vec2>& poly) {
    int n = (int)poly.size();
    if (n < 3) return false;
    for (int i = 0; i < n; ++i) {
        if (cross(poly[i], poly[(i + 1) % n], poly[(i + 2) % n]) < -EPS_BOUNDARY) return false;
    }
    return true;
}

bool pointInConvex(const vector<Vec2>& poly, const Vec2& p) {
    int n = (int)poly.size();
    if (n < 3) return false;
    if (pointOnSeg(poly[0], poly[1], p) || pointOnSeg(poly[0], poly[n - 1], p)) return true;
    Vec2 A = poly[0];
    if ((poly[1] - A).cross(p - A) < -EPS_BOUNDARY) return false;
    if ((poly[n - 1] - A).cross(p - A) > EPS_BOUNDARY) return false;
    int lo = 1, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) >> 1;
        if ((poly[mid] - A).cross(p - A) >= -EPS_BOUNDARY) lo = mid;
        else hi = mid;
    }
    return cross(poly[lo], poly[hi], p) >= -EPS_BOUNDARY;
}

bool pointStrictlyInConvex(const vector<Vec2>& poly, const Vec2& p) {
    int n = (int)poly.size();
    for (int i = 0; i < n; ++i) {
        if (cross(poly[i], poly[(i + 1) % n], p) <= EPS_BOUNDARY) return false;
    }
    return true;
}

struct Triangle { int a, b, c; };

static inline bool pointInTriangleStrict(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& p) {
    Real d1 = cross(a, b, p);
    Real d2 = cross(b, c, p);
    Real d3 = cross(c, a, p);
    return d1 > EPS_BOUNDARY && d2 > EPS_BOUNDARY && d3 > EPS_BOUNDARY;
}

vector<Triangle> earClipTriangulate(const vector<Vec2>& poly) {
    int n = (int)poly.size();
    vector<Triangle> tris;
    if (n < 3) return tris;
    vector<int> idx(n);
    iota(idx.begin(), idx.end(), 0);

    auto isEar = [&](int prev, int curr, int next, const vector<int>& ids) -> bool {
        Vec2 a = poly[ids[prev]], b = poly[ids[curr]], c = poly[ids[next]];
        if (cross(a, b, c) < -EPS_BOUNDARY) return false;
        for (int i = 0; i < (int)ids.size(); ++i) {
            if (i == prev || i == curr || i == next) continue;
            if (pointInTriangleStrict(a, b, c, poly[ids[i]])) return false;
        }
        return true;
    };

    int guard = 0;
    while ((int)idx.size() > 3 && guard <= n * n) {
        ++guard;
        int sz = (int)idx.size();
        bool found = false;
        for (int i = 0; i < sz; ++i) {
            int prev = (i + sz - 1) % sz;
            int next = (i + 1) % sz;
            if (isEar(prev, i, next, idx)) {
                tris.push_back({idx[prev], idx[i], idx[next]});
                idx.erase(idx.begin() + i);
                found = true;
                break;
            }
        }
        if (!found) break;
    }
    if ((int)idx.size() == 3) tris.push_back({idx[0], idx[1], idx[2]});
    return tris;
}

vector<vector<Vec2>> convexDecompose(const vector<Vec2>& poly) {
    if (isConvex(poly)) return {poly};
    auto tris = earClipTriangulate(poly);
    if (tris.empty()) return {poly};

    int n = (int)poly.size();
    vector<vector<int>> parts;
    for (auto& t : tris) parts.push_back({t.a, t.b, t.c});

    auto isOrigEdge = [&](int u, int v) -> bool {
        return v == (u + 1) % n || u == (v + 1) % n;
    };

    bool changed = true;
    while (changed) {
        changed = false;
        for (int i = 0; i < (int)parts.size() && !changed; ++i) {
            for (int j = i + 1; j < (int)parts.size() && !changed; ++j) {
                int nA = (int)parts[i].size(), nB = (int)parts[j].size();
                for (int a = 0; a < nA && !changed; ++a) {
                    int u = parts[i][a], v = parts[i][(a + 1) % nA];
                    if (isOrigEdge(u, v)) continue;
                    for (int b = 0; b < nB; ++b) {
                        if (parts[j][b] == v && parts[j][(b + 1) % nB] == u) {
                            vector<int> merged;
                            for (int k = (a + 1) % nA;; k = (k + 1) % nA) {
                                merged.push_back(parts[i][k]);
                                if (parts[i][k] == u) break;
                            }
                            for (int k = (b + 1) % nB;; k = (k + 1) % nB) {
                                merged.push_back(parts[j][k]);
                                if (parts[j][k] == v) break;
                            }
                            vector<int> compact;
                            for (int id : merged) {
                                if (compact.empty() || compact.back() != id) compact.push_back(id);
                            }
                            if (compact.size() >= 2 && compact.front() == compact.back()) compact.pop_back();
                            bool ok = compact.size() >= 3;
                            for (int k = 0; k < (int)compact.size() && ok; ++k) {
                                Vec2 pa = poly[compact[k]];
                                Vec2 pb = poly[compact[(k + 1) % compact.size()]];
                                Vec2 pc = poly[compact[(k + 2) % compact.size()]];
                                if (cross(pa, pb, pc) < -EPS_BOUNDARY) ok = false;
                            }
                            if (ok) {
                                parts[i] = compact;
                                parts.erase(parts.begin() + j);
                                changed = true;
                            }
                            break;
                        }
                    }
                }
            }
        }
    }

    vector<vector<Vec2>> res;
    for (auto& part : parts) {
        vector<Vec2> verts;
        for (int id : part) verts.push_back(poly[id]);
        verts = normalizePolygon(verts);
        if (verts.size() >= 3) res.push_back(verts);
    }
    return res;
}

int bottomIdx(const vector<Vec2>& poly) {
    int idx = 0;
    for (int i = 1; i < (int)poly.size(); ++i) {
        if (poly[i].y < poly[idx].y - EPS_BOUNDARY ||
            (fabs(poly[i].y - poly[idx].y) <= EPS_BOUNDARY && poly[i].x < poly[idx].x)) idx = i;
    }
    return idx;
}

vector<Vec2> minkowskiSumConvex(const vector<Vec2>& P0, const vector<Vec2>& Q0) {
    vector<Vec2> P = normalizePolygon(P0), Q = normalizePolygon(Q0);
    int np = (int)P.size(), nq = (int)Q.size();
    if (np == 0 || nq == 0) return {};
    int ip = bottomIdx(P), iq = bottomIdx(Q);

    vector<Vec2> result;
    int cp = 0, cq = 0;
    while (cp < np || cq < nq) {
        result.push_back(P[ip % np] + Q[iq % nq]);
        Vec2 ep = P[(ip + 1) % np] - P[ip % np];
        Vec2 eq = Q[(iq + 1) % nq] - Q[iq % nq];
        Real cr = ep.cross(eq);
        if (cr > EPS_BOUNDARY) { ++ip; ++cp; }
        else if (cr < -EPS_BOUNDARY) { ++iq; ++cq; }
        else { ++ip; ++cp; ++iq; ++cq; }
    }
    return normalizePolygon(result);
}

struct Grid {
    Real cellSize = 1;
    Real ox = 0, oy = 0;
    int nx = 1, ny = 1;
    vector<vector<int>> cells;

    void build(const vector<AABB>& boxes, const AABB& total, int targetCells = 200) {
        Real w = max((Real)1e-6, total.xmax - total.xmin);
        Real h = max((Real)1e-6, total.ymax - total.ymin);
        cellSize = max(max(w, h) / (Real)targetCells, (Real)1e-6);
        ox = total.xmin; oy = total.ymin;
        nx = max(1, (int)ceil(w / cellSize) + 1);
        ny = max(1, (int)ceil(h / cellSize) + 1);
        if ((long long)nx * ny > 500000LL) {
            cellSize = max(max(w, h) / 300.0, (Real)1e-6);
            nx = max(1, (int)ceil(w / cellSize) + 1);
            ny = max(1, (int)ceil(h / cellSize) + 1);
        }
        cells.assign(nx * ny, {});
        for (int i = 0; i < (int)boxes.size(); ++i) {
            int x0 = max(0, (int)floor((boxes[i].xmin - ox) / cellSize));
            int x1 = min(nx - 1, (int)floor((boxes[i].xmax - ox) / cellSize));
            int y0 = max(0, (int)floor((boxes[i].ymin - oy) / cellSize));
            int y1 = min(ny - 1, (int)floor((boxes[i].ymax - oy) / cellSize));
            for (int x = x0; x <= x1; ++x)
                for (int y = y0; y <= y1; ++y)
                    cells[x * ny + y].push_back(i);
        }
    }

    void query(const Vec2& p, Real radius, vector<int>& out) const {
        int x0 = max(0, (int)floor((p.x - radius - ox) / cellSize));
        int x1 = min(nx - 1, (int)floor((p.x + radius - ox) / cellSize));
        int y0 = max(0, (int)floor((p.y - radius - oy) / cellSize));
        int y1 = min(ny - 1, (int)floor((p.y + radius - oy) / cellSize));
        for (int x = x0; x <= x1; ++x)
            for (int y = y0; y <= y1; ++y)
                for (int idx : cells[x * ny + y]) out.push_back(idx);
    }

    const vector<int>& getCell(const Vec2& p) const {
        static const vector<int> empty;
        int cx = (int)floor((p.x - ox) / cellSize);
        int cy = (int)floor((p.y - oy) / cellSize);
        if (cx < 0 || cx >= nx || cy < 0 || cy >= ny) return empty;
        return cells[cx * ny + cy];
    }
};

// GJK path switching (flag/threshold kept from your design)
bool useGJKPath = false;                                        
const long long GJK_PAIR_THRESHOLD = 100; // tune as needed

// GJK-path storage
vector<vector<Vec2>> gjkPartsA;         // convex parts of polyA (for GJK path)
vector<vector<Vec2>> gjkPartsB;         // convex parts of original polyB (not Bprime)
vector<AABB> gjkPartsAABBs;
vector<AABB> gjkPartsBABBs;
vector<pair<int, int>> gjkPairs;

int n1, n2, m;
vector<Vec2> polyA, polyB, queries;
Vec2 refB;

bool convexA = false, convexBPrime = false, bothConvex = false;
vector<Vec2> singleNFP;
AABB convexNFPBox;
vector<Real> convexAx, convexAy;
vector<Real> convexDx, convexDy;
vector<Real> convexInvLen2;
vector<Real> convexNx, convexNy, convexC;

vector<vector<Vec2>> subNFPs;
vector<AABB> subAABBs;
AABB totalAABB;
Grid polyGrid;
vector<int> polySeenStamp;
int polyStampToken = 1;
vector<Seg> boundarySegs;
vector<Vec2> boundaryDirs;
vector<Real> boundaryInvLen2;
vector<AABB> boundaryBoxes;
AABB segBB;
Grid segGrid;
vector<int> segSeenStamp;
int segStampToken = 1;
bool useExactNearest = false;
bool useBVHNearest = false;
bool useLoopTopologyInside = false;
Real segGridAvgOcc = 0;
int segGridMaxOcc = 0;
vector<vector<Vec2>> boundaryLoops;
vector<AABB> boundaryLoopBoxes;
vector<Vec2> loopEdgeA, loopEdgeB;
vector<Real> loopEdgeXMin, loopEdgeXMax, loopEdgeYMin, loopEdgeYMax;
vector<Real> loopEdgeDX, loopEdgeDY, loopEdgeSlope;
vector<char> loopEdgeCanCross;
vector<vector<int>> loopEdgeBuckets;
Real loopBucketY0 = 0, loopBucketInv = 1;
int loopBucketCount = 0;

struct SegBVHNode {
    AABB box;
    int left = -1, right = -1;
    int begin = 0, end = 0; // [begin, end) in segOrder for leaf
};
vector<int> segOrder;
vector<SegBVHNode> segBVH;
int segBVHRoot = -1;

inline void dedupWithStamp(const vector<int>& src, vector<int>& seen, int& stamp, vector<int>& out) {
    out.clear();
    if (src.empty() || seen.empty()) return;
    ++stamp;
    if (stamp == INT_MAX) {
        fill(seen.begin(), seen.end(), 0);
        stamp = 1;
    }
    for (int idx : src) {
        if (seen[idx] == stamp) continue;
        seen[idx] = stamp;
        out.push_back(idx);
    }
}

inline int nextStamp(vector<int>& seen, int& stamp) {
    ++stamp;
    if (stamp == INT_MAX) {
        fill(seen.begin(), seen.end(), 0);
        stamp = 1;
    }
    return stamp;
}

pair<Real, Real> segInsideConvex(const Vec2& sa, const Vec2& sb, const vector<Vec2>& poly) {
    Real tEnter = 0, tExit = 1;
    Vec2 d = sb - sa;
    for (int i = 0, n = (int)poly.size(); i < n; ++i) {
        Vec2 e = poly[(i + 1) % n] - poly[i];
        Real num = e.cross(sa - poly[i]);
        Real den = e.cross(d);
        if (fabs(den) <= EPS) {
            if (num < EPS_BOUNDARY) return {1, 0};
        } else if (den > 0) {
            tEnter = max(tEnter, (-num + EPS_BOUNDARY) / den);
        } else {
            tExit = min(tExit, (-num - EPS_BOUNDARY) / den);
        }
        if (tEnter >= tExit - EPS) return {1, 0};
    }
    return {max((Real)0, tEnter), min((Real)1, tExit)};
}

void addBoundarySeg(const Vec2& a, const Vec2& b) {
    Vec2 d = b - a;
    Real l2 = d.len2();
    if (l2 <= EPS * EPS) return;
    boundarySegs.push_back({a, b});
    boundaryDirs.push_back(d);
    boundaryInvLen2.push_back((Real)1.0 / l2);
    AABB box;
    box.add(a); box.add(b);
    boundaryBoxes.push_back(box);
    segBB.add(a); segBB.add(b);
}

void rebuildBoundaryCaches() {
    vector<Seg> filtered;
    filtered.reserve(boundarySegs.size());
    for (const auto& s : boundarySegs) {
        if ((s.b - s.a).len2() > EPS * EPS) filtered.push_back(s);
    }
    boundarySegs.swap(filtered);

    boundaryDirs.clear();
    boundaryInvLen2.clear();
    boundaryBoxes.clear();
    segBB = AABB();

    boundaryDirs.reserve(boundarySegs.size());
    boundaryInvLen2.reserve(boundarySegs.size());
    boundaryBoxes.reserve(boundarySegs.size());
    for (const auto& s : boundarySegs) {
        Vec2 d = s.b - s.a;
        Real l2 = d.len2();
        if (l2 <= EPS * EPS) continue;
        boundaryDirs.push_back(d);
        boundaryInvLen2.push_back((Real)1.0 / l2);
        AABB box;
        box.add(s.a);
        box.add(s.b);
        boundaryBoxes.push_back(box);
        segBB.add(s.a);
        segBB.add(s.b);
    }
}

void mergeCollinearBoundarySegments() {
    if (boundarySegs.size() < 3) return;

    Real scale = 1.0;
    if (segBB.valid()) {
        scale = max(scale, segBB.xmax - segBB.xmin);
        scale = max(scale, segBB.ymax - segBB.ymin);
    }
    Real step = max((Real)1e-10, scale * (Real)1e-9);
    Real invStep = (Real)1.0 / step;

    auto keyOf = [&](const Vec2& p) -> VKey {
        return {(long long)llround(p.x * invStep), (long long)llround(p.y * invStep)};
    };

    for (int iter = 0; iter < 10; ++iter) {
        int n = (int)boundarySegs.size();
        if (n < 3) break;
        vector<VKey> ka(n), kb(n);
        unordered_map<VKey, vector<int>, VKeyHash> inc;
        inc.reserve((size_t)n * 3);

        for (int i = 0; i < n; ++i) {
            ka[i] = keyOf(boundarySegs[i].a);
            kb[i] = keyOf(boundarySegs[i].b);
            inc[ka[i]].push_back(i);
            inc[kb[i]].push_back(i);
        }

        vector<char> dead(n, 0);
        bool changed = false;

        for (const auto& it : inc) {
            const auto& v = it.second;
            if (v.size() != 2) continue;
            int i = v[0], j = v[1];
            if (i == j || dead[i] || dead[j]) continue;

            bool iAtA = (ka[i] == it.first);
            bool jAtA = (ka[j] == it.first);
            Vec2 p = iAtA ? boundarySegs[i].a : boundarySegs[i].b;
            Vec2 io = iAtA ? boundarySegs[i].b : boundarySegs[i].a;
            Vec2 jo = jAtA ? boundarySegs[j].b : boundarySegs[j].a;
            Vec2 u = io - p, w = jo - p;
            Real lu2 = u.len2(), lw2 = w.len2();
            if (lu2 <= EPS * EPS || lw2 <= EPS * EPS) continue;

            Real cr = u.cross(w);
            if (cr * cr > (Real)1e-20 * lu2 * lw2) continue;
            if (u.dot(w) >= -EPS_BOUNDARY) continue;

            boundarySegs[i] = {io, jo};
            dead[j] = 1;
            changed = true;
        }

        if (!changed) break;

        vector<Seg> next;
        next.reserve(boundarySegs.size());
        for (int i = 0; i < (int)boundarySegs.size(); ++i) {
            if (!dead[i]) next.push_back(boundarySegs[i]);
        }
        boundarySegs.swap(next);
    }

    rebuildBoundaryCaches();
}

void extractBoundaryFromSubNFPs() {
    int numPolys = (int)subNFPs.size();
    if (numPolys == 0) return;
    for (int i = 0; i < numPolys; ++i) {
        int nv = (int)subNFPs[i].size();
        for (int e = 0; e < nv; ++e) {
            Vec2 ea = subNFPs[i][e], eb = subNFPs[i][(e + 1) % nv];
            vector<pair<Real, Real>> alive = {{0, 1}};
            AABB edgeBox; edgeBox.add(ea); edgeBox.add(eb);
            for (int j = 0; j < numPolys && !alive.empty(); ++j) {
                if (j == i) continue;
                if (!edgeBox.overlaps(subAABBs[j])) continue;
                auto segInt = segInsideConvex(ea, eb, subNFPs[j]);
                if (segInt.first >= segInt.second) continue;
                vector<pair<Real, Real>> nextAlive;
                for (auto [s, t] : alive) {
                    if (t <= segInt.first + EPS_BOUNDARY || s >= segInt.second - EPS_BOUNDARY) {
                        nextAlive.push_back({s, t});
                    } else {
                        if (s < segInt.first - EPS_BOUNDARY) nextAlive.push_back({s, segInt.first});
                        if (t > segInt.second + EPS_BOUNDARY) nextAlive.push_back({segInt.second, t});
                    }
                }
                alive.swap(nextAlive);
            }
            Vec2 d = eb - ea;
            for (auto [s, t] : alive) {
                if (t - s <= 1e-9) continue;
                addBoundarySeg(ea + d * s, ea + d * t);
            }
        }
    }
}

inline Real segCenterX(int idx) {
    return (boundaryBoxes[idx].xmin + boundaryBoxes[idx].xmax) * 0.5;
}
inline Real segCenterY(int idx) {
    return (boundaryBoxes[idx].ymin + boundaryBoxes[idx].ymax) * 0.5;
}

int buildSegBVHRec(int l, int r) {
    int id = (int)segBVH.size();
    segBVH.push_back(SegBVHNode());
    for (int i = l; i < r; ++i) {
        const AABB& b = boundaryBoxes[segOrder[i]];
        segBVH[id].box.xmin = min(segBVH[id].box.xmin, b.xmin);
        segBVH[id].box.ymin = min(segBVH[id].box.ymin, b.ymin);
        segBVH[id].box.xmax = max(segBVH[id].box.xmax, b.xmax);
        segBVH[id].box.ymax = max(segBVH[id].box.ymax, b.ymax);
    }

    if (r - l <= 10) {
        segBVH[id].begin = l;
        segBVH[id].end = r;
        return id;
    }

    Real spanX = segBVH[id].box.xmax - segBVH[id].box.xmin;
    Real spanY = segBVH[id].box.ymax - segBVH[id].box.ymin;
    int m = (l + r) >> 1;
    if (spanX >= spanY) {
        nth_element(segOrder.begin() + l, segOrder.begin() + m, segOrder.begin() + r,
                    [](int a, int b) { return segCenterX(a) < segCenterX(b); });
    } else {
        nth_element(segOrder.begin() + l, segOrder.begin() + m, segOrder.begin() + r,
                    [](int a, int b) { return segCenterY(a) < segCenterY(b); });
    }
    segBVH[id].left = buildSegBVHRec(l, m);
    segBVH[id].right = buildSegBVHRec(m, r);
    return id;
}

void buildSegBVH() {
    segBVH.clear();
    segOrder.resize(boundarySegs.size());
    iota(segOrder.begin(), segOrder.end(), 0);
    segBVHRoot = boundarySegs.empty() ? -1 : buildSegBVHRec(0, (int)segOrder.size());
}

bool nearestBoundaryByBVH(const Vec2& q, Vec2& bestPt, Real& bestDist2) {
    if (segBVHRoot < 0) return false;
    bestDist2 = INF;
    bestPt = q;
    const Real qx = q.x, qy = q.y;

    vector<int> st;
    st.reserve(64);
    st.push_back(segBVHRoot);

    auto relaxSeg = [&](int idx) {
        const Vec2& a = boundarySegs[idx].a;
        const Vec2& ab = boundaryDirs[idx];
        Real inv = boundaryInvLen2[idx];
        Real t = ((qx - a.x) * ab.x + (qy - a.y) * ab.y) * inv;
        if (t < 0) t = 0;
        else if (t > 1) t = 1;
        Real cx = a.x + ab.x * t;
        Real cy = a.y + ab.y * t;
        Real qdx = cx - qx;
        Real qdy = cy - qy;
        Real d2 = qdx * qdx + qdy * qdy;
        if (d2 < bestDist2) {
            bestDist2 = d2;
            bestPt = Vec2(cx, cy);
        }
    };

    while (!st.empty()) {
        int id = st.back();
        st.pop_back();
        const auto& node = segBVH[id];
        if (pointAABBDist2(q, node.box) >= bestDist2) continue;

        if (node.left < 0 && node.right < 0) {
            for (int i = node.begin; i < node.end; ++i) relaxSeg(segOrder[i]);
            continue;
        }

        int lch = node.left, rch = node.right;
        Real dl = lch >= 0 ? pointAABBDist2(q, segBVH[lch].box) : INF;
        Real dr = rch >= 0 ? pointAABBDist2(q, segBVH[rch].box) : INF;
        if (dl < dr) {
            if (rch >= 0 && dr < bestDist2) st.push_back(rch);
            if (lch >= 0 && dl < bestDist2) st.push_back(lch);
        } else {
            if (lch >= 0 && dl < bestDist2) st.push_back(lch);
            if (rch >= 0 && dr < bestDist2) st.push_back(rch);
        }
    }
    return bestDist2 < INF / 2;
}

bool nearestBoundaryLinearPruned(const Vec2& q, Vec2& bestPt, Real& bestDist2) {
    if (boundarySegs.empty()) return false;
    bestDist2 = INF;
    bestPt = q;
    const Real qx = q.x, qy = q.y;

    auto relaxSeg = [&](int idx) {
        const Vec2& a = boundarySegs[idx].a;
        const Vec2& ab = boundaryDirs[idx];
        Real inv = boundaryInvLen2[idx];
        Real t = ((qx - a.x) * ab.x + (qy - a.y) * ab.y) * inv;
        if (t < 0) t = 0;
        else if (t > 1) t = 1;
        Real cx = a.x + ab.x * t;
        Real cy = a.y + ab.y * t;
        Real qdx = cx - qx;
        Real qdy = cy - qy;
        Real d2 = qdx * qdx + qdy * qdy;
        if (d2 < bestDist2) {
            bestDist2 = d2;
            bestPt = Vec2(cx, cy);
        }
    };

    const auto& localSegs = segGrid.getCell(q);
    for (int idx : localSegs) relaxSeg(idx);

    for (int i = 0; i < (int)boundarySegs.size(); ++i) {
        if (bestDist2 < INF / 2 && pointAABBDist2(q, boundaryBoxes[i]) >= bestDist2) continue;
        relaxSeg(i);
    }
    return bestDist2 < INF / 2;
}

bool pointOnAnyBoundary(const Vec2& q) {
    if (!segBB.valid() || !segBB.contains(q)) return false;
    const auto& ids = segGrid.getCell(q);
    for (int idx : ids) {
        if (boundaryBoxes[idx].contains(q) && pointOnSeg(boundarySegs[idx].a, boundarySegs[idx].b, q)) return true;
    }
    static thread_local vector<int> near, uniq;
    near.clear();
    segGrid.query(q, segGrid.cellSize * 0.8 + 1e-7, near);
    dedupWithStamp(near, segSeenStamp, segStampToken, uniq);
    for (int idx : uniq) {
        if (boundaryBoxes[idx].contains(q) && pointOnSeg(boundarySegs[idx].a, boundarySegs[idx].b, q)) return true;
    }
    return false;
}

bool buildBoundaryLoops() {
    boundaryLoops.clear();
    boundaryLoopBoxes.clear();
    loopEdgeA.clear();
    loopEdgeB.clear();
    loopEdgeXMin.clear();
    loopEdgeXMax.clear();
    loopEdgeYMin.clear();
    loopEdgeYMax.clear();
    loopEdgeDX.clear();
    loopEdgeDY.clear();
    loopEdgeSlope.clear();
    loopEdgeCanCross.clear();
    loopEdgeBuckets.clear();
    loopBucketCount = 0;
    loopBucketY0 = 0;
    loopBucketInv = 1;
    int n = (int)boundarySegs.size();
    if (n == 0 || !segBB.valid()) return false;

    Real scale = max((Real)1.0, max(segBB.xmax - segBB.xmin, segBB.ymax - segBB.ymin));
    Real step = max((Real)1e-10, scale * (Real)1e-9);
    Real invStep = (Real)1.0 / step;
    auto keyOf = [&](const Vec2& p) -> VKey {
        return {(long long)llround(p.x * invStep), (long long)llround(p.y * invStep)};
    };

    vector<VKey> sKey(n), eKey(n);
    unordered_map<VKey, vector<int>, VKeyHash> startAt;
    startAt.reserve((size_t)n * 3);
    for (int i = 0; i < n; ++i) {
        sKey[i] = keyOf(boundarySegs[i].a);
        eKey[i] = keyOf(boundarySegs[i].b);
        startAt[sKey[i]].push_back(i);
    }

    vector<char> used(n, 0);
    int usedCnt = 0;
    bool allClosed = true;

    for (int i = 0; i < n; ++i) {
        if (used[i]) continue;
        int cur = i;
        VKey loopStartKey = sKey[cur];
        vector<Vec2> loop;
        loop.reserve(16);
        loop.push_back(boundarySegs[cur].a);
        bool closed = false;

        for (int guard = 0; guard <= n + 2; ++guard) {
            if (used[cur]) { closed = false; break; }
            used[cur] = 1;
            ++usedCnt;
            loop.push_back(boundarySegs[cur].b);
            VKey need = eKey[cur];
            if (need == loopStartKey) {
                closed = true;
                break;
            }

            auto it = startAt.find(need);
            if (it == startAt.end()) { closed = false; break; }
            int nxt = -1;
            Real bestScore = -INF;
            const Vec2& prev = boundaryDirs[cur];
            Real prevL2 = prev.len2();
            for (int cand : it->second) {
                if (used[cand]) continue;
                const Vec2& v = boundaryDirs[cand];
                Real l2 = v.len2();
                if (l2 <= EPS * EPS || prevL2 <= EPS * EPS) continue;
                Real score = prev.dot(v) / sqrt(prevL2 * l2);
                if (score > bestScore) {
                    bestScore = score;
                    nxt = cand;
                }
            }
            if (nxt < 0) { closed = false; break; }
            cur = nxt;
        }

        if (!closed || loop.size() < 4) {
            allClosed = false;
            continue;
        }

        if ((loop.back() - loop.front()).len2() <= step * step * 4) loop.pop_back();
        if (loop.size() < 3) {
            allClosed = false;
            continue;
        }

        AABB box;
        for (const auto& p : loop) box.add(p);
        boundaryLoops.push_back(loop);
        boundaryLoopBoxes.push_back(box);
    }

    if (usedCnt != n) allClosed = false;
    if (boundaryLoops.empty()) allClosed = false;
    return allClosed;
}

bool buildLoopEdgeBuckets() {
    loopEdgeA.clear();
    loopEdgeB.clear();
    loopEdgeXMin.clear();
    loopEdgeXMax.clear();
    loopEdgeYMin.clear();
    loopEdgeYMax.clear();
    loopEdgeDX.clear();
    loopEdgeDY.clear();
    loopEdgeSlope.clear();
    loopEdgeCanCross.clear();
    loopEdgeBuckets.clear();
    loopBucketCount = 0;
    loopBucketY0 = 0;
    loopBucketInv = 1;
    if (boundaryLoops.empty() || !segBB.valid()) return false;

    int edgeCnt = 0;
    for (const auto& loop : boundaryLoops) edgeCnt += (int)loop.size();
    if (edgeCnt <= 0) return false;
    loopEdgeA.reserve(edgeCnt);
    loopEdgeB.reserve(edgeCnt);
    loopEdgeXMin.reserve(edgeCnt);
    loopEdgeXMax.reserve(edgeCnt);
    loopEdgeYMin.reserve(edgeCnt);
    loopEdgeYMax.reserve(edgeCnt);
    loopEdgeDX.reserve(edgeCnt);
    loopEdgeDY.reserve(edgeCnt);
    loopEdgeSlope.reserve(edgeCnt);
    loopEdgeCanCross.reserve(edgeCnt);

    Real spanY = max((Real)1e-9, segBB.ymax - segBB.ymin);
    loopBucketCount = max(32, min(512, (int)sqrt((double)edgeCnt) * 10));
    loopBucketY0 = segBB.ymin;
    loopBucketInv = (Real)loopBucketCount / spanY;
    loopEdgeBuckets.assign(loopBucketCount, {});

    auto toBucket = [&](Real y) -> int {
        int b = (int)floor((y - loopBucketY0) * loopBucketInv);
        if (b < 0) b = 0;
        if (b >= loopBucketCount) b = loopBucketCount - 1;
        return b;
    };

    for (const auto& loop : boundaryLoops) {
        int n = (int)loop.size();
        for (int i = 0; i < n; ++i) {
            const Vec2& a = loop[i];
            const Vec2& b = loop[(i + 1) % n];
            Real dx = b.x - a.x;
            Real dy = b.y - a.y;
            if (dx * dx + dy * dy <= EPS * EPS) continue;
            int id = (int)loopEdgeA.size();
            loopEdgeA.push_back(a);
            loopEdgeB.push_back(b);
            Real xmin = min(a.x, b.x), xmax = max(a.x, b.x);
            Real ymin = min(a.y, b.y), ymax = max(a.y, b.y);
            loopEdgeXMin.push_back(xmin);
            loopEdgeXMax.push_back(xmax);
            loopEdgeYMin.push_back(ymin);
            loopEdgeYMax.push_back(ymax);
            loopEdgeDX.push_back(dx);
            loopEdgeDY.push_back(dy);
            loopEdgeCanCross.push_back((char)(fabs(dy) > EPS));
            loopEdgeSlope.push_back(fabs(dy) > EPS ? (dx / dy) : 0.0);
            int b0 = toBucket(ymin), b1 = toBucket(ymax);
            for (int bi = b0; bi <= b1; ++bi) loopEdgeBuckets[bi].push_back(id);
        }
    }
    return !loopEdgeA.empty();
}

bool isInsideByBoundaryLoops(const Vec2& q) {
    if (!segBB.valid() || !segBB.contains(q) || loopBucketCount <= 0) return false;
    const Real qx = q.x, qy = q.y;
    int b = (int)floor((qy - loopBucketY0) * loopBucketInv);
    if (b < 0) b = 0;
    if (b >= loopBucketCount) b = loopBucketCount - 1;
    const auto& ids = loopEdgeBuckets[b];

    bool inside = false;
    for (int id : ids) {
        if (qy < loopEdgeYMin[id] - EPS_BOUNDARY || qy > loopEdgeYMax[id] + EPS_BOUNDARY) continue;
        const Vec2& a = loopEdgeA[id];
        const Vec2& bb = loopEdgeB[id];
        if (qx >= loopEdgeXMin[id] - EPS_BOUNDARY && qx <= loopEdgeXMax[id] + EPS_BOUNDARY) {
            Real apx = qx - a.x, apy = qy - a.y;
            Real cr = loopEdgeDX[id] * apy - loopEdgeDY[id] * apx;
            if (fabs(cr) <= EPS_BOUNDARY) {
                Real bpx = qx - bb.x, bpy = qy - bb.y;
                if (apx * bpx + apy * bpy <= EPS_BOUNDARY) return true;
            }
        }
        if ((a.y > qy) == (bb.y > qy)) continue;
        if (!loopEdgeCanCross[id]) continue;
        Real xint = a.x + (qy - a.y) * loopEdgeSlope[id];
        if (xint >= qx - EPS_BOUNDARY) inside = !inside;
    }
    return inside;
}

bool isUnionInsideAt(const Vec2& q) {
    if (!totalAABB.contains(q)) return false;
    const auto& cell = polyGrid.getCell(q);
    for (int idx : cell) {
        if (subAABBs[idx].contains(q) && pointInConvex(subNFPs[idx], q)) return true;
    }

    // Rare fallback for numeric/cell-boundary misses: only runs when fast cell hit fails.
    static thread_local vector<int> near, uniq;
    near.clear();
    Real r = max((Real)1e-8, polyGrid.cellSize * (Real)0.08);
    polyGrid.query(q, r, near);
    dedupWithStamp(near, polySeenStamp, polyStampToken, uniq);
    for (int idx : uniq) {
        if (subAABBs[idx].contains(q) && pointInConvex(subNFPs[idx], q)) return true;
    }
    return false;
}

void getContainingPolys(const Vec2& q, vector<int>& containing) {
    containing.clear();
    if (!totalAABB.contains(q)) return;
    const auto& cell = polyGrid.getCell(q);
    for (int idx : cell) {
        if (subAABBs[idx].contains(q) && pointInConvex(subNFPs[idx], q)) containing.push_back(idx);
    }
    if (!containing.empty()) return;
    static thread_local vector<int> near, uniq;
    near.clear();
    polyGrid.query(q, polyGrid.cellSize * 1.25, near);
    dedupWithStamp(near, polySeenStamp, polyStampToken, uniq);
    for (int idx : uniq) {
        if (subAABBs[idx].contains(q) && pointInConvex(subNFPs[idx], q)) containing.push_back(idx);
    }
}

// ------------------------- GJK + EPA implementation (2D) -------------------------

static inline Vec2 supportPoint(const vector<Vec2>& poly, const Vec2& dir) {
    // Assumes poly non-empty
    int best = 0;
    Real bestDot = poly.empty() ? 0 : poly[0].dot(dir);
    for (size_t i = 1; i < poly.size(); ++i) {
        Real d = poly[i].dot(dir);
        if (d > bestDot) { bestDot = d; best = (int)i; }
    }
    return poly[best];
}

// support on Minkowski difference of A and (B shifted by shiftB): supportA(dir) - (supportB(-dir) + shiftB)
static inline Vec2 supportMinkowski(const vector<Vec2>& A, const vector<Vec2>& B, const Vec2& shiftB, const Vec2& dir) {
    Vec2 sa = supportPoint(A, dir);
    Vec2 sb = supportPoint(B, Vec2(-dir.x, -dir.y));
    return sa - (sb + shiftB);
}

// helper: perpendicular to v toward point p (returns vector perpendicular to v that points toward p)
static inline Vec2 perpToward(const Vec2& v, const Vec2& toward) {
    Vec2 perp = Vec2(-v.y, v.x);
    if (perp.dot(toward) < 0) perp = perp * -1.0;
    return perp;
}

// Handle simplex (2D). simplex: list of points with newest at back.
// On return:
//  - if contains origin -> return true
//  - else update simplex (possibly reducing) and set new search direction in dir, return false
static bool handleSimplex(vector<Vec2>& simplex, Vec2& dir) {
    if (simplex.empty()) { dir = Vec2(1, 0); return false; }
    if (simplex.size() == 1) {
        dir = -simplex[0];
        if (dir.len2() <= EPS * EPS) dir = Vec2(1, 0);
        return false;
    } else if (simplex.size() == 2) {
        Vec2 B = simplex[0];
        Vec2 A = simplex[1]; // last added
        Vec2 AB = B - A;
        Vec2 AO = -A;
        if (AB.dot(AO) > 0) {
            dir = perpToward(AB, AO);
        } else {
            // drop B, search towards A
            simplex.clear();
            simplex.push_back(A);
            dir = AO;
        }
        return false;
    } else {
        // triangle
        Vec2 C = simplex[0];
        Vec2 B = simplex[1];
        Vec2 A = simplex[2]; // last added
        Vec2 AB = B - A;
        Vec2 AC = C - A;
        Vec2 AO = -A;
        Real abCrossAO = AB.cross(AO);
        Real acCrossAO = AC.cross(AO);

        // check if origin is in region outside AB
        if (abCrossAO > 0) {
            // origin is left of AB => consider edge AB
            if (AB.dot(AO) > 0) {
                // remove C
                simplex.erase(simplex.begin()); // remove C
                dir = perpToward(AB, AO);
                return false;
            } else {
                // origin is in region of A; keep A only
                simplex.clear();
                simplex.push_back(A);
                dir = AO;
                return false;
            }
        } else {
            // origin is right of AB; check AC side
            if (acCrossAO < 0) {
                // origin is right of AC => consider edge AC
                if (AC.dot(AO) > 0) {
                    // remove B
                    simplex.erase(simplex.begin() + 1); // remove B
                    dir = perpToward(AC, AO);
                    return false;
                } else {
                    simplex.clear();
                    simplex.push_back(A);
                    dir = AO;
                    return false;
                }
            } else {
                // origin is inside triangle
                return true;
            }
        }
    }
}

// GJK intersection test. If intersect returns true and outSimplex contains the final simplex (triangle).
// If not intersect returns false.
static bool gjkIntersect(const vector<Vec2>& A, const vector<Vec2>& B, const Vec2& shiftB, vector<Vec2>& outSimplex) {
    const int GJK_MAX_ITERS = 64;
    vector<Vec2> simplex;
    // initial direction: from A centroid - B centroid (or arbitrary)
    Vec2 dir(1.0, 0.0);
    if (!A.empty() && !B.empty()) {
        Vec2 ca{0,0}, cb{0,0};
        for (auto &p : A) { ca = ca + p; }
        ca = ca / (Real)A.size();
        for (auto &p : B) { cb = cb + p; }
        cb = cb / (Real)B.size();
        dir = ca - (cb + shiftB);
        if (dir.len2() <= EPS * EPS) dir = Vec2(1,0);
    }

    Vec2 s = supportMinkowski(A, B, shiftB, dir);
    simplex.push_back(s);
    dir = -s;
    for (int iter = 0; iter < GJK_MAX_ITERS; ++iter) {
        s = supportMinkowski(A, B, shiftB, dir);
        if (s.dot(dir) <= 0) {
            // No intersection
            return false;
        }
        simplex.push_back(s);
        if (handleSimplex(simplex, dir)) {
            // Intersection
            outSimplex = simplex;
            return true;
        }
    }
    // Failed to converge -> treat as intersect conservatively
    outSimplex = simplex;
    return true;
}

// EPA: starting from triangle simplex that contains origin, expand polytope to find minimal penetration vector
// Returns true on success, outPen is translation to apply to B to separate (move B by outPen).
static bool epaPenetration(const vector<Vec2>& A, const vector<Vec2>& B, const Vec2& shiftB, const vector<Vec2>& simplex, Vec2& outPen) {
    const int EPA_MAX_ITERS = 64;
    const Real EPA_EPS = 1e-9;

    // Build initial polygon from simplex (3 points). Need CCW ordering.
    if (simplex.size() < 3) return false;
    vector<Vec2> poly = simplex; // current order may be arbitrary
    // Ensure CCW:
    Real area = 0;
    for (size_t i = 0; i < poly.size(); ++i) {
        Vec2 p = poly[i], q = poly[(i+1)%poly.size()];
        area += p.cross(q);
    }
    if (area < 0) reverse(poly.begin(), poly.end());

    for (int iter = 0; iter < EPA_MAX_ITERS; ++iter) {
        // find edge closest to origin
        Real minDist = INF;
        int minIdx = -1;
        Vec2 minNormal{0,0};
        for (size_t i = 0; i < poly.size(); ++i) {
            size_t j = (i + 1) % poly.size();
            Vec2 a = poly[i];
            Vec2 b = poly[j];
            Vec2 edge = b - a;
            // outward normal for CCW polygon is (edge.y, -edge.x)
            Vec2 normal = Vec2(edge.y, -edge.x);
            Real nl2 = normal.len2();
            if (nl2 <= EPS*EPS) continue;
            normal = normal / sqrt(nl2);
            // ensure normal points from edge toward origin
            if (normal.dot(a) > 0) normal = normal * -1.0;
            Real dist = fabs(normal.dot(a)); // distance from origin to edge along normal
            if (dist < minDist) {
                minDist = dist;
                minIdx = (int)i;
                minNormal = normal;
            }
        }
        if (minIdx < 0) return false;

        // get support in direction minNormal
        Vec2 s = supportMinkowski(A, B, shiftB, minNormal);
        Real sProj = s.dot(minNormal);
        // check convergence
        if (sProj - minDist <= EPA_EPS) {
            // penetration vector to separate: move B by normal*minDist
            outPen = minNormal * minDist;
            return true;
        }
        // insert s into polygon between minIdx and minIdx+1 (keep CCW)
        auto it = poly.begin() + (minIdx + 1);
        poly.insert(it, s);
    }
    // fallback fail
    return false;
}

// distanceByGJKPath calls gjkIntersect and epaPenetration for each candidate pair.
// v is translation applied to polyB (same as earlier semantics). Returns penetration vector to apply to B, or {0,0}.
Vec2 distanceByGJKPath(const Vec2& v) {
    Vec2 shift = v; // translation applied to B
    Real bestPen2 = INF;
    Vec2 bestPen{0,0};
    bool anyOverlap = false;

    for (const auto& pr : gjkPairs) {
        const auto& partA = gjkPartsA[pr.first];
        const auto& partB = gjkPartsB[pr.second];

        if (partA.empty() || partB.empty()) continue;

        // quick AABB reject using shifted B AABB
        AABB shiftedBbox = gjkPartsBABBs[pr.second];
        shiftedBbox.xmin += shift.x; shiftedBbox.xmax += shift.x;
        shiftedBbox.ymin += shift.y; shiftedBbox.ymax += shift.y;
        if (!gjkPartsAABBs[pr.first].overlaps(shiftedBbox)) continue;

        // run GJK
        vector<Vec2> simplex;
        bool inter = gjkIntersect(partA, partB, shift, simplex);
        if (!inter) continue;

        // run EPA to get penetration vector
        Vec2 pen;
        if (!epaPenetration(partA, partB, shift, simplex, pen)) continue;
        Real d2 = pen.len2();
        if (d2 < bestPen2) {
            bestPen2 = d2;
            bestPen = pen;
        }
        anyOverlap = true;
    }

    if (anyOverlap) {
        if (bestPen.len2() <= 1e-18) return {0,0};
        return bestPen;
    }
    return {0,0};
}

// Keep existing solveConvexCase / solveConcaveCase implementation
Vec2 solveConvexCase(const Vec2& q) {
    if (!convexNFPBox.contains(q)) return {0, 0};
    Real bestDist2 = INF;
    Vec2 bestPt = q;
    const Real qx = q.x, qy = q.y;
    const int n = (int)convexAx.size();
    for (int i = 0; i < n; ++i) {
        if (convexNx[i] * qx + convexNy[i] * qy + convexC[i] < -EPS_BOUNDARY) return {0, 0};
        const Real ax = convexAx[i];
        const Real ay = convexAy[i];
        const Real dx = convexDx[i];
        const Real dy = convexDy[i];
        Real t = ((qx - ax) * dx + (qy - ay) * dy) * convexInvLen2[i];
        if (t < 0) t = 0;
        else if (t > 1) t = 1;
        Real cx = ax + dx * t;
        Real cy = ay + dy * t;
        Real qdx = cx - qx;
        Real qdy = cy - qy;
        Real d2 = qdx * qdx + qdy * qdy;
        if (d2 < bestDist2) {
            bestDist2 = d2;
            bestPt = Vec2(cx, cy);
        }
    }
    Vec2 ans = bestPt - q;
    if (ans.len2() <= 1e-18) return {0, 0};
    return ans;
}
bool nearestBoundaryPointExact(const Vec2& q, Vec2& bestPt, Real& bestDist2) {
    if (boundarySegs.empty() || !segBB.valid()) return false;
    int cx = (int)floor((q.x - segGrid.ox) / segGrid.cellSize);
    int cy = (int)floor((q.y - segGrid.oy) / segGrid.cellSize);
    if (cx < 0 || cx >= segGrid.nx || cy < 0 || cy >= segGrid.ny) return false;

    bestDist2 = INF;
    bestPt = q;
    const Real qx = q.x, qy = q.y;
    const int stamp = nextStamp(segSeenStamp, segStampToken);

    auto relaxSeg = [&](int idx) {
        if (segSeenStamp[idx] == stamp) return;
        segSeenStamp[idx] = stamp;
        const Vec2& a = boundarySegs[idx].a;
        const Vec2& ab = boundaryDirs[idx];
        Real inv = boundaryInvLen2[idx];
        Real t = ((qx - a.x) * ab.x + (qy - a.y) * ab.y) * inv;
        if (t < 0) t = 0;
        else if (t > 1) t = 1;
        Real cxp = a.x + ab.x * t;
        Real cyp = a.y + ab.y * t;
        Real dx = cxp - qx;
        Real dy = cyp - qy;
        Real d2 = dx * dx + dy * dy;
        if (d2 < bestDist2) {
            bestDist2 = d2;
            bestPt = Vec2(cxp, cyp);
        }
        };

    auto cellMinDist2 = [&](int x, int y) -> Real {
        Real x0 = segGrid.ox + (Real)x * segGrid.cellSize;
        Real y0 = segGrid.oy + (Real)y * segGrid.cellSize;
        Real x1 = x0 + segGrid.cellSize;
        Real y1 = y0 + segGrid.cellSize;
        Real dx = 0.0, dy = 0.0;
        if (qx < x0) dx = x0 - qx;
        else if (qx > x1) dx = qx - x1;
        if (qy < y0) dy = y0 - qy;
        else if (qy > y1) dy = qy - y1;
        return dx * dx + dy * dy;
        };

    auto visitCell = [&](int x, int y, bool probeOnly, Real& ringMin) {
        if (x < 0 || x >= segGrid.nx || y < 0 || y >= segGrid.ny) return;
        ringMin = min(ringMin, cellMinDist2(x, y));
        if (probeOnly) return;
        const auto& ids = segGrid.cells[x * segGrid.ny + y];
        for (int idx : ids) relaxSeg(idx);
        };

    int maxRing = max(max(cx, segGrid.nx - 1 - cx), max(cy, segGrid.ny - 1 - cy));
    for (int r = 0; r <= maxRing; ++r) {
        Real ringMin = INF;
        if (r == 0) {
            visitCell(cx, cy, true, ringMin);
        }
        else {
            int xL = cx - r, xR = cx + r, yB = cy - r, yT = cy + r;
            for (int x = xL; x <= xR; ++x) {
                visitCell(x, yB, true, ringMin);
                visitCell(x, yT, true, ringMin);
            }
            for (int y = yB + 1; y <= yT - 1; ++y) {
                visitCell(xL, y, true, ringMin);
                visitCell(xR, y, true, ringMin);
            }
        }
        if (bestDist2 < INF / 2 && ringMin >= bestDist2) break;

        if (r == 0) {
            visitCell(cx, cy, false, ringMin);
        }
        else {
            int xL = cx - r, xR = cx + r, yB = cy - r, yT = cy + r;
            for (int x = xL; x <= xR; ++x) {
                visitCell(x, yB, false, ringMin);
                visitCell(x, yT, false, ringMin);
            }
            for (int y = yB + 1; y <= yT - 1; ++y) {
                visitCell(xL, y, false, ringMin);
                visitCell(xR, y, false, ringMin);
            }
        }
    }
    return bestDist2 < INF / 2;
}

Vec2 solveConcaveCase(const Vec2& q) {
    if (!totalAABB.contains(q)) return {0, 0};
    if (useLoopTopologyInside) {
        if (!isInsideByBoundaryLoops(q)) return {0, 0};
    } else {
        if (!isUnionInsideAt(q)) return {0, 0};
    }

    Real bestDist2 = INF;
    Vec2 bestPt = q;
    bool ok = false;
    if (useBVHNearest) {
        ok = nearestBoundaryByBVH(q, bestPt, bestDist2);
        if (!ok) ok = nearestBoundaryLinearPruned(q, bestPt, bestDist2);
    } else if (useExactNearest) {
        ok = nearestBoundaryPointExact(q, bestPt, bestDist2);
        if (!ok) ok = nearestBoundaryLinearPruned(q, bestPt, bestDist2);
    } else {
        ok = nearestBoundaryLinearPruned(q, bestPt, bestDist2);
    }
    if (!ok) return {0, 0};

    Vec2 ans = bestPt - q;
    if (ans.len2() <= 1e-18) return {0, 0};
    return ans;
}

Vec2 solveOne(const Vec2& v) {
    if (useGJKPath) {
        return distanceByGJKPath(v);
    }
    Vec2 q = v + refB;
    return bothConvex ? solveConvexCase(q) : solveConcaveCase(q);
}

static inline void appendIntToBuf(vector<char>& buf, int v) {
    if (v == 0) {
        buf.push_back('0');
        return;
    }
    if (v < 0) {
        buf.push_back('-');
        v = -v;
    }
    char t[16];
    int n = 0;
    while (v > 0) {
        t[n++] = (char)('0' + (v % 10));
        v /= 10;
    }
    while (n--) buf.push_back(t[n]);
}

static inline void appendFixed5ToBuf(vector<char>& buf, double v) {
    long long s = llround(v * 100000.0);
    if (s == 0) {
        buf.push_back('0');
        buf.push_back('.');
        buf.push_back('0');
        buf.push_back('0');
        buf.push_back('0');
        buf.push_back('0');
        return;
    }
    if (s < 0) {
        buf.push_back('-');
        s = -s;
    }
    long long ip = s / 100000;
    int fp = (int)(s % 100000);

    char t[24];
    int n = 0;
    if (ip == 0) t[n++] = '0';
    else {
        while (ip > 0) {
            t[n++] = (char)('0' + (ip % 10));
            ip /= 10;
        }
    }
    while (n--) buf.push_back(t[n]);
    buf.push_back('.');
    buf.push_back((char)('0' + (fp / 10000) % 10));
    buf.push_back((char)('0' + (fp / 1000) % 10));
    buf.push_back((char)('0' + (fp / 100) % 10));
    buf.push_back((char)('0' + (fp / 10) % 10));
    buf.push_back((char)('0' + fp % 10));
}

void preprocess() {
    singleNFP.clear();
    subNFPs.clear();
    subAABBs.clear();
    boundarySegs.clear();
    boundaryDirs.clear();
    boundaryInvLen2.clear();
    boundaryBoxes.clear();
    segOrder.clear();
    segBVH.clear();
    segBVHRoot = -1;
    convexNFPBox = AABB();
    convexAx.clear();
    convexAy.clear();
    convexDx.clear();
    convexDy.clear();
    convexInvLen2.clear();
    convexNx.clear();
    convexNy.clear();
    convexC.clear();
    totalAABB = AABB();
    segBB = AABB();
    polyGrid = Grid();
    segGrid = Grid();
    polySeenStamp.clear();
    polyStampToken = 1;
    segSeenStamp.clear();
    segStampToken = 1;
    useExactNearest = false;
    useBVHNearest = false;
    useLoopTopologyInside = false;
    segGridAvgOcc = 0;
    segGridMaxOcc = 0;
    boundaryLoops.clear();
    boundaryLoopBoxes.clear();

    polyA = normalizePolygon(polyA);
    polyB = normalizePolygon(polyB);
    n1 = (int)polyA.size();
    n2 = (int)polyB.size();
    refB = polyB[0];

    vector<Vec2> Bprime(n2);
    for (int i = 0; i < n2; ++i) Bprime[i] = refB - polyB[i];
    Bprime = normalizePolygon(Bprime);

    convexA = isConvex(polyA);
    convexBPrime = isConvex(Bprime);
    bothConvex = convexA && convexBPrime;

    if (bothConvex) {
        singleNFP = minkowskiSumConvex(polyA, Bprime);
        const int n = (int)singleNFP.size();
        convexAx.resize(n);
        convexAy.resize(n);
        convexDx.resize(n);
        convexDy.resize(n);
        convexInvLen2.resize(n);
        convexNx.resize(n);
        convexNy.resize(n);
        convexC.resize(n);
        for (int i = 0; i < n; ++i) {
            const Vec2& a = singleNFP[i];
            const Vec2& b = singleNFP[(i + 1) % n];
            convexNFPBox.add(a);
            const Real dx = b.x - a.x;
            const Real dy = b.y - a.y;
            convexAx[i] = a.x;
            convexAy[i] = a.y;
            convexDx[i] = dx;
            convexDy[i] = dy;
            const Real l2 = dx * dx + dy * dy;
            convexInvLen2[i] = ((l2 > EPS * EPS) ? (Real)1.0 / l2 : (Real)0.0);
            convexNx[i] = -dy;
            convexNy[i] = dx;
            convexC[i] = dy * a.x - dx * a.y;
        }
        return;
    }

    // Decompose A and B' for NFP path; decompose original polyB for GJK/EPA path
    vector<vector<Vec2>> partsA = convexA ? vector<vector<Vec2>>{polyA} : convexDecompose(polyA);
    vector<vector<Vec2>> partsB = convexBPrime ? vector<vector<Vec2>>{Bprime} : convexDecompose(Bprime);
    vector<vector<Vec2>> partsB_forGJK = convexBPrime ? vector<vector<Vec2>>{polyB} : convexDecompose(polyB);

    // decide whether to switch to a GJK-based path to avoid expensive union of many Minkowski sums
    long long pairCount = (long long)partsA.size() * (long long)partsB.size();
    useGJKPath = (pairCount > GJK_PAIR_THRESHOLD);
    if (useGJKPath) {
        // prepare GJK/EPA structures so solveOne can run cheap per-query
        gjkPartsA = partsA;                 // convex parts of A
        gjkPartsB = partsB_forGJK;         // convex parts of original B (no ref transform)

        // build AABBs
        gjkPartsAABBs.assign(gjkPartsA.size(), AABB());
        for (size_t i = 0; i < gjkPartsA.size(); ++i) {
            for (auto &v : gjkPartsA[i]) gjkPartsAABBs[i].add(v);
        }
        gjkPartsBABBs.assign(gjkPartsB.size(), AABB());
        for (size_t j = 0; j < gjkPartsB.size(); ++j) {
            for (auto &v : gjkPartsB[j]) gjkPartsBABBs[j].add(v);
        }

        // build candidate pairs by overlapping AABBs (done once)
        gjkPairs.clear();
        for (int i = 0; i < (int)gjkPartsAABBs.size(); ++i) {
            for (int j = 0; j < (int)gjkPartsBABBs.size(); ++j) {
                if (gjkPartsAABBs[i].overlaps(gjkPartsBABBs[j])) gjkPairs.emplace_back(i, j);
            }
        }
        // Done preprocessing for GJK/EPA path
        return;
    }

    subNFPs.reserve(partsA.size() * partsB.size());
    for (auto& pA : partsA) {
        for (auto& pB : partsB) {
            auto ms = minkowskiSumConvex(pA, pB);
            if ((int)ms.size() >= 3 && fabs(polygonArea(ms)) > EPS_BOUNDARY) {
                subNFPs.push_back(ms);
            }
        }
    }

    subAABBs.resize(subNFPs.size());
    for (int i = 0; i < (int)subNFPs.size(); ++i) {
        for (auto& v : subNFPs[i]) {
            subAABBs[i].add(v);
            totalAABB.add(v);
        }
    }
    if (!subNFPs.empty()) polyGrid.build(subAABBs, totalAABB);
    polySeenStamp.assign(subNFPs.size(), 0);

    extractBoundaryFromSubNFPs();
    if ((int)boundarySegs.size() >= 900) mergeCollinearBoundarySegments();
    segSeenStamp.assign(boundarySegs.size(), 0);
    segBVHRoot = -1;
    if (!boundarySegs.empty()) {
        int target = max(60, min(500, (int)(sqrt((double)boundarySegs.size()) * 3.5)));
        segGrid.build(boundaryBoxes, segBB, target);
        long long occSum = 0;
        for (const auto& c : segGrid.cells) {
            occSum += (int)c.size();
            if ((int)c.size() > segGridMaxOcc) segGridMaxOcc = (int)c.size();
        }
        int cellCnt = max(1, segGrid.nx * segGrid.ny);
        segGridAvgOcc = (Real)occSum / (Real)cellCnt;
        useExactNearest = ((int)boundarySegs.size() >= 8000 && segGridAvgOcc <= 50.0);
        useBVHNearest = ((int)boundarySegs.size() >= 3200);
        useLoopTopologyInside = buildBoundaryLoops() && buildLoopEdgeBuckets();
        if (useBVHNearest) buildSegBVH();
    }
}

int main() {
    scanf("%d %d", &n1, &n2);
    polyA.resize(n1);
    for (int i = 0; i < n1; ++i) {
        double x, y;
        scanf("%lf %lf", &x, &y);
        polyA[i] = Vec2((Real)x, (Real)y);
    }
    polyB.resize(n2);
    for (int i = 0; i < n2; ++i) {
        double x, y;
        scanf("%lf %lf", &x, &y);
        polyB[i] = Vec2((Real)x, (Real)y);
    }

    char okBuf[16];
    scanf("%s", okBuf);

    preprocess();
    printf("OK\n");
    fflush(stdout);

    scanf("%d", &m);
    vector<char> out;
    out.reserve((size_t)m * 30 + 64);
    appendIntToBuf(out, m);
    out.push_back('\n');
    for (int i = 0; i < m; ++i) {
        double x, y;
        scanf("%lf %lf", &x, &y);
        Vec2 res = solveOne(Vec2((Real)x, (Real)y));
        double ox = fabs(res.x) < EPS_ZERO ? 0.0 : (double)res.x;
        double oy = fabs(res.y) < EPS_ZERO ? 0.0 : (double)res.y;
        appendFixed5ToBuf(out, ox);
        out.push_back(' ');
        appendFixed5ToBuf(out, oy);
        out.push_back('\n');
    }
    scanf("%s", okBuf);

    out.push_back('O');
    out.push_back('K');
    out.push_back('\n');
    fwrite(out.data(), 1, out.size(), stdout);
    fflush(stdout);
    return 0;
}
