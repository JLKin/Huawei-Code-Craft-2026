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

using Float = double;
const Float EPS = 1e-12;
const Float EPS_EDGE = 1e-10;
const Float EPS_ZERO = 5e-8;
const Float INF = 1e100;

struct Point {
    Float x, y;
    Point(Float x_ = 0, Float y_ = 0) : x(x_), y(y_) {}
    Point operator+(const Point& other) const { return {x + other.x, y + other.y}; }
    Point operator-(const Point& other) const { return {x - other.x, y - other.y}; }
    Point operator*(Float k) const { return {x * k, y * k}; }
    Point operator/(Float k) const { return {x / k, y / k}; }
    Point operator-() const { return {-x, -y}; }
    bool operator==(const Point& other) const {
        return fabs(x - other.x) <= EPS_EDGE && fabs(y - other.y) <= EPS_EDGE;
    }
    Float operator*(const Point& other) const { return x * other.x + y * other.y; }
    Float operator^(const Point& other) const { return x * other.y - y * other.x; }
    Float mag2() const { return x * x + y * y; }
    Float mag() const { return sqrt(mag2()); }
};

inline int Sign(Float v) {
    if (v > EPS) return 1;
    if (v < -EPS) return -1;
    return 0;
}

struct Box {
    Float left, top, right, bottom;
    Box() : left(INF), top(INF), right(-INF), bottom(-INF) {}
    void insert(const Point& p) {
        left = min(left, p.x);
        top = min(top, p.y);
        right = max(right, p.x);
        bottom = max(bottom, p.y);
    }
    bool ok() const { return left <= right + EPS_EDGE && top <= bottom + EPS_EDGE; }
    bool has(const Point& p) const {
        return p.x >= left - EPS_EDGE && p.x <= right + EPS_EDGE
            && p.y >= top - EPS_EDGE && p.y <= bottom + EPS_EDGE;
    }
    bool hit(const Box& other) const {
        return left <= other.right + EPS_EDGE && right >= other.left - EPS_EDGE
            && top <= other.bottom + EPS_EDGE && bottom >= other.top - EPS_EDGE;
    }
};

struct Segment { Point start, end; };

struct HashKey {
    long long x, y;
    bool operator==(const HashKey& other) const { return x == other.x && y == other.y; }
};

struct HashHash {
    size_t operator()(const HashKey& k) const {
        return (size_t)k.x * 1315423911ULL ^ (size_t)k.y * 2654435761ULL;
    }
};

Float Cross3(const Point& a, const Point& b, const Point& c) {
    return (b - a) ^ (c - a);
}

Float PolyArea(const vector<Point>& poly) {
    Float area = 0;
    int n = poly.size();
    for (int i = 0; i < n; ++i)
        area += poly[i] ^ poly[(i+1)%n];
    return area * 0.5;
}

bool PointOnSegment(const Point& a, const Point& b, const Point& p) {
    if (fabs((b - a) ^ (p - a)) > EPS_EDGE) return false;
    return ((p - a) * (p - b)) <= EPS_EDGE;
}

Point NearestPointOnSegment(const Point& a, const Point& b, const Point& p) {
    Point ab = b - a;
    Float len2 = ab.mag2();
    if (len2 <= EPS * EPS) return a;
    Float t = ((p - a) * ab) / len2;
    t = max(0.0, min(1.0, t));
    return a + ab * t;
}

Float PointBoxDistanceSquared(const Point& p, const Box& bx) {
    Float dx = 0, dy = 0;
    if (p.x < bx.left) dx = bx.left - p.x;
    else if (p.x > bx.right) dx = p.x - bx.right;
    if (p.y < bx.top) dy = bx.top - p.y;
    else if (p.y > bx.bottom) dy = p.y - bx.bottom;
    return dx*dx + dy*dy;
}

vector<Point> CleanPolygon(vector<Point> poly) {
    vector<Point> res;
    for (auto& q : poly)
        if (res.empty() || !(q == res.back()))
            res.push_back(q);
    if (res.size() >= 2 && res.front() == res.back())
        res.pop_back();
    bool changed = true;
    while (changed && res.size() >= 3) {
        changed = false;
        vector<Point> tmp;
        int n = res.size();
        for (int i = 0; i < n; ++i) {
            Point a = res[(i+n-1)%n];
            Point b = res[i];
            Point c = res[(i+1)%n];
            if ((b - a).mag2() <= EPS*EPS) { changed = true; continue; }
            if (fabs((b - a) ^ (c - b)) <= EPS_EDGE && (c - a).mag2() > EPS*EPS)
                { changed = true; continue; }
            tmp.push_back(b);
        }
        res.swap(tmp);
    }
    if (res.size() >= 3 && PolyArea(res) < 0)
        reverse(res.begin(), res.end());
    return res;
}

bool IsConvex(const vector<Point>& poly) {
    int n = poly.size();
    if (n < 3) return false;
    for (int i = 0; i < n; ++i)
        if (Cross3(poly[i], poly[(i+1)%n], poly[(i+2)%n]) < -EPS_EDGE)
            return false;
    return true;
}

bool PointInConvex(const vector<Point>& poly, const Point& q) {
    int n = poly.size();
    if (n < 3) return false;
    if (PointOnSegment(poly[0], poly[1], q) || PointOnSegment(poly[0], poly.back(), q))
        return true;
    Point o = poly[0];
    if (((poly[1] - o) ^ (q - o)) < -EPS_EDGE) return false;
    if (((poly.back() - o) ^ (q - o)) > EPS_EDGE) return false;
    int L = 1, R = n-1;
    while (R - L > 1) {
        int m = (L + R) / 2;
        if (((poly[m] - o) ^ (q - o)) >= -EPS_EDGE) L = m;
        else R = m;
    }
    return Cross3(poly[L], poly[R], q) >= -EPS_EDGE;
}

struct Triangle { int a, b, c; };

bool PointInTriangleStrict(const Point& a, const Point& b, const Point& c, const Point& p) {
    Float d1 = Cross3(a, b, p);
    Float d2 = Cross3(b, c, p);
    Float d3 = Cross3(c, a, p);
    return d1 > EPS_EDGE && d2 > EPS_EDGE && d3 > EPS_EDGE;
}

// 原耳剪法（仅用于小规模多边形）
vector<Triangle> EarTriangulation(const vector<Point>& poly) {
    int n = poly.size();
    vector<Triangle> result;
    if (n < 3) return result;
    vector<int> idx(n);
    iota(idx.begin(), idx.end(), 0);
    auto isEar = [&](int prev, int curr, int next, const vector<int>& ids) -> bool {
        Point a = poly[ids[prev]], b = poly[ids[curr]], c = poly[ids[next]];
        if (Cross3(a, b, c) < -EPS_EDGE) return false;
        for (int i = 0; i < ids.size(); ++i) {
            if (i == prev || i == curr || i == next) continue;
            if (PointInTriangleStrict(a, b, c, poly[ids[i]])) return false;
        }
        return true;
    };
    int guard = 0;
    while (idx.size() > 3 && guard <= n*n) {
        guard++;
        int sz = idx.size();
        bool found = false;
        for (int i = 0; i < sz; ++i) {
            int prev = (i+sz-1)%sz;
            int next = (i+1)%sz;
            if (isEar(prev, i, next, idx)) {
                result.push_back({idx[prev], idx[i], idx[next]});
                idx.erase(idx.begin()+i);
                found = true; break;
            }
        }
        if (!found) break;
    }
    if (idx.size() == 3)
        result.push_back({idx[0], idx[1], idx[2]});
    return result;
}

// ========== 快速凸分解（基于凹点切割）==========
static bool pointInsidePolygon(const vector<Point>& poly, const Point& p) {
    int n = poly.size();
    bool inside = false;
    for (int i = 0, j = n-1; i < n; j = i++) {
        const Point& vi = poly[i];
        const Point& vj = poly[j];
        if ((vi.y > p.y) != (vj.y > p.y) &&
            p.x < (vj.x - vi.x) * (p.y - vi.y) / (vj.y - vi.y) + vi.x)
            inside = !inside;
    }
    return inside;
}

static bool isDiagonalInside(const vector<Point>& poly, int i, int j) {
    int n = poly.size();
    const Point& pi = poly[i];
    const Point& pj = poly[j];
    // 检查是否与任何非相邻边相交
    for (int k = 0; k < n; ++k) {
        int l = (k+1)%n;
        if (k == i || k == j || l == i || l == j) continue;
        const Point& a = poly[k];
        const Point& b = poly[l];
        // 线段相交检测（简单参数法）
        Point dirA = pj - pi, dirB = b - a;
        Float det = dirA ^ dirB;
        if (fabs(det) <= EPS) continue;
        Point delta = a - pi;
        Float t1 = (delta ^ dirB) / det;
        Float t2 = (delta ^ dirA) / det;
        if (t1 > EPS && t1 < 1.0 - EPS && t2 > EPS && t2 < 1.0 - EPS)
            return false;
    }
    // 检查中点是否严格在多边形内部
    Point mid = (pi + pj) * 0.5;
    return pointInsidePolygon(poly, mid);
}

static void splitPolygon(const vector<Point>& poly, int i, int j,
                         vector<Point>& poly1, vector<Point>& poly2) {
    int n = poly.size();
    poly1.clear(); poly2.clear();
    int k = i;
    while (true) {
        poly1.push_back(poly[k]);
        if (k == j) break;
        k = (k+1)%n;
    }
    k = j;
    while (true) {
        poly2.push_back(poly[k]);
        if (k == i) break;
        k = (k+1)%n;
    }
    // 调整方向为逆时针
    if (PolyArea(poly1) < 0) reverse(poly1.begin(), poly1.end());
    if (PolyArea(poly2) < 0) reverse(poly2.begin(), poly2.end());
}

static void fastConvexDecomposeRecur(const vector<Point>& poly,
                                     vector<vector<Point>>& result) {
    if (IsConvex(poly)) {
        result.push_back(poly);
        return;
    }
    int n = poly.size();
    int concaveIdx = -1;
    for (int i = 0; i < n; ++i) {
        const Point& prev = poly[(i+n-1)%n];
        const Point& cur  = poly[i];
        const Point& next = poly[(i+1)%n];
        if (Cross3(prev, cur, next) < -EPS_EDGE) {
            concaveIdx = i;
            break;
        }
    }
    if (concaveIdx == -1) {
        result.push_back(poly);
        return;
    }
    for (int j = 0; j < n; ++j) {
        if (j == concaveIdx || j == (concaveIdx+1)%n || j == (concaveIdx-1+n)%n) continue;
        if (isDiagonalInside(poly, concaveIdx, j)) {
            vector<Point> poly1, poly2;
            splitPolygon(poly, concaveIdx, j, poly1, poly2);
            fastConvexDecomposeRecur(poly1, result);
            fastConvexDecomposeRecur(poly2, result);
            return;
        }
    }
    // 找不到对角线（极端情况），回退到耳剪法（但仅当顶点数较小时）
    if (poly.size() <= 200) {
        auto tris = EarTriangulation(poly);
        if (!tris.empty()) {
            for (auto& t : tris) {
                vector<Point> tri = {poly[t.a], poly[t.b], poly[t.c]};
                result.push_back(tri);
            }
            return;
        }
    }
    result.push_back(poly);
}

vector<vector<Point>> ConvexSplitFast(const vector<Point>& poly) {
    if (IsConvex(poly)) return {poly};
    vector<vector<Point>> result;
    fastConvexDecomposeRecur(poly, result);
    // 清理每个部件（去除共线点）
    for (auto& part : result) {
        part = CleanPolygon(part);
        if (part.size() < 3) part.clear();
    }
    result.erase(remove_if(result.begin(), result.end(),
                           [](const vector<Point>& p) { return p.size() < 3; }),
                 result.end());
    return result;
}

// 原 ConvexSplit（作为小规模回退）
vector<vector<Point>> ConvexSplit(const vector<Point>& poly) {
    if (IsConvex(poly)) return {poly};
    // 对于大规模多边形，使用快速分解
    if (poly.size() > 500) return ConvexSplitFast(poly);
    auto tris = EarTriangulation(poly);
    if (tris.empty()) return {poly};
    int n = poly.size();
    vector<vector<int>> parts;
    for (auto& t : tris) parts.push_back({t.a, t.b, t.c});
    auto isOriginalEdge = [&](int x, int y) {
        return y == (x+1)%n || x == (y+1)%n;
    };
    bool changed = true;
    while (changed) {
        changed = false;
        for (int i = 0; i < parts.size() && !changed; ++i) {
            for (int j = i+1; j < parts.size() && !changed; ++j) {
                int na = parts[i].size(), nb = parts[j].size();
                for (int a = 0; a < na && !changed; ++a) {
                    int x = parts[i][a], y = parts[i][(a+1)%na];
                    if (isOriginalEdge(x, y)) continue;
                    for (int b = 0; b < nb; ++b) {
                        if (parts[j][b] == y && parts[j][(b+1)%nb] == x) {
                            vector<int> merged;
                            for (int k = (a+1)%na;; k = (k+1)%na) {
                                merged.push_back(parts[i][k]);
                                if (parts[i][k] == x) break;
                            }
                            for (int k = (b+1)%nb;; k = (k+1)%nb) {
                                merged.push_back(parts[j][k]);
                                if (parts[j][k] == y) break;
                            }
                            vector<int> simplified;
                            for (int k : merged)
                                if (simplified.empty() || simplified.back() != k)
                                    simplified.push_back(k);
                            if (simplified.size() >=2 && simplified.front() == simplified.back())
                                simplified.pop_back();
                            bool ok = simplified.size() >= 3;
                            for (int k = 0; k < simplified.size() && ok; ++k) {
                                Point a = poly[simplified[k]];
                                Point b = poly[simplified[(k+1)%simplified.size()]];
                                Point c = poly[simplified[(k+2)%simplified.size()]];
                                if (Cross3(a, b, c) < -EPS_EDGE) ok = false;
                            }
                            if (ok) {
                                parts[i] = simplified;
                                parts.erase(parts.begin()+j);
                                changed = true;
                            }
                            break;
                        }
                    }
                }
            }
        }
    }
    vector<vector<Point>> result;
    for (auto& part : parts) {
        vector<Point> verts;
        for (int k : part) verts.push_back(poly[k]);
        verts = CleanPolygon(verts);
        if (verts.size() >= 3) result.push_back(verts);
    }
    return result;
}
// ========== 凸分解结束 ==========

int BottomPoint(const vector<Point>& poly) {
    int res = 0;
    for (int i = 1; i < poly.size(); ++i) {
        if (poly[i].y < poly[res].y - EPS_EDGE
        || (fabs(poly[i].y - poly[res].y) <= EPS_EDGE && poly[i].x < poly[res].x))
            res = i;
    }
    return res;
}

vector<Point> MinkowskiConvolution(const vector<Point>& a, const vector<Point>& b) {
    auto pa = CleanPolygon(a);
    auto pb = CleanPolygon(b);
    int na = pa.size(), nb = pb.size();
    if (!na || !nb) return {};
    int ia = BottomPoint(pa), ib = BottomPoint(pb);
    vector<Point> res;
    int ca = 0, cb = 0;
    while (ca < na || cb < nb) {
        res.push_back(pa[ia%na] + pb[ib%nb]);
        Point ea = pa[(ia+1)%na] - pa[ia%na];
        Point eb = pb[(ib+1)%nb] - pb[ib%nb];
        Float cr = ea ^ eb;
        if (cr > EPS_EDGE) { ia++; ca++; }
        else if (cr < -EPS_EDGE) { ib++; cb++; }
        else { ia++; ca++; ib++; cb++; }
    }
    return CleanPolygon(res);
}

struct SpatialGrid {
    Float cellSize = 1;
    Float originX = 0, originY = 0;
    int nx = 1, ny = 1;
    vector<vector<int>> cells;
    void build(const vector<Box>& boxes, const Box& total, int target = 200) {
        Float w = max(1e-6, total.right - total.left);
        Float h = max(1e-6, total.bottom - total.top);
        cellSize = max(max(w, h) / (Float)target, 1e-6);
        originX = total.left; originY = total.top;
        nx = max(1, (int)ceil(w / cellSize) + 1);
        ny = max(1, (int)ceil(h / cellSize) + 1);
        if ((long long)nx * ny > 500000) {
            cellSize = max(max(w, h) / 300.0, 1e-6);
            nx = max(1, (int)ceil(w / cellSize) + 1);
            ny = max(1, (int)ceil(h / cellSize) + 1);
        }
        cells.assign(nx * ny, {});
        for (int i = 0; i < boxes.size(); ++i) {
            int x0 = max(0, (int)floor((boxes[i].left - originX) / cellSize));
            int x1 = min(nx-1, (int)floor((boxes[i].right - originX) / cellSize));
            int y0 = max(0, (int)floor((boxes[i].top - originY) / cellSize));
            int y1 = min(ny-1, (int)floor((boxes[i].bottom - originY) / cellSize));
            for (int x = x0; x <= x1; ++x)
                for (int y = y0; y <= y1; ++y)
                    cells[x*ny + y].push_back(i);
        }
    }
    void query(const Point& p, Float rad, vector<int>& out) const {
        int x0 = max(0, (int)floor((p.x - rad - originX) / cellSize));
        int x1 = min(nx-1, (int)floor((p.x + rad - originX) / cellSize));
        int y0 = max(0, (int)floor((p.y - rad - originY) / cellSize));
        int y1 = min(ny-1, (int)floor((p.y + rad - originY) / cellSize));
        for (int x = x0; x <= x1; ++x)
            for (int y = y0; y <= y1; ++y)
                for (int k : cells[x*ny + y])
                    out.push_back(k);
    }
    const vector<int>& at(const Point& p) const {
        static const vector<int> emptyVec;
        int cx = (int)floor((p.x - originX) / cellSize);
        int cy = (int)floor((p.y - originY) / cellSize);
        if (cx < 0 || cx >= nx || cy < 0 || cy >= ny) return emptyVec;
        return cells[cx*ny + cy];
    }
};

// 强制不使用 GJK 路径
bool useGjk = false;
const long long gjkLimit = 1e18;

vector<vector<Point>> gA, gB;
vector<Box> gAb, gBb;
vector<pair<int,int>> gPair;

int nA, nB, nQ;
vector<Point> pA, pB, queries;
Point refB;
bool cA, cBp, bothC;
vector<Point> oneNfp;
Box nfpBox;
vector<Float> ax, ay, dx, dy, invLen2, nx, ny, nc;
vector<vector<Point>> subN;
vector<Box> subNb;
Box allBox;
SpatialGrid pGrid;
vector<int> pStamp;
int pTok = 1;
vector<Segment> bSeg;
vector<Point> bDir;
vector<Float> bInvLen2;
vector<Box> bBox;
Box sBox;
SpatialGrid sGrid;
vector<int> sStamp;
int sTok = 1;
bool xNear = 0, bvhNear = 0, loopIn = 0;
Float sAvg = 0;
int sMax = 0;
vector<vector<Point>> bLoop;
vector<Box> bLoopBox;
vector<Point> leA, leB;
vector<Float> lx1, lx2, ly1, ly2, ldx, ldy, lk;
vector<char> lCross;
vector<vector<int>> lBucket;
Float lby0 = 0, lbi = 1;
int lbc = 0;

struct BVHNode {
    Box bx;
    int left = -1, right = -1;
    int begin = 0, end = 0;
};
vector<int> sOrd;
vector<BVHNode> bvh;
int bvhRoot = -1;

inline void Dedup(const vector<int>& src, vector<int>& seen, int& tok, vector<int>& out) {
    out.clear();
    if (src.empty() || seen.empty()) return;
    tok++;
    if (tok == INT_MAX) { fill(seen.begin(), seen.end(), 0); tok = 1; }
    for (int x : src) {
        if (seen[x] == tok) continue;
        seen[x] = tok;
        out.push_back(x);
    }
}

inline int NextTok(vector<int>& seen, int& tok) {
    tok++;
    if (tok == INT_MAX) { fill(seen.begin(), seen.end(), 0); tok = 1; }
    return tok;
}

pair<Float,Float> SegmentInConvex(const Point& a, const Point& b, const vector<Point>& poly) {
    Float t1 = 0, t2 = 1;
    Point d = b - a;
    int n = poly.size();
    for (int i = 0; i < n; ++i) {
        Point e = poly[(i+1)%n] - poly[i];
        Float num = e ^ (a - poly[i]);
        Float den = e ^ d;
        if (fabs(den) <= EPS) {
            if (num < EPS_EDGE) return {1,0};
        } else if (den > 0) {
            t1 = max(t1, (-num + EPS_EDGE) / den);
        } else {
            t2 = min(t2, (-num - EPS_EDGE) / den);
        }
        if (t1 >= t2 - EPS) return {1,0};
    }
    return {max(0.0, t1), min(1.0, t2)};
}

void AddBSegment(const Point& a, const Point& b) {
    Point d = b - a;
    Float len2 = d.mag2();
    if (len2 <= EPS*EPS) return;
    bSeg.push_back({a,b});
    bDir.push_back(d);
    bInvLen2.push_back(1.0/len2);
    Box bx; bx.insert(a); bx.insert(b);
    bBox.push_back(bx);
    sBox.insert(a); sBox.insert(b);
}

void RebuildBCache() {
    vector<Segment> tmp;
    for (auto& s : bSeg)
        if ((s.end - s.start).mag2() > EPS*EPS)
            tmp.push_back(s);
    bSeg.swap(tmp);
    bDir.clear(); bInvLen2.clear(); bBox.clear();
    sBox = Box();
    for (auto& s : bSeg) {
        Point d = s.end - s.start;
        Float len2 = d.mag2();
        if (len2 <= EPS*EPS) continue;
        bDir.push_back(d);
        bInvLen2.push_back(1.0/len2);
        Box bx; bx.insert(s.start); bx.insert(s.end);
        bBox.push_back(bx);
        sBox.insert(s.start); sBox.insert(s.end);
    }
}

void MergeColinear() {
    if (bSeg.size() < 3) return;
    Float scale = 1;
    if (sBox.ok()) scale = max(scale, max(sBox.right - sBox.left, sBox.bottom - sBox.top));
    Float step = max(1e-10, scale * 1e-9);
    Float invStep = 1.0 / step;
    auto getKey = [&](const Point& p) -> HashKey {
        return {llround(p.x * invStep), llround(p.y * invStep)};
    };
    for (int iter=0; iter<10; ++iter) {
        int n = bSeg.size();
        if (n<3) break;
        vector<HashKey> keyStart(n), keyEnd(n);
        unordered_map<HashKey, vector<int>, HashHash> map;
        map.reserve(n*3);
        for (int i=0;i<n;++i) {
            keyStart[i]=getKey(bSeg[i].start); keyEnd[i]=getKey(bSeg[i].end);
            map[keyStart[i]].push_back(i); map[keyEnd[i]].push_back(i);
        }
        vector<char> del(n,0);
        bool changed=false;
        for (auto& kv : map) {
            auto& vec = kv.second;
            if (vec.size()!=2) continue;
            int x=vec[0], y=vec[1];
            if (x==y||del[x]||del[y]) continue;
            bool xIsStart=(keyStart[x]==kv.first);
            bool yIsStart=(keyStart[y]==kv.first);
            Point p = xIsStart ? bSeg[x].start : bSeg[x].end;
            Point io = xIsStart ? bSeg[x].end : bSeg[x].start;
            Point jo = yIsStart ? bSeg[y].end : bSeg[y].start;
            Point u = io-p, w = jo-p;
            Float u2=u.mag2(), w2=w.mag2();
            if (u2<=EPS*EPS||w2<=EPS*EPS) continue;
            Float cr = u ^ w;
            if (cr*cr > 1e-20*u2*w2) continue;
            if (u*w >= -EPS_EDGE) continue;
            bSeg[x] = {io, jo}; del[y]=1; changed=true;
        }
        if (!changed) break;
        vector<Segment> next;
        for (int i=0;i<n;++i) if (!del[i]) next.push_back(bSeg[i]);
        bSeg.swap(next);
    }
    RebuildBCache();
}

void ExtractBoundary() {
    int m = subN.size();
    if (!m) return;
    for (int i=0;i<m;++i) {
        int k = subN[i].size();
        for (int e=0;e<k;++e) {
            Point a=subN[i][e], b=subN[i][(e+1)%k];
            vector<pair<Float,Float>> intervals = {{0,1}};
            Box bx; bx.insert(a); bx.insert(b);
            for (int j=0;j<m && !intervals.empty();++j) {
                if (i==j) continue;
                if (!bx.hit(subNb[j])) continue;
                auto p = SegmentInConvex(a, b, subN[j]);
                if (p.first >= p.second) continue;
                vector<pair<Float,Float>> tmp;
                for (auto& iv : intervals) {
                    if (iv.second <= p.first+EPS_EDGE || iv.first >= p.second-EPS_EDGE)
                        tmp.push_back(iv);
                    else {
                        if (iv.first < p.first-EPS_EDGE)
                            tmp.emplace_back(iv.first, p.first);
                        if (iv.second > p.second+EPS_EDGE)
                            tmp.emplace_back(p.second, iv.second);
                    }
                }
                intervals.swap(tmp);
            }
            Point d = b - a;
            for (auto& iv : intervals) {
                if (iv.second - iv.first <= 1e-9) continue;
                AddBSegment(a + d * iv.first, a + d * iv.second);
            }
        }
    }
}

inline Float SegCenterX(int i) { return (bBox[i].left + bBox[i].right) * 0.5; }
inline Float SegCenterY(int i) { return (bBox[i].top + bBox[i].bottom) * 0.5; }

int BuildBVH(int l, int r) {
    int idx = bvh.size();
    bvh.emplace_back();
    for (int j=l;j<r;++j) {
        auto& bx = bBox[sOrd[j]];
        bvh[idx].bx.left = min(bvh[idx].bx.left, bx.left);
        bvh[idx].bx.top = min(bvh[idx].bx.top, bx.top);
        bvh[idx].bx.right = max(bvh[idx].bx.right, bx.right);
        bvh[idx].bx.bottom = max(bvh[idx].bx.bottom, bx.bottom);
    }
    if (r-l <= 10) {
        bvh[idx].begin = l; bvh[idx].end = r;
        return idx;
    }
    Float w = bvh[idx].bx.right - bvh[idx].bx.left;
    Float h = bvh[idx].bx.bottom - bvh[idx].bx.top;
    int m = (l+r)/2;
    if (w >= h)
        nth_element(sOrd.begin()+l, sOrd.begin()+m, sOrd.begin()+r,
            [&](int a, int b){ return SegCenterX(a) < SegCenterX(b); });
    else
        nth_element(sOrd.begin()+l, sOrd.begin()+m, sOrd.begin()+r,
            [&](int a, int b){ return SegCenterY(a) < SegCenterY(b); });
    bvh[idx].left = BuildBVH(l,m);
    bvh[idx].right = BuildBVH(m,r);
    return idx;
}

void BuildBVHTree() {
    bvh.clear(); sOrd.resize(bSeg.size());
    iota(sOrd.begin(), sOrd.end(), 0);
    bvhRoot = bSeg.empty() ? -1 : BuildBVH(0, bSeg.size());
}

bool NearBVH(const Point& q, Point& bp, Float& bd2) {
    if (bvhRoot < 0) return false;
    bd2 = INF; bp = q;
    static vector<int> stack;
    stack.clear();
    stack.push_back(bvhRoot);
    auto evaluate = [&](int i) {
        Point& a = bSeg[i].start;
        Point& d = bDir[i];
        Float invLen = bInvLen2[i];
        Float t = ((q.x - a.x)*d.x + (q.y - a.y)*d.y) * invLen;
        t = max(0.0, min(1.0, t));
        Point np(a.x + d.x*t, a.y + d.y*t);
        Float d2 = (np - q).mag2();
        if (d2 < bd2) { bd2 = d2; bp = np; }
    };
    while (!stack.empty()) {
        int x = stack.back(); stack.pop_back();
        if (PointBoxDistanceSquared(q, bvh[x].bx) >= bd2) continue;
        if (bvh[x].left == -1 && bvh[x].right == -1) {
            for (int i=bvh[x].begin; i<bvh[x].end; ++i) evaluate(sOrd[i]);
            continue;
        }
        int lc = bvh[x].left, rc = bvh[x].right;
        Float d1 = lc>=0 ? PointBoxDistanceSquared(q, bvh[lc].bx) : INF;
        Float d2 = rc>=0 ? PointBoxDistanceSquared(q, bvh[rc].bx) : INF;
        if (d1 < d2) {
            if (rc>=0 && d2<bd2) stack.push_back(rc);
            if (lc>=0 && d1<bd2) stack.push_back(lc);
        } else {
            if (lc>=0 && d1<bd2) stack.push_back(lc);
            if (rc>=0 && d2<bd2) stack.push_back(rc);
        }
    }
    return bd2 < INF/2;
}

bool NearLinear(const Point& q, Point& bp, Float& bd2) {
    if (bSeg.empty()) return false;
    bd2 = INF; bp = q;
    auto evaluate = [&](int i) {
        Point& a = bSeg[i].start;
        Point& d = bDir[i];
        Float invLen = bInvLen2[i];
        Float t = ((q.x - a.x)*d.x + (q.y - a.y)*d.y) * invLen;
        t = max(0.0, min(1.0, t));
        Point np(a.x + d.x*t, a.y + d.y*t);
        Float d2 = (np - q).mag2();
        if (d2 < bd2) { bd2 = d2; bp = np; }
    };
    auto& loc = sGrid.at(q);
    for (int i : loc) evaluate(i);
    if (bd2 < 1e-12) return true;
    for (int i=0; i<bSeg.size(); ++i) {
        if (bd2 < INF/2 && PointBoxDistanceSquared(q, bBox[i]) >= bd2) continue;
        evaluate(i);
        if (bd2 < 1e-12) break;
    }
    return bd2 < INF/2;
}

bool OnBoundary(const Point& q) {
    if (!sBox.ok() || !sBox.has(q)) return false;
    auto& ids = sGrid.at(q);
    for (int i : ids)
        if (bBox[i].has(q) && PointOnSegment(bSeg[i].start, bSeg[i].end, q))
            return true;
    static vector<int> tmp, uniq;
    tmp.clear();
    sGrid.query(q, sGrid.cellSize*0.8+1e-7, tmp);
    Dedup(tmp, sStamp, sTok, uniq);
    for (int i : uniq)
        if (bBox[i].has(q) && PointOnSegment(bSeg[i].start, bSeg[i].end, q))
            return true;
    return false;
}

bool BuildLoop() {
    bLoop.clear(); bLoopBox.clear();
    leA.clear(); leB.clear();
    lx1.clear(); lx2.clear(); ly1.clear(); ly2.clear();
    ldx.clear(); ldy.clear(); lk.clear(); lCross.clear();
    lBucket.clear(); lbc=0; lby0=0; lbi=1;
    int n = bSeg.size();
    if (!n || !sBox.ok()) return false;
    Float scale = max(1.0, max(sBox.right - sBox.left, sBox.bottom - sBox.top));
    Float step = max(1e-10, scale * 1e-9);
    Float invStep = 1.0/step;
    auto getKey = [&](const Point& p) -> HashKey {
        return {llround(p.x * invStep), llround(p.y * invStep)};
    };
    vector<HashKey> keyStart(n), keyEnd(n);
    unordered_map<HashKey, vector<int>, HashHash> map;
    map.reserve(n*3);
    for (int i=0;i<n;++i) {
        keyStart[i]=getKey(bSeg[i].start); keyEnd[i]=getKey(bSeg[i].end);
        map[keyStart[i]].push_back(i);
    }
    vector<char> used(n,0);
    int cnt=0; bool allClosed=true;
    for (int i=0;i<n;++i) {
        if (used[i]) continue;
        int cur=i;
        HashKey startKey = keyStart[cur];
        vector<Point> loopPoints;
        loopPoints.push_back(bSeg[cur].start);
        bool closed=false;
        for (int g=0; g<=n+2; ++g) {
            if (used[cur]) { closed=false; break; }
            used[cur]=1; cnt++;
            loopPoints.push_back(bSeg[cur].end);
            HashKey need = keyEnd[cur];
            if (need == startKey) { closed=true; break; }
            auto it = map.find(need);
            if (it == map.end()) { closed=false; break; }
            int nxt=-1; Float best = -INF;
            Point& pd = bDir[cur]; Float p2 = pd.mag2();
            for (int c : it->second) {
                if (used[c]) continue;
                Point& cd = bDir[c]; Float c2 = cd.mag2();
                if (c2<=EPS*EPS || p2<=EPS*EPS) continue;
                Float sc = (pd*cd) / sqrt(p2*c2);
                if (sc > best) { best=sc; nxt=c; }
            }
            if (nxt<0) { closed=false; break; }
            cur = nxt;
        }
        if (!closed || loopPoints.size()<4) { allClosed=false; continue; }
        if ((loopPoints.back() - loopPoints.front()).mag2() <= step*step*4)
            loopPoints.pop_back();
        if (loopPoints.size()<3) { allClosed=false; continue; }
        Box bx; for (auto& p : loopPoints) bx.insert(p);
        bLoop.push_back(loopPoints); bLoopBox.push_back(bx);
    }
    if (cnt != n) allClosed=false;
    if (bLoop.empty()) allClosed=false;
    return allClosed;
}

bool BuildLBucket() {
    leA.clear(); leB.clear();
    lx1.clear(); lx2.clear(); ly1.clear(); ly2.clear();
    ldx.clear(); ldy.clear(); lk.clear(); lCross.clear();
    lBucket.clear(); lbc=0; lby0=0; lbi=1;
    if (bLoop.empty() || !sBox.ok()) return false;
    int edgeCount=0; for (auto& x : bLoop) edgeCount += x.size();
    if (!edgeCount) return false;
    Float height = max(1e-9, sBox.bottom - sBox.top);
    lbc = max(32, min(512, (int)sqrt(edgeCount)*10));
    lby0 = sBox.top; lbi = (Float)lbc / height;
    lBucket.assign(lbc, {});
    auto bucketIndex = [&](Float y) -> int {
        int k = (int)floor((y - lby0) * lbi);
        k = max(0, min(k, lbc-1));
        return k;
    };
    for (auto& lp : bLoop) {
        int n = lp.size();
        for (int i=0;i<n;++i) {
            Point a=lp[i], b=lp[(i+1)%n];
            Float dx = b.x - a.x, dy = b.y - a.y;
            if (dx*dx+dy*dy <= EPS*EPS) continue;
            int id = leA.size();
            leA.push_back(a); leB.push_back(b);
            lx1.push_back(min(a.x,b.x));
            lx2.push_back(max(a.x,b.x));
            ly1.push_back(min(a.y,b.y));
            ly2.push_back(max(a.y,b.y));
            ldx.push_back(dx); ldy.push_back(dy);
            lCross.push_back((char)(fabs(dy) > EPS));
            lk.push_back(fabs(dy) > EPS ? dx/dy : 0.0);
            int k1 = bucketIndex(ly1[id]), k2 = bucketIndex(ly2[id]);
            for (int k=k1; k<=k2; ++k) lBucket[k].push_back(id);
        }
    }
    return !leA.empty();
}

bool InLoop(const Point& q) {
    if (!sBox.ok() || !sBox.has(q) || !lbc) return false;
    int k = (int)floor((q.y - lby0) * lbi);
    k = max(0, min(k, lbc-1));
    auto& ids = lBucket[k];
    bool inside = false;
    for (int i : ids) {
        if (q.y < ly1[i]-EPS_EDGE || q.y > ly2[i]+EPS_EDGE) continue;
        Point& a=leA[i]; Point& b=leB[i];
        if (fabs(a.y - b.y) < EPS_EDGE) continue; // 跳过水平边
        if (q.x >= lx1[i]-EPS_EDGE && q.x <= lx2[i]+EPS_EDGE) {
            Float cr = ldx[i]*(q.y - a.y) - ldy[i]*(q.x - a.x);
            if (fabs(cr) <= EPS_EDGE) {
                if (((q - a) * (q - b)) <= EPS_EDGE) return true;
            }
        }
        if ((a.y > q.y) == (b.y > q.y)) continue;
        if (!lCross[i]) continue;
        Float xi = a.x + (q.y - a.y) * lk[i];
        if (xi >= q.x - EPS_EDGE) inside = !inside;
    }
    return inside;
}

bool InUnion(const Point& q) {
    if (!allBox.has(q)) return false;
    auto& c = pGrid.at(q);
    for (int i : c)
        if (subNb[i].has(q) && PointInConvex(subN[i], q))
            return true;
    static vector<int> tmp, uniq;
    tmp.clear();
    pGrid.query(q, pGrid.cellSize*0.08, tmp);
    Dedup(tmp, pStamp, pTok, uniq);
    for (int i : uniq)
        if (subNb[i].has(q) && PointInConvex(subN[i], q))
            return true;
    return false;
}

Point Support(const vector<Point>& poly, const Point& dir) {
    int best = 0;
    Float maxDot = poly[0] * dir;
    for (int i=1; i<poly.size(); ++i) {
        Float v = poly[i] * dir;
        if (v > maxDot) { maxDot = v; best = i; }
    }
    return poly[best];
}

Point MinkowskiSupport(const vector<Point>& a, const vector<Point>& b, const Point& offset, const Point& dir) {
    Point s1 = Support(a, dir);
    Point s2 = Support(b, Point(-dir.x, -dir.y));
    return s1 - (s2 + offset);
}

Point PerpendicularTo(const Point& v, const Point& t) {
    Point p(-v.y, v.x);
    if ((p * t) < 0) p = p * -1;
    return p;
}

bool Simplex(vector<Point>& simplex, Point& dir) {
    if (simplex.empty()) { dir = Point(1,0); return false; }
    if (simplex.size() == 1) {
        dir = -simplex[0];
        if (dir.mag2() <= EPS*EPS) dir = Point(1,0);
        return false;
    }
    if (simplex.size() == 2) {
        Point B = simplex[0], A = simplex[1];
        Point AB = B - A, AO = -A;
        if ((AB * AO) > 0) dir = PerpendicularTo(AB, AO);
        else { simplex.clear(); simplex.push_back(A); dir = AO; }
        return false;
    }
    Point C = simplex[0], B = simplex[1], A = simplex[2];
    Point AB = B-A, AC = C-A, AO = -A;
    Float c1 = AB ^ AO, c2 = AC ^ AO;
    if (c1 > 0) {
        if ((AB * AO) > 0) { simplex.erase(simplex.begin()); dir = PerpendicularTo(AB, AO); }
        else { simplex.clear(); simplex.push_back(A); dir = AO; }
        return false;
    }
    if (c2 < 0) {
        if ((AC * AO) > 0) { simplex.erase(simplex.begin()+1); dir = PerpendicularTo(AC, AO); }
        else { simplex.clear(); simplex.push_back(A); dir = AO; }
        return false;
    }
    return true;
}

bool GJK(const vector<Point>& a, const vector<Point>& b, const Point& offset, vector<Point>& simplex) {
    const int maxIter = 64;
    simplex.clear();
    Point dir(1,0);
    Point ca, cb;
    for (auto& p : a) ca = ca + p;
    for (auto& p : b) cb = cb + p;
    if (a.size() && b.size()) {
        ca = ca / (Float)a.size();
        cb = cb / (Float)b.size();
        dir = ca - (cb + offset);
        if (dir.mag2() <= EPS*EPS) dir = Point(1,0);
    }
    Point p = MinkowskiSupport(a, b, offset, dir);
    simplex.push_back(p); dir = -p;
    for (int iter=0; iter<maxIter; ++iter) {
        p = MinkowskiSupport(a, b, offset, dir);
        if ((p * dir) <= 0) return false;
        simplex.push_back(p);
        if (Simplex(simplex, dir)) return true;
    }
    return true;
}

bool EPA(const vector<Point>& a, const vector<Point>& b, const Point& offset, const vector<Point>& simplex, Point& out) {
    const int maxIter=64; const Float epsEpa=1e-9;
    if (simplex.size()<3) return false;
    vector<Point> poly = simplex;
    Float area=0;
    for (int i=0; i<poly.size(); ++i)
        area += poly[i] ^ poly[(i+1)%poly.size()];
    if (area<0) reverse(poly.begin(), poly.end());
    for (int iter=0; iter<maxIter; ++iter) {
        Float minDist = INF; int minIdx = -1; Point minNorm;
        for (int i=0; i<poly.size(); ++i) {
            int j=(i+1)%poly.size();
            Point a=poly[i], b=poly[j];
            Point e = b-a;
            Point n(e.y, -e.x);
            Float n2 = n.mag2();
            if (n2<=EPS*EPS) continue;
            n = n / sqrt(n2);
            if ((n*a) > 0) n = n * -1;
            Float d = fabs(n*a);
            if (d < minDist) { minDist=d; minIdx=i; minNorm=n; }
        }
        if (minIdx<0) return false;
        Point sp = MinkowskiSupport(a, b, offset, minNorm);
        Float proj = sp * minNorm;
        if (proj - minDist <= epsEpa) {
            out = minNorm * minDist;
            return true;
        }
        poly.insert(poly.begin()+minIdx+1, sp);
    }
    return false;
}

Point GjkDistance(const Point& v) {
    Point shift = v;
    Float best2 = INF;
    Point best;
    bool hit = false;
    for (auto& pr : gPair) {
        auto& pa = gA[pr.first];
        auto& pb = gB[pr.second];
        if (pa.empty() || pb.empty()) continue;
        Box sbx = gBb[pr.second];
        sbx.left += shift.x; sbx.right += shift.x;
        sbx.top += shift.y; sbx.bottom += shift.y;
        if (!gAb[pr.first].hit(sbx)) continue;
        vector<Point> simplex;
        if (!GJK(pa, pb, shift, simplex)) continue;
        Point penetration;
        if (!EPA(pa, pb, shift, simplex, penetration)) continue;
        Float d2 = penetration.mag2();
        if (d2 < best2) { best2=d2; best=penetration; }
        hit=true;
    }
    if (hit) return (best.mag2() <= 1e-18) ? Point() : best;
    return {};
}

Point SolveConvex(const Point& q) {
    if (!nfpBox.has(q)) return {};
    Float bestDist2 = INF;
    Point bestPoint = q;
    int m = ax.size();
    for (int i=0; i<m; ++i) {
        if (nx[i]*q.x + ny[i]*q.y + nc[i] < -EPS_EDGE) return {};
        Float t = ((q.x - ax[i])*dx[i] + (q.y - ay[i])*dy[i]) * invLen2[i];
        t = max(0.0, min(1.0, t));
        Point np(ax[i] + dx[i]*t, ay[i] + dy[i]*t);
        Float d2 = (np - q).mag2();
        if (d2 < bestDist2) { bestDist2=d2; bestPoint=np; }
    }
    Point res = bestPoint - q;
    return (res.mag2() <= 1e-18) ? Point() : res;
}

bool ExactNear(const Point& q, Point& bp, Float& bd2) {
    if (bSeg.empty() || !sBox.ok()) return false;
    int cx = (int)floor((q.x - sGrid.originX) / sGrid.cellSize);
    int cy = (int)floor((q.y - sGrid.originY) / sGrid.cellSize);
    if (cx<0 || cx>=sGrid.nx || cy<0 || cy>=sGrid.ny) return false;
    bd2=INF; bp=q;
    int tok = NextTok(sStamp, sTok);
    auto evaluate = [&](int i) {
        if (sStamp[i]==tok) return;
        sStamp[i]=tok;
        Point& a = bSeg[i].start; Point& d = bDir[i];
        Float invLen = bInvLen2[i];
        Float t = ((q.x - a.x)*d.x + (q.y - a.y)*d.y) * invLen;
        t = max(0.0, min(1.0, t));
        Point np(a.x + d.x*t, a.y + d.y*t);
        Float d2 = (np - q).mag2();
        if (d2 < bd2) { bd2=d2; bp=np; }
    };
    auto cellDist = [&](int x, int y) -> Float {
        Float x0 = sGrid.originX + x*sGrid.cellSize;
        Float y0 = sGrid.originY + y*sGrid.cellSize;
        Float x1 = x0 + sGrid.cellSize, y1 = y0 + sGrid.cellSize;
        Float dx=0, dy=0;
        if (q.x < x0) dx = x0 - q.x;
        else if (q.x > x1) dx = q.x - x1;
        if (q.y < y0) dy = y0 - q.y;
        else if (q.y > y1) dy = q.y - y1;
        return dx*dx + dy*dy;
    };
    auto visit = [&](int x, int y, bool onlyDist, Float& rmin) {
        if (x<0 || x>=sGrid.nx || y<0 || y>=sGrid.ny) return;
        rmin = min(rmin, cellDist(x,y));
        if (onlyDist) return;
        auto& ids = sGrid.cells[x*sGrid.ny + y];
        for (int i : ids) evaluate(i);
    };
    int maxRadius = max({cx, sGrid.nx-1-cx, cy, sGrid.ny-1-cy});
    for (int r=0; r<=maxRadius; ++r) {
        Float rmin = INF;
        if (r==0) visit(cx, cy, true, rmin);
        else {
            int x1=cx-r, x2=cx+r, y1=cy-r, y2=cy+r;
            for (int x=x1; x<=x2; ++x) {
                visit(x, y1, true, rmin); visit(x, y2, true, rmin);
            }
            for (int y=y1+1; y<=y2-1; ++y) {
                visit(x1, y, true, rmin); visit(x2, y, true, rmin);
            }
        }
        if (bd2 < INF/2 && rmin >= bd2) break;
        if (r==0) visit(cx, cy, false, rmin);
        else {
            int x1=cx-r, x2=cx+r, y1=cy-r, y2=cy+r;
            for (int x=x1; x<=x2; ++x) {
                visit(x, y1, false, rmin); visit(x, y2, false, rmin);
            }
            for (int y=y1+1; y<=y2-1; ++y) {
                visit(x1, y, false, rmin); visit(x2, y, false, rmin);
            }
        }
    }
    return bd2 < INF/2;
}

Point SolveHybrid(const Point& q) {
    if (!allBox.has(q)) return {};
    if (OnBoundary(q)) return Point(0, 0);
    if (loopIn) { if (!InLoop(q)) return {}; }
    else { if (!InUnion(q)) return {}; }
    Float bestDist2 = INF; Point bestPoint = q;
    bool ok = false;
    if (bvhNear) {
        ok = NearBVH(q, bestPoint, bestDist2);
        if (!ok) ok = NearLinear(q, bestPoint, bestDist2);
    } else if (xNear) {
        ok = ExactNear(q, bestPoint, bestDist2);
        if (!ok) ok = NearLinear(q, bestPoint, bestDist2);
    } else {
        ok = NearLinear(q, bestPoint, bestDist2);
    }
    if (!ok) return {};
    Point res = bestPoint - q;
    return (res.mag2() <= 1e-18) ? Point() : res;
}

Point Solve(const Point& v) {
    if (useGjk) return GjkDistance(v);
    Point q = v + refB;
    return bothC ? SolveConvex(q) : SolveHybrid(q);
}

void Prepare() {
    oneNfp.clear(); subN.clear(); subNb.clear();
    bSeg.clear(); bDir.clear(); bInvLen2.clear(); bBox.clear();
    sOrd.clear(); bvh.clear(); bvhRoot=-1;
    nfpBox = Box(); ax.clear(); ay.clear(); dx.clear(); dy.clear();
    invLen2.clear(); nx.clear(); ny.clear(); nc.clear();
    allBox = Box(); sBox = Box();
    pGrid = SpatialGrid(); sGrid = SpatialGrid();
    pStamp.clear(); pTok=1;
    sStamp.clear(); sTok=1;
    xNear = bvhNear = loopIn = false;
    sAvg = 0; sMax = 0;
    bLoop.clear(); bLoopBox.clear();

    pA = CleanPolygon(pA); pB = CleanPolygon(pB);
    nA = pA.size(); nB = pB.size();
    refB = pB[0];
    vector<Point> Bp(nB);
    for (int i=0; i<nB; ++i) Bp[i] = refB - pB[i];
    Bp = CleanPolygon(Bp);
    cA = IsConvex(pA); cBp = IsConvex(Bp);
    bothC = cA && cBp;

    if (bothC) {
        oneNfp = MinkowskiConvolution(pA, Bp);
        int n = oneNfp.size();
        ax.resize(n); ay.resize(n); dx.resize(n); dy.resize(n);
        invLen2.resize(n); nx.resize(n); ny.resize(n); nc.resize(n);
        for (int i=0; i<n; ++i) {
            Point a = oneNfp[i], b = oneNfp[(i+1)%n];
            nfpBox.insert(a);
            Float px = b.x - a.x, py = b.y - a.y;
            ax[i] = a.x; ay[i] = a.y;
            dx[i] = px; dy[i] = py;
            Float len2 = px*px + py*py;
            invLen2[i] = (len2 > EPS*EPS) ? 1.0/len2 : 0.0;
            nx[i] = -py; ny[i] = px;
            nc[i] = py*a.x - px*a.y;
        }
        return;
    }

    auto partsA = cA ? vector<vector<Point>>{pA} : ConvexSplit(pA);
    auto partsB = cBp ? vector<vector<Point>>{Bp} : ConvexSplit(Bp);
    useGjk = false;

    subN.reserve(partsA.size() * partsB.size());
    for (auto& a : partsA)
        for (auto& b : partsB) {
            auto m = MinkowskiConvolution(a, b);
            if (m.size() >= 3 && fabs(PolyArea(m)) > EPS_EDGE)
                subN.push_back(m);
        }
    subNb.resize(subN.size());
    for (int i=0; i<subN.size(); ++i) {
        for (auto& p : subN[i]) {
            subNb[i].insert(p);
            allBox.insert(p);
        }
    }
    if (!subN.empty()) {
        int target = 800;  // 固定较大值，使网格更细
        pGrid.build(subNb, allBox, target);
    }
    pStamp.assign(subN.size(), 0);
    ExtractBoundary();
    if (bSeg.size() >= 900) MergeColinear();
    sStamp.assign(bSeg.size(), 0);
    bvhRoot = -1;
    if (!bSeg.empty()) {
        int target = 700;  // 固定较大值，使网格更细
        sGrid.build(bBox, sBox, target);
        long long sum = 0;
        for (auto& cell : sGrid.cells) {
            sum += cell.size();
            if ((int)cell.size() > sMax) sMax = cell.size();
        }
        int cellCount = max(1, sGrid.nx * sGrid.ny);
        sAvg = (Float)sum / cellCount;
        xNear = (bSeg.size() >= 8000 && sAvg <= 50);
        bvhNear = (bSeg.size() >= 1);
        loopIn = BuildLoop() && BuildLBucket();
        if (bvhNear) BuildBVHTree();
    }
}

void IntToChars(vector<char>& buf, int x) {
    if (x == 0) { buf.push_back('0'); return; }
    if (x < 0) { buf.push_back('-'); x = -x; }
    char tmp[16]; int n=0;
    while (x > 0) { tmp[n++] = x%10 + '0'; x /= 10; }
    while (n--) buf.push_back(tmp[n]);
}

void FloatToChars5(vector<char>& buf, double x) {
    long long s = llround(x * 100000.0);
    if (s == 0) {
        buf.push_back('0'); buf.push_back('.');
        buf.push_back('0'); buf.push_back('0');
        buf.push_back('0'); buf.push_back('0');
        return;
    }
    if (s < 0) { buf.push_back('-'); s = -s; }
    long long ip = s / 100000;
    int fp = s % 100000;
    char tmp[24]; int n=0;
    if (ip == 0) tmp[n++] = '0';
    else while (ip > 0) { tmp[n++] = ip%10 + '0'; ip /= 10; }
    while (n--) buf.push_back(tmp[n]);
    buf.push_back('.');
    buf.push_back((fp/10000)%10 + '0');
    buf.push_back((fp/1000)%10 + '0');
    buf.push_back((fp/100)%10 + '0');
    buf.push_back((fp/10)%10 + '0');
    buf.push_back(fp%10 + '0');
}

int main() {
    setvbuf(stdin, NULL, _IOFBF, 1 << 20);
    setvbuf(stdout, NULL, _IOFBF, 1 << 20);

    scanf("%d%d", &nA, &nB);
    pA.resize(nA);
    for (int i=0; i<nA; ++i) {
        double u,v; scanf("%lf%lf", &u, &v);
        pA[i] = Point(u,v);
    }
    pB.resize(nB);
    for (int i=0; i<nB; ++i) {
        double u,v; scanf("%lf%lf", &u, &v);
        pB[i] = Point(u,v);
    }
    char tmp[16]; scanf("%s", tmp);
    Prepare();
    printf("OK\n");
    fflush(stdout);
    scanf("%d", &nQ);
    vector<char> buf;
    buf.reserve(nQ*30+64);
    IntToChars(buf, nQ); buf.push_back('\n');
    for (int i=0; i<nQ; ++i) {
        double u,v; scanf("%lf%lf", &u, &v);
        Point r = Solve(Point(u,v));
        double ou = fabs(r.x) < EPS_ZERO ? 0.0 : (double)r.x;
        double ov = fabs(r.y) < EPS_ZERO ? 0.0 : (double)r.y;
        FloatToChars5(buf, ou); buf.push_back(' ');
        FloatToChars5(buf, ov); buf.push_back('\n');
    }
    scanf("%s", tmp);
    buf.push_back('O'); buf.push_back('K'); buf.push_back('\n');
    fwrite(buf.data(), 1, buf.size(), stdout);
    fflush(stdout);
    return 0;
}