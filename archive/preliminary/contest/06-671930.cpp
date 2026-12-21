#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <vector>
#include <utility>
#include <set>

using namespace std;

// 基本数值类型与精度控制
using FloatType = double;
static FloatType TOLERANCE        = 1e-10;
static FloatType BOUNDARY_TOL     = 1e-9;
static FloatType ZERO_THRESH      = 1e-7;
static FloatType NEAR_TIE_TOL     = 1e-8;   // 增大容差
static FloatType INTERIOR_EPS     = 1e-8;   // 减小内部点判定阈值
static const FloatType LARGE_VAL    = 1e100;

// ---------- 二维点结构 ----------
struct Point2D {
    FloatType px, py;
    Point2D(FloatType x = 0, FloatType y = 0) : px(x), py(y) {}
    Point2D operator+(const Point2D& o) const { return {px + o.px, py + o.py}; }
    Point2D operator-(const Point2D& o) const { return {px - o.px, py - o.py}; }
    Point2D operator*(FloatType s) const { return {px * s, py * s}; }
    Point2D operator/(FloatType s) const { return {px / s, py / s}; }
    bool operator==(const Point2D& o) const {
        return fabs(px - o.px) <= BOUNDARY_TOL && fabs(py - o.py) <= BOUNDARY_TOL;
    }
    FloatType dot(const Point2D& o) const { return px * o.px + py * o.py; }
    FloatType cross(const Point2D& o) const { return px * o.py - py * o.px; }
    FloatType lengthSq() const { return px * px + py * py; }
    FloatType length() const { return sqrt(lengthSq()); }
};

static inline FloatType crossProduct(const Point2D& a, const Point2D& b, const Point2D& c) {
    return (b - a).cross(c - a);
}

// ---------- 轴对齐包围盒 ----------
struct BoundingBox {
    FloatType minX, minY, maxX, maxY;
    BoundingBox() : minX(LARGE_VAL), minY(LARGE_VAL), maxX(-LARGE_VAL), maxY(-LARGE_VAL) {}
    void expand(const Point2D& pt) {
        minX = min(minX, pt.px);
        minY = min(minY, pt.py);
        maxX = max(maxX, pt.px);
        maxY = max(maxY, pt.py);
    }
    bool isSane() const { return minX <= maxX + BOUNDARY_TOL && minY <= maxY + BOUNDARY_TOL; }
    bool encloses(const Point2D& pt, FloatType eps = BOUNDARY_TOL) const {
        return pt.px >= minX - eps && pt.px <= maxX + eps && pt.py >= minY - eps && pt.py <= maxY + eps;
    }
    bool intersects(const BoundingBox& o) const {
        return minX <= o.maxX + BOUNDARY_TOL && maxX >= o.minX - BOUNDARY_TOL &&
               minY <= o.maxY + BOUNDARY_TOL && maxY >= o.minY - BOUNDARY_TOL;
    }
};

struct Segment { Point2D start, end; };

// ---------- 网格离散化键值 ----------
struct GridKey {
    long long kx = 0, ky = 0;
    bool operator==(const GridKey& o) const { return kx == o.kx && ky == o.ky; }
};
struct GridKeyHasher {
    size_t operator()(const GridKey& k) const {
        return (size_t)k.kx * 1315423911u ^ (size_t)k.ky * 2654435761u;
    }
};

// ---------- 边界线段描述 ----------
struct BorderSegment {
    Point2D start, end, direction;
    FloatType invLenSq;
    BoundingBox bbox;
};
vector<BorderSegment> borderEdges;

int vertCntA, vertCntB, queryCnt;
vector<Point2D> shapeA, shapeB;
Point2D referenceB;
bool isShapeAConvex = false, isShapeBPrimeConvex = false, areBothConvex = false;
vector<Point2D> singleNFPolygon;
BoundingBox convexNFPBBox;
vector<FloatType> convexEdgeAx, convexEdgeAy, convexEdgeDx, convexEdgeDy;
vector<FloatType> convexEdgeInvLenSq, convexEdgeNx, convexEdgeNy, convexEdgeC;
vector<vector<Point2D>> nfpComponents;
vector<BoundingBox> componentBBoxes;
BoundingBox globalBBox;

// ---------- 均匀网格加速结构 ----------
struct UniformGrid {
    FloatType cellDim = 1;
    FloatType originX = 0, originY = 0;
    int cols = 1, rows = 1;
    vector<vector<int>> buckets;
    void construct(const vector<BoundingBox>& boxes, const BoundingBox& total, int targetBuckets = 200);
    void rangeQuery(const Point2D& pt, FloatType radius, vector<int>& out) const;
    const vector<int>& fetchBucket(const Point2D& pt) const;
};
UniformGrid polyGrid;
vector<int> polyVisitStamp;
int polyStampCounter = 1;
BoundingBox edgeBBox;
UniformGrid edgeGrid;
vector<int> edgeVisitStamp;
int edgeStampCounter = 1;
bool useAccurateClosest = false, useTreeClosest = false, useTopoInside = false, useFastInside = false;
FloatType polyAvgOccupancy = 0, edgeAvgOccupancy = 0;
int polyMaxOccupancy = 0, edgeMaxOccupancy = 0;
vector<vector<Point2D>> topoLoops;
vector<BoundingBox> topoLoopBBoxes;
vector<Point2D> loopV0, loopV1;
vector<FloatType> loopMinX, loopMaxX, loopMinY, loopMaxY;
vector<FloatType> loopVecX, loopVecY, loopSlope;
vector<char> loopIsHorizontal;
vector<vector<int>> loopSlabs;
FloatType slabYOrigin = 0, slabInvSize = 1;
int slabCount = 0;

struct BVHNode {
    BoundingBox bbox;
    int leftChild = -1, rightChild = -1;
    int firstIdx = 0, lastIdx = 0;
};
vector<int> edgeOrder;
vector<BVHNode> edgeBVH;
int edgeBVHRoot = -1;

// 前向声明
inline void dedupUsingStamp(const vector<int>& src, vector<int>& seen, int& stamp, vector<int>& out);
inline int advanceStamp(vector<int>& seen, int& stamp);
FloatType computePolygonArea(const vector<Point2D>& poly);
bool isPointOnSegment(const Point2D& a, const Point2D& b, const Point2D& p, FloatType eps = BOUNDARY_TOL);
Point2D closestPointOnSegment(const Point2D& a, const Point2D& b, const Point2D& p);
inline FloatType pointToBBoxDistSq(const Point2D& p, const BoundingBox& bbox);
vector<Point2D> regularizePolygon(vector<Point2D> poly);
bool testConvexity(const vector<Point2D>& poly);
bool isPointInsideConvex(const vector<Point2D>& poly, const Point2D& p);
struct Triplet { int v0, v1, v2; };
vector<Triplet> triangulateEarClip(const vector<Point2D>& poly);
vector<vector<Point2D>> decomposeIntoConvexParts(const vector<Point2D>& poly);
int indexOfLowestPoint(const vector<Point2D>& poly);
vector<Point2D> minkowskiSumOfConvex(const vector<Point2D>& P0, const vector<Point2D>& Q0);
pair<FloatType, FloatType> segmentInsideConvex(const Point2D& s0, const Point2D& s1, const vector<Point2D>& poly);
void registerBorderSegment(const Point2D& a, const Point2D& b);
void refreshBorderCaches();
void unifyCollinearBorders();
void harvestBordersFromNFPs();
void constructEdgeBVH();
bool findClosestViaBVH(const Point2D& q, Point2D& bestPt, FloatType& bestDistSq);
bool findClosestLinearCulled(const Point2D& q, Point2D& bestPt, FloatType& bestDistSq);
bool findClosestExactScan(const Point2D& q, Point2D& bestPt, FloatType& bestDistSq);
bool assembleTopoLoops();
bool setupSlabAcceleration();
bool insideByTopoLoops(const Point2D& q);
bool insideUnionQuick(const Point2D& q);
void fetchContainingComponents(const Point2D& q, vector<int>& out);
void doPreprocessing();
Point2D handleConvexQuery(const Point2D& q);
Point2D handleConcaveQuery(const Point2D& q);
Point2D processQuery(const Point2D& v);

// ========== 辅助清理函数 ==========
vector<Point2D> cleanPolygon(vector<Point2D> poly) {
    if (poly.size() < 3) return {};
    vector<Point2D> cleaned;
    cleaned.reserve(poly.size());
    for (size_t i = 0; i < poly.size(); ++i) {
        const Point2D& a = poly[i];
        const Point2D& b = poly[(i+1)%poly.size()];
        if ((b - a).lengthSq() <= TOLERANCE * TOLERANCE) continue;
        cleaned.push_back(a);
    }
    if (cleaned.size() < 3) return {};
    bool changed = true;
    while (changed && cleaned.size() >= 3) {
        changed = false;
        vector<Point2D> nv;
        nv.reserve(cleaned.size());
        int m = cleaned.size();
        for (int i = 0; i < m; ++i) {
            const Point2D& prev = cleaned[(i+m-1)%m];
            const Point2D& cur  = cleaned[i];
            const Point2D& next = cleaned[(i+1)%m];
            FloatType cr = crossProduct(prev, cur, next);
            if (fabs(cr) <= BOUNDARY_TOL * max((cur-prev).length(), (next-cur).length())) {
                changed = true;
                continue;
            }
            nv.push_back(cur);
        }
        if (nv.size() >= 3) cleaned.swap(nv);
        else cleaned.clear();
    }
    if (cleaned.size() >= 3 && computePolygonArea(cleaned) < 0)
        reverse(cleaned.begin(), cleaned.end());
    return cleaned;
}

// ========== 自交分解 ==========
struct SelfCross {
    Point2D location;
    int edgeIdx;
    FloatType param;
    bool operator<(const SelfCross& o) const {
        if (edgeIdx != o.edgeIdx) return edgeIdx < o.edgeIdx;
        return param < o.param;
    }
};

bool calcSegmentIntersection(const Point2D& a1, const Point2D& a2,
                             const Point2D& b1, const Point2D& b2,
                             FloatType& u, FloatType& v) {
    Point2D dirA = a2 - a1, dirB = b2 - b1;
    FloatType detVal = dirA.cross(dirB);
    if (fabs(detVal) <= TOLERANCE) return false;
    Point2D delta = b1 - a1;
    u = delta.cross(dirB) / detVal;
    v = delta.cross(dirA) / detVal;
    if (u < -TOLERANCE || u > 1.0+TOLERANCE || v < -TOLERANCE || v > 1.0+TOLERANCE) return false;
    return true;
}

vector<SelfCross> locateAllSelfCrossings(const vector<Point2D>& polygon) {
    int sz = polygon.size();
    vector<SelfCross> crosses;
    crosses.reserve(sz * 4);
    for (int i = 0; i < sz; ++i) {
        int j = (i+1) % sz;
        Point2D ai = polygon[i], aj = polygon[j];
        for (int k = i+2; k < sz; ++k) {
            int l = (k+1) % sz;
            if (k == i || k == j || l == i || l == j) continue;
            Point2D bk = polygon[k], bl = polygon[l];
            FloatType tA, tB;
            if (calcSegmentIntersection(ai, aj, bk, bl, tA, tB)) {
                Point2D crossPt = ai + (aj - ai) * tA;
                crosses.push_back({crossPt, i, tA});
                crosses.push_back({crossPt, k, tB});
            }
        }
    }
    sort(crosses.begin(), crosses.end());
    vector<SelfCross> filtered;
    filtered.reserve(crosses.size());
    for (size_t idx = 0; idx < crosses.size(); ++idx) {
        if (idx > 0 && crosses[idx].edgeIdx == crosses[idx-1].edgeIdx &&
            fabs(crosses[idx].param - crosses[idx-1].param) <= TOLERANCE)
            continue;
        filtered.push_back(crosses[idx]);
    }
    return filtered;
}

struct EdgePiece {
    int parentEdge;
    FloatType startT, endT;
    Point2D pStart, pEnd;
};

vector<EdgePiece> dissectPolygonEdges(const vector<Point2D>& poly,
                                      const vector<SelfCross>& crosses) {
    int sz = poly.size();
    vector<EdgePiece> pieces;
    pieces.reserve(sz * 4);
    for (int i = 0; i < sz; ++i) {
        vector<FloatType> params = {0.0, 1.0};
        for (const auto& x : crosses) if (x.edgeIdx == i) params.push_back(x.param);
        sort(params.begin(), params.end());
        params.erase(unique(params.begin(), params.end(),
                            [](FloatType a, FloatType b){ return fabs(a-b)<=TOLERANCE; }), params.end());
        Point2D a = poly[i], b = poly[(i+1)%sz];
        for (size_t k = 0; k+1 < params.size(); ++k) {
            FloatType t0 = params[k], t1 = params[k+1];
            if (t1 - t0 <= TOLERANCE) continue;
            EdgePiece piece;
            piece.parentEdge = i;
            piece.startT = t0; piece.endT = t1;
            piece.pStart = a + (b-a) * t0;
            piece.pEnd   = a + (b-a) * t1;
            pieces.push_back(piece);
        }
    }
    return pieces;
}

vector<vector<Point2D>> formSimplePolysFromPieces(const vector<EdgePiece>& pieces) {
    struct PointHasher {
        size_t operator()(const Point2D& pt) const {
            return hash<long long>()(std::llround(pt.px/TOLERANCE)) ^
                   hash<long long>()(std::llround(pt.py/TOLERANCE));
        }
    };
    unordered_map<Point2D, vector<int>, PointHasher> startMap;
    startMap.reserve(pieces.size() * 2);
    for (size_t i = 0; i < pieces.size(); ++i) startMap[pieces[i].pStart].push_back(i);
    vector<char> consumed(pieces.size(), 0);
    vector<vector<Point2D>> outPolys;
    outPolys.reserve(pieces.size() / 2);
    for (size_t i = 0; i < pieces.size(); ++i) {
        if (consumed[i]) continue;
        vector<Point2D> chain;
        int cur = i;
        Point2D startPt = pieces[cur].pStart;
        chain.push_back(startPt);
        consumed[cur] = 1;
        Point2D nextPt = pieces[cur].pEnd;
        while (true) {
            chain.push_back(nextPt);
            auto it = startMap.find(nextPt);
            if (it == startMap.end()) break;
            int nxt = -1;
            for (int cand : it->second) if (!consumed[cand]) { nxt = cand; break; }
            if (nxt == -1) break;
            consumed[nxt] = 1;
            nextPt = pieces[nxt].pEnd;
            if (nextPt == startPt) break;
        }
        if (chain.size() >= 3 && (chain.back()-chain.front()).lengthSq() > TOLERANCE*TOLERANCE)
            chain.push_back(chain.front());
        if (chain.size() >= 4) {
            chain.pop_back();
            outPolys.push_back(move(chain));
        }
    }
    vector<vector<Point2D>> validPolys;
    validPolys.reserve(outPolys.size());
    for (auto& p : outPolys) {
        if (p.size() >= 3 && fabs(computePolygonArea(p)) > TOLERANCE)
            validPolys.push_back(move(p));
    }
    return validPolys;
}

vector<vector<Point2D>> splitSelfIntersectingPolygon(const vector<Point2D>& poly) {
    if (poly.size() > 2000) return {poly};
    auto crossings = locateAllSelfCrossings(poly);
    if (crossings.empty()) return {poly};
    auto pieces = dissectPolygonEdges(poly, crossings);
    auto polys = formSimplePolysFromPieces(pieces);
    vector<vector<Point2D>> filtered;
    filtered.reserve(polys.size());
    for (auto& p : polys) {
        auto cleaned = cleanPolygon(p);
        if (cleaned.size() >= 3 && fabs(computePolygonArea(cleaned)) > TOLERANCE)
            filtered.push_back(move(cleaned));
    }
    return filtered.empty() ? vector<vector<Point2D>>{poly} : filtered;
}

// ========== 新增辅助函数（凸包优化）==========
static bool isPointOnSegmentEps(const Point2D& p, const Point2D& a, const Point2D& b, FloatType eps = BOUNDARY_TOL) {
    Point2D ab = b - a, ap = p - a;
    if (fabs(ab.cross(ap)) > eps) return false;
    FloatType dot = ap.dot(b - p);
    return dot <= eps;
}

static vector<Point2D> removeCollinearPoints(const vector<Point2D>& poly) {
    int n = poly.size();
    if (n < 3) return poly;
    vector<Point2D> res;
    res.reserve(n);
    for (int i = 0; i < n; ++i) {
        const Point2D& prev = poly[(i+n-1)%n];
        const Point2D& cur  = poly[i];
        const Point2D& next = poly[(i+1)%n];
        FloatType cr = crossProduct(prev, cur, next);
        if (fabs(cr) > BOUNDARY_TOL * max((cur-prev).length(), (next-cur).length())) {
            res.push_back(cur);
        }
    }
    if (res.size() < 3) res = poly;
    return res;
}

// ========== 快速凸分解（凸包差分法，优化版）==========
static vector<Point2D> convexHull(vector<Point2D> pts) {
    if (pts.size() <= 1) return pts;
    sort(pts.begin(), pts.end(), [](const Point2D& a, const Point2D& b) {
        return a.px < b.px || (a.px == b.px && a.py < b.py);
    });
    pts.erase(unique(pts.begin(), pts.end(),
                     [](const Point2D& a, const Point2D& b) {
                         return fabs(a.px - b.px) <= BOUNDARY_TOL && fabs(a.py - b.py) <= BOUNDARY_TOL;
                     }), pts.end());
    if (pts.size() <= 2) return pts;
    
    vector<Point2D> lower, upper;
    lower.reserve(pts.size());
    upper.reserve(pts.size());
    for (size_t i = 0; i < pts.size(); ++i) {
        while (lower.size() >= 2 && crossProduct(lower[lower.size()-2], lower.back(), pts[i]) < -BOUNDARY_TOL)
            lower.pop_back();
        lower.push_back(pts[i]);
    }
    for (int i = (int)pts.size()-1; i >= 0; --i) {
        while (upper.size() >= 2 && crossProduct(upper[upper.size()-2], upper.back(), pts[i]) < -BOUNDARY_TOL)
            upper.pop_back();
        upper.push_back(pts[i]);
    }
    lower.pop_back();
    upper.pop_back();
    lower.insert(lower.end(), upper.begin(), upper.end());
    if (lower.size() < 3) lower = pts;
    return lower;
}

static bool pointInsidePolygon(const vector<Point2D>& poly, const Point2D& p) {
    int n = poly.size();
    bool inside = false;
    for (int i = 0, j = n-1; i < n; j = i++) {
        const Point2D& vi = poly[i];
        const Point2D& vj = poly[j];
        if (isPointOnSegmentEps(p, vi, vj)) return true;
        if ((vi.py > p.py) != (vj.py > p.py) &&
            p.px < (vj.px - vi.px) * (p.py - vi.py) / (vj.py - vi.py) + vi.px)
            inside = !inside;
    }
    return inside;
}

// ---------- 三角剖分合并凸多边形 ----------
static bool isConvexPolygon(const vector<Point2D>& poly) {
    int n = poly.size();
    if (n < 3) return false;
    for (int i = 0; i < n; ++i) {
        if (crossProduct(poly[i], poly[(i+1)%n], poly[(i+2)%n]) < -BOUNDARY_TOL)
            return false;
    }
    return true;
}

static vector<Point2D> buildPolygonFromVertexSet(const vector<Point2D>& origPoly, const set<int>& vertices) {
    vector<Point2D> pts;
    pts.reserve(vertices.size());
    for (int v : vertices) pts.push_back(origPoly[v]);
    vector<Point2D> hull = convexHull(pts);
    if (hull.size() >= 3 && isConvexPolygon(hull)) return hull;
    return {};
}

static vector<vector<Point2D>> mergeTrianglesToConvex(const vector<Point2D>& poly, const vector<Triplet>& tris) {
    int n = tris.size();
    if (n <= 1) {
        vector<vector<Point2D>> res;
        for (auto& t : tris) {
            res.push_back({poly[t.v0], poly[t.v1], poly[t.v2]});
        }
        return res;
    }
    // 构建三角形邻接关系（共享边）
    vector<set<int>> adj(n);
    for (int i = 0; i < n; ++i) {
        for (int j = i+1; j < n; ++j) {
            int cnt = 0;
            int v[2];
            for (int vi : {tris[i].v0, tris[i].v1, tris[i].v2}) {
                if (vi == tris[j].v0 || vi == tris[j].v1 || vi == tris[j].v2) {
                    if (cnt < 2) v[cnt] = vi;
                    ++cnt;
                }
            }
            if (cnt == 2) {
                adj[i].insert(j);
                adj[j].insert(i);
            }
        }
    }
    vector<char> used(n, 0);
    vector<vector<Point2D>> convexParts;
    for (int i = 0; i < n; ++i) {
        if (used[i]) continue;
        // BFS 收集连通分量
        vector<int> comp;
        vector<int> queue = {i};
        used[i] = 1;
        while (!queue.empty()) {
            int cur = queue.back();
            queue.pop_back();
            comp.push_back(cur);
            for (int nb : adj[cur]) {
                if (!used[nb]) {
                    used[nb] = 1;
                    queue.push_back(nb);
                }
            }
        }
        // 尝试将分量中的三角形合并为一个凸多边形
        set<int> vertSet;
        for (int t : comp) {
            vertSet.insert(tris[t].v0);
            vertSet.insert(tris[t].v1);
            vertSet.insert(tris[t].v2);
        }
        vector<Point2D> candidate = buildPolygonFromVertexSet(poly, vertSet);
        if (!candidate.empty()) {
            convexParts.push_back(candidate);
        } else {
            // 无法合并为凸，则每个三角形单独作为凸片
            for (int t : comp) {
                convexParts.push_back({poly[tris[t].v0], poly[tris[t].v1], poly[tris[t].v2]});
            }
        }
    }
    return convexParts;
}

static vector<vector<Point2D>> convexDecomposeFast(const vector<Point2D>& poly) {
    vector<vector<Point2D>> result;
    if (testConvexity(poly)) {
        result.push_back(poly);
        return result;
    }
    vector<Point2D> hull = convexHull(poly);
    if (hull.size() < 3) {
        result.push_back(poly);
        return result;
    }
    hull = regularizePolygon(hull);
    
    vector<vector<Point2D>> components;
    components.reserve(poly.size() / 2);
    vector<Point2D> current;
    current.reserve(64);
    int n = poly.size();
    for (int i = 0; i < n; ++i) {
        const Point2D& p = poly[i];
        bool onHull = false;
        for (size_t j = 0; j < hull.size(); ++j) {
            if (isPointOnSegmentEps(p, hull[j], hull[(j+1)%hull.size()], BOUNDARY_TOL)) {
                onHull = true;
                break;
            }
        }
        if (onHull) {
            if (!current.empty()) {
                current.push_back(p);
                current = removeCollinearPoints(current);
                if (current.size() >= 3 && fabs(computePolygonArea(current)) > TOLERANCE)
                    components.push_back(move(current));
                current.clear();
                current.reserve(64);
            }
        } else {
            if (current.empty()) {
                current.push_back(poly[(i-1+n)%n]);
            }
            current.push_back(p);
        }
    }
    if (!current.empty()) {
        current = removeCollinearPoints(current);
        if (current.size() >= 3 && fabs(computePolygonArea(current)) > TOLERANCE)
            components.push_back(move(current));
    }
    components.push_back(hull);
    
    for (auto& comp : components) {
        if (comp.size() < 3) continue;
        auto cleaned = cleanPolygon(comp);
        if (cleaned.size() < 3) continue;
        if (testConvexity(cleaned)) {
            result.push_back(move(cleaned));
        } else {
            if (cleaned.size() <= 800) {
                auto sub = decomposeIntoConvexParts(cleaned);
                result.insert(result.end(), sub.begin(), sub.end());
            } else {
                result.push_back(move(cleaned));
            }
        }
    }
    if (result.size() > 1) {
        sort(result.begin(), result.end(),
             [](const vector<Point2D>& a, const vector<Point2D>& b) {
                 return fabs(computePolygonArea(a)) > fabs(computePolygonArea(b));
             });
        vector<vector<Point2D>> uniqueRes;
        uniqueRes.reserve(result.size());
        for (size_t i = 0; i < result.size(); ++i) {
            bool dup = false;
            for (size_t j = 0; j < i; ++j) {
                if (result[i].size() == result[j].size() &&
                    fabs(computePolygonArea(result[i]) - computePolygonArea(result[j])) < TOLERANCE) {
                    dup = true;
                    break;
                }
            }
            if (!dup) uniqueRes.push_back(move(result[i]));
        }
        result = move(uniqueRes);
    }
    return result;
}

// ========== 原凸分解（作为回退，用于小规模）==========
static bool pointStrictlyInsidePolygon(const vector<Point2D>& poly, const Point2D& p) {
    int n = poly.size();
    bool inside = false;
    for (int i = 0, j = n-1; i < n; j = i++) {
        const Point2D& vi = poly[i];
        const Point2D& vj = poly[j];
        FloatType y = p.py + 1e-12;
        if (((vi.py > y) != (vj.py > y)) &&
            (p.px < (vj.px - vi.px) * (y - vi.py) / (vj.py - vi.py) + vi.px))
            inside = !inside;
    }
    return inside;
}

static bool isDiagonalInside(const vector<Point2D>& poly, int i, int j) {
    int n = poly.size();
    const Point2D& pi = poly[i];
    const Point2D& pj = poly[j];
    for (int k = 0; k < n; ++k) {
        int l = (k+1)%n;
        if (k == i || k == j || l == i || l == j) continue;
        const Point2D& a = poly[k];
        const Point2D& b = poly[l];
        FloatType u, v;
        if (calcSegmentIntersection(pi, pj, a, b, u, v)) {
            if (u > TOLERANCE && u < 1.0 - TOLERANCE && v > TOLERANCE && v < 1.0 - TOLERANCE)
                return false;
        }
    }
    Point2D mid = (pi + pj) * 0.5;
    return pointStrictlyInsidePolygon(poly, mid);
}

static void splitPolygon(const vector<Point2D>& poly, int i, int j,
                         vector<Point2D>& poly1, vector<Point2D>& poly2) {
    int n = poly.size();
    poly1.clear(); poly2.clear();
    poly1.reserve(n);
    poly2.reserve(n);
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
    if (computePolygonArea(poly1) < 0) reverse(poly1.begin(), poly1.end());
    if (computePolygonArea(poly2) < 0) reverse(poly2.begin(), poly2.end());
}

static void fastConvexDecomposeRecur(const vector<Point2D>& poly,
                                     vector<vector<Point2D>>& result) {
    if (testConvexity(poly)) {
        result.push_back(poly);
        return;
    }
    int n = poly.size();
    int concaveIdx = -1;
    for (int i = 0; i < n; ++i) {
        const Point2D& prev = poly[(i+n-1)%n];
        const Point2D& cur  = poly[i];
        const Point2D& next = poly[(i+1)%n];
        if (crossProduct(prev, cur, next) < -BOUNDARY_TOL) {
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
            vector<Point2D> poly1, poly2;
            splitPolygon(poly, concaveIdx, j, poly1, poly2);
            fastConvexDecomposeRecur(poly1, result);
            fastConvexDecomposeRecur(poly2, result);
            return;
        }
    }
    if (poly.size() <= 200) {
        auto tris = triangulateEarClip(poly);
        if (!tris.empty()) {
            for (auto& t : tris) {
                vector<Point2D> tri = {poly[t.v0], poly[t.v1], poly[t.v2]};
                result.push_back(tri);
            }
            return;
        }
    }
    result.push_back(poly);
}

vector<vector<Point2D>> decomposeIntoConvexParts(const vector<Point2D>& poly) {
    if (testConvexity(poly)) return {poly};
    auto tris = triangulateEarClip(poly);
    if (!tris.empty()) {
        // 尝试合并三角形为凸多边形
        auto merged = mergeTrianglesToConvex(poly, tris);
        if (merged.size() < tris.size() / 2) {
            return merged;
        }
        // 如果合并效果不佳，直接返回三角形列表（每个三角形作为一个凸片）
        vector<vector<Point2D>> res;
        res.reserve(tris.size());
        for (auto& t : tris) {
            res.push_back({poly[t.v0], poly[t.v1], poly[t.v2]});
        }
        return res;
    }
    // 回退到快速凸分解
    return convexDecomposeFast(poly);
}

// ---------- 外环与内环分离 ----------
void classifyOuterAndInnerRings(const vector<vector<Point2D>>& polys,
                                vector<vector<Point2D>>& outer,
                                vector<vector<Point2D>>& inner) {
    outer.clear(); inner.clear();
    for (auto& p : polys) {
        FloatType a = computePolygonArea(p);
        if (a > TOLERANCE) outer.push_back(p);
        else if (a < -TOLERANCE) inner.push_back(p);
    }
}

bool pointInRingSet(const vector<vector<Point2D>>& outer,
                    const vector<vector<Point2D>>& inner,
                    const Point2D& q) {
    bool inAnyOuter = false;
    for (auto& p : outer) if (isPointInsideConvex(p, q)) { inAnyOuter = true; break; }
    if (!inAnyOuter) return false;
    for (auto& h : inner) if (isPointInsideConvex(h, q)) return false;
    return true;
}

// ---------- Grid 实现 ----------
void UniformGrid::construct(const vector<BoundingBox>& boxes, const BoundingBox& total, int targetBuckets) {
    FloatType w = max(1e-6, total.maxX - total.minX);
    FloatType h = max(1e-6, total.maxY - total.minY);
    cellDim = max(max(w, h) / (FloatType)targetBuckets, 1e-6);
    originX = total.minX; originY = total.minY;
    cols = max(1, (int)ceil(w / cellDim) + 1);
    rows = max(1, (int)ceil(h / cellDim) + 1);
    if ((long long)cols * rows > 500000LL) {
        cellDim = max(max(w, h) / 300.0, 1e-6);
        cols = max(1, (int)ceil(w / cellDim) + 1);
        rows = max(1, (int)ceil(h / cellDim) + 1);
    }
    buckets.assign(cols * rows, {});
    size_t avg = boxes.size() / max(1, cols * rows);
    for (auto& bucket : buckets) bucket.reserve(avg + 1);
    for (size_t i = 0; i < boxes.size(); ++i) {
        int c0 = max(0, (int)floor((boxes[i].minX - originX) / cellDim));
        int c1 = min(cols - 1, (int)floor((boxes[i].maxX - originX) / cellDim));
        int r0 = max(0, (int)floor((boxes[i].minY - originY) / cellDim));
        int r1 = min(rows - 1, (int)floor((boxes[i].maxY - originY) / cellDim));
        for (int cx = c0; cx <= c1; ++cx)
            for (int cy = r0; cy <= r1; ++cy)
                buckets[cx * rows + cy].push_back(i);
    }
}
void UniformGrid::rangeQuery(const Point2D& pt, FloatType radius, vector<int>& out) const {
    int c0 = max(0, (int)floor((pt.px - radius - originX) / cellDim));
    int c1 = min(cols - 1, (int)floor((pt.px + radius - originX) / cellDim));
    int r0 = max(0, (int)floor((pt.py - radius - originY) / cellDim));
    int r1 = min(rows - 1, (int)floor((pt.py + radius - originY) / cellDim));
    for (int cx = c0; cx <= c1; ++cx)
        for (int cy = r0; cy <= r1; ++cy)
            for (int idx : buckets[cx * rows + cy]) out.push_back(idx);
}
const vector<int>& UniformGrid::fetchBucket(const Point2D& pt) const {
    static const vector<int> emptyBucket;
    int cx = (int)floor((pt.px - originX) / cellDim);
    int cy = (int)floor((pt.py - originY) / cellDim);
    if (cx < 0 || cx >= cols || cy < 0 || cy >= rows) return emptyBucket;
    return buckets[cx * rows + cy];
}

// ---------- 基础几何工具 ----------
inline void dedupUsingStamp(const vector<int>& src, vector<int>& seen, int& stamp, vector<int>& out) {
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
inline int advanceStamp(vector<int>& seen, int& stamp) {
    ++stamp;
    if (stamp == INT_MAX) {
        fill(seen.begin(), seen.end(), 0);
        stamp = 1;
    }
    return stamp;
}
FloatType computePolygonArea(const vector<Point2D>& poly) {
    FloatType a = 0;
    int sz = (int)poly.size();
    for (int i = 0; i < sz; ++i) a += poly[i].cross(poly[(i+1)%sz]);
    return a * 0.5;
}
bool isPointOnSegment(const Point2D& a, const Point2D& b, const Point2D& p, FloatType eps) {
    Point2D ab = b - a, ap = p - a, bp = p - b;
    if (fabs(ab.cross(ap)) > eps) return false;
    return ap.dot(bp) <= eps;
}
Point2D closestPointOnSegment(const Point2D& a, const Point2D& b, const Point2D& p) {
    Point2D ab = b - a;
    FloatType d = ab.lengthSq();
    if (d <= TOLERANCE*TOLERANCE) return a;
    FloatType t = (p - a).dot(ab) / d;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    return a + ab * t;
}
inline FloatType pointToBBoxDistSq(const Point2D& p, const BoundingBox& bbox) {
    FloatType dx = 0, dy = 0;
    if (p.px < bbox.minX) dx = bbox.minX - p.px;
    else if (p.px > bbox.maxX) dx = p.px - bbox.maxX;
    if (p.py < bbox.minY) dy = bbox.minY - p.py;
    else if (p.py > bbox.maxY) dy = p.py - bbox.maxY;
    return dx*dx + dy*dy;
}
vector<Point2D> regularizePolygon(vector<Point2D> poly) {
    vector<Point2D> clean;
    clean.reserve(poly.size());
    for (const auto& pt : poly) {
        if (clean.empty() || !(pt == clean.back())) clean.push_back(pt);
    }
    if (clean.size() >= 2 && clean.front() == clean.back()) clean.pop_back();
    bool changed = true;
    while (changed && clean.size() >= 3) {
        changed = false;
        vector<Point2D> nv;
        nv.reserve(clean.size());
        int sz = clean.size();
        for (int i = 0; i < sz; ++i) {
            Point2D prev = clean[(i+sz-1)%sz];
            Point2D curr = clean[i];
            Point2D next = clean[(i+1)%sz];
            if ((curr-prev).lengthSq() <= TOLERANCE*TOLERANCE) { changed = true; continue; }
            FloatType cr = (curr-prev).cross(next-curr);
            FloatType maxEdge = max((curr-prev).length(), (next-curr).length());
            if (fabs(cr) <= BOUNDARY_TOL * maxEdge && (next-prev).lengthSq() > TOLERANCE*TOLERANCE) {
                changed = true;
                continue;
            }
            nv.push_back(curr);
        }
        clean.swap(nv);
    }
    if (clean.size() >= 3 && computePolygonArea(clean) < 0) reverse(clean.begin(), clean.end());
    return clean;
}
bool testConvexity(const vector<Point2D>& poly) {
    int sz = poly.size();
    if (sz < 3) return false;
    for (int i = 0; i < sz; ++i) {
        if (crossProduct(poly[i], poly[(i+1)%sz], poly[(i+2)%sz]) < -BOUNDARY_TOL) return false;
    }
    return true;
}
bool isPointInsideConvex(const vector<Point2D>& poly, const Point2D& p) {
    int sz = poly.size();
    if (sz < 3) return false;
    if (isPointOnSegment(poly[0], poly[1], p) || isPointOnSegment(poly[0], poly[sz-1], p)) return true;
    Point2D base = poly[0];
    if ((poly[1]-base).cross(p-base) < -BOUNDARY_TOL) return false;
    if ((poly[sz-1]-base).cross(p-base) > BOUNDARY_TOL) return false;
    int lo = 1, hi = sz-1;
    while (hi - lo > 1) {
        int md = (lo+hi)>>1;
        if ((poly[md]-base).cross(p-base) >= -BOUNDARY_TOL) lo = md;
        else hi = md;
    }
    return crossProduct(poly[lo], poly[hi], p) >= -BOUNDARY_TOL;
}
bool pointStrictlyInsideConvex(const vector<Point2D>& poly, const Point2D& p) {
    int sz = poly.size();
    for (int i = 0; i < sz; ++i) {
        if (crossProduct(poly[i], poly[(i+1)%sz], p) <= BOUNDARY_TOL) return false;
    }
    return true;
}
static inline bool pointInTriangleStrict(const Point2D& a, const Point2D& b, const Point2D& c, const Point2D& p) {
    FloatType d1 = crossProduct(a,b,p), d2 = crossProduct(b,c,p), d3 = crossProduct(c,a,p);
    return d1 > BOUNDARY_TOL && d2 > BOUNDARY_TOL && d3 > BOUNDARY_TOL;
}
vector<Triplet> triangulateEarClip(const vector<Point2D>& poly) {
    int sz = poly.size();
    vector<Triplet> tris;
    if (sz < 3) return tris;
    vector<int> indices(sz);
    iota(indices.begin(), indices.end(), 0);
    auto isEar = [&](int prv, int cur, int nxt, const vector<int>& ids) -> bool {
        Point2D a = poly[ids[prv]], b = poly[ids[cur]], c = poly[ids[nxt]];
        if (crossProduct(a,b,c) < -BOUNDARY_TOL) return false;
        for (size_t i = 0; i < ids.size(); ++i) {
            if ((int)i == prv || (int)i == cur || (int)i == nxt) continue;
            if (pointInTriangleStrict(a,b,c, poly[ids[i]])) return false;
        }
        return true;
    };
    int guard = 0;
    while (indices.size() > 3 && guard <= sz*sz) {
        ++guard;
        int cnt = indices.size();
        bool found = false;
        for (int i = 0; i < cnt; ++i) {
            int prv = (i+cnt-1)%cnt, nxt = (i+1)%cnt;
            if (isEar(prv,i,nxt,indices)) {
                tris.push_back({indices[prv], indices[i], indices[nxt]});
                indices.erase(indices.begin()+i);
                found = true;
                break;
            }
        }
        if (!found) break;
    }
    if (indices.size() == 3) tris.push_back({indices[0], indices[1], indices[2]});
    return tris;
}

int indexOfLowestPoint(const vector<Point2D>& poly) {
    int idx = 0;
    for (size_t i = 1; i < poly.size(); ++i) {
        if (poly[i].py < poly[idx].py - BOUNDARY_TOL ||
            (fabs(poly[i].py-poly[idx].py) <= BOUNDARY_TOL && poly[i].px < poly[idx].px)) idx = i;
    }
    return idx;
}
vector<Point2D> minkowskiSumOfConvex(const vector<Point2D>& P0, const vector<Point2D>& Q0) {
    vector<Point2D> P = regularizePolygon(P0), Q = regularizePolygon(Q0);
    int np = P.size(), nq = Q.size();
    if (np==0 || nq==0) return {};
    int ip = indexOfLowestPoint(P), iq = indexOfLowestPoint(Q);
    vector<Point2D> result;
    result.reserve(np + nq);
    int cntP = 0, cntQ = 0;
    while (cntP < np || cntQ < nq) {
        result.push_back(P[ip%np] + Q[iq%nq]);
        Point2D ep = P[(ip+1)%np] - P[ip%np];
        Point2D eq = Q[(iq+1)%nq] - Q[iq%nq];
        FloatType cr = ep.cross(eq);
        if (cr > BOUNDARY_TOL) { ++ip; ++cntP; }
        else if (cr < -BOUNDARY_TOL) { ++iq; ++cntQ; }
        else { ++ip; ++cntP; ++iq; ++cntQ; }
    }
    return regularizePolygon(result);
}
pair<FloatType, FloatType> segmentInsideConvex(const Point2D& s0, const Point2D& s1, const vector<Point2D>& poly) {
    FloatType tEnter = 0, tExit = 1;
    Point2D d = s1 - s0;
    for (size_t i = 0; i < poly.size(); ++i) {
        Point2D e = poly[(i+1)%poly.size()] - poly[i];
        FloatType num = e.cross(s0 - poly[i]);
        FloatType den = e.cross(d);
        if (fabs(den) <= TOLERANCE) {
            if (num < BOUNDARY_TOL) return make_pair(1.0, 0.0);
            continue;
        } else if (den > 0) {
            tEnter = max(tEnter, (-num+BOUNDARY_TOL)/den);
        } else {
            tExit = min(tExit, (-num-BOUNDARY_TOL)/den);
        }
        if (tEnter >= tExit - TOLERANCE) return make_pair(1.0, 0.0);
    }
    return make_pair(max((FloatType)0, tEnter), min((FloatType)1, tExit));
}
void registerBorderSegment(const Point2D& a, const Point2D& b) {
    Point2D d = b - a;
    FloatType l2 = d.lengthSq();
    if (l2 <= TOLERANCE*TOLERANCE) return;
    BorderSegment seg;
    seg.start = a; seg.end = b; seg.direction = d;
    seg.invLenSq = 1.0 / l2;
    seg.bbox.expand(a); seg.bbox.expand(b);
    borderEdges.push_back(seg);
    edgeBBox.expand(a); edgeBBox.expand(b);
}
void refreshBorderCaches() {
    vector<BorderSegment> filtered;
    filtered.reserve(borderEdges.size());
    for (auto& s : borderEdges) if ((s.end-s.start).lengthSq() > TOLERANCE*TOLERANCE) filtered.push_back(s);
    borderEdges.swap(filtered);
    edgeBBox = BoundingBox();
    for (auto& s : borderEdges) { edgeBBox.expand(s.start); edgeBBox.expand(s.end); }
}
void unifyCollinearBorders() {
    if (borderEdges.size() < 3) return;
    vector<BorderSegment> filtered;
    filtered.reserve(borderEdges.size());
    for (auto& s : borderEdges) {
        if ((s.end - s.start).lengthSq() > TOLERANCE * TOLERANCE)
            filtered.push_back(s);
    }
    borderEdges.swap(filtered);
    if (borderEdges.size() < 3) return;

    FloatType scale = 1.0;
    if (edgeBBox.isSane()) scale = max(scale, max(edgeBBox.maxX-edgeBBox.minX, edgeBBox.maxY-edgeBBox.minY));
    FloatType snap = max(1e-10, scale * 1e-8);  // 增大合并容差
    FloatType invSnap = 1.0 / snap;
    auto keyOf = [&](const Point2D& p) -> GridKey {
        return GridKey{(long long)std::llround(p.px*invSnap), (long long)std::llround(p.py*invSnap)};
    };
    bool changed = true;
    for (int iter=0; iter<20 && changed; ++iter) {
        changed = false;
        int n = borderEdges.size();
        if (n<3) break;
        vector<GridKey> keysA(n), keysB(n);
        unordered_map<GridKey, vector<int>, GridKeyHasher> incident;
        incident.reserve(n * 3);
        for (int i=0; i<n; ++i) {
            keysA[i] = keyOf(borderEdges[i].start);
            keysB[i] = keyOf(borderEdges[i].end);
            incident[keysA[i]].push_back(i);
            incident[keysB[i]].push_back(i);
        }
        vector<char> dead(n,0);
        for (auto& it : incident) {
            auto& v = it.second;
            if (v.size() != 2) continue;
            int i=v[0], j=v[1];
            if (i==j || dead[i] || dead[j]) continue;
            bool iAtStart = (keysA[i]==it.first);
            bool jAtStart = (keysA[j]==it.first);
            Point2D com = iAtStart ? borderEdges[i].start : borderEdges[i].end;
            Point2D otherI = iAtStart ? borderEdges[i].end : borderEdges[i].start;
            Point2D otherJ = jAtStart ? borderEdges[j].end : borderEdges[j].start;
            Point2D u = otherI - com, w = otherJ - com;
            FloatType lu2 = u.lengthSq(), lw2 = w.lengthSq();
            if (lu2<=TOLERANCE*TOLERANCE || lw2<=TOLERANCE*TOLERANCE) continue;
            FloatType cr = u.cross(w);
            if (cr*cr > 1e-20 * lu2 * lw2) continue;
            if (u.dot(w) >= -BOUNDARY_TOL) continue;
            borderEdges[i].start = otherI; borderEdges[i].end = otherJ;
            borderEdges[i].direction = borderEdges[i].end - borderEdges[i].start;
            borderEdges[i].invLenSq = 1.0 / borderEdges[i].direction.lengthSq();
            borderEdges[i].bbox = BoundingBox();
            borderEdges[i].bbox.expand(otherI); borderEdges[i].bbox.expand(otherJ);
            dead[j]=1;
            changed=true;
        }
        if (!changed) break;
        vector<BorderSegment> next;
        next.reserve(borderEdges.size());
        for (int i=0; i<n; ++i) if (!dead[i]) next.push_back(borderEdges[i]);
        borderEdges.swap(next);
    }
    refreshBorderCaches();
}
void harvestBordersFromNFPs() {
    int numComp = nfpComponents.size();
    if (numComp == 0) return;
    for (int i = 0; i < numComp; ++i) {
        int sz = nfpComponents[i].size();
        for (int e = 0; e < sz; ++e) {
            Point2D ea = nfpComponents[i][e], eb = nfpComponents[i][(e+1)%sz];
            vector<pair<FloatType,FloatType>> alive;
            alive.reserve(8);
            alive.push_back(make_pair(0.0, 1.0));
            BoundingBox ebBox; ebBox.expand(ea); ebBox.expand(eb);
            for (int j = 0; j < numComp && !alive.empty(); ++j) {
                if (j == i) continue;
                if (!ebBox.intersects(componentBBoxes[j])) continue;
                auto clip = segmentInsideConvex(ea, eb, nfpComponents[j]);
                if (clip.first >= clip.second) continue;
                vector<pair<FloatType,FloatType>> nextAlive;
                nextAlive.reserve(alive.size() * 2);
                for (size_t k = 0; k < alive.size(); ++k) {
                    FloatType s = alive[k].first, t = alive[k].second;
                    if (t <= clip.first+BOUNDARY_TOL || s >= clip.second-BOUNDARY_TOL) {
                        nextAlive.push_back(make_pair(s, t));
                    } else {
                        if (s < clip.first-BOUNDARY_TOL) nextAlive.push_back(make_pair(s, clip.first));
                        if (t > clip.second+BOUNDARY_TOL) nextAlive.push_back(make_pair(clip.second, t));
                    }
                }
                alive.swap(nextAlive);
            }
            Point2D d = eb - ea;
            FloatType scale = max(1.0, max(globalBBox.maxX - globalBBox.minX, globalBBox.maxY - globalBBox.minY));
            for (size_t k = 0; k < alive.size(); ++k) {
                FloatType s = alive[k].first, t = alive[k].second;
                if (t - s > 1e-8 * scale) registerBorderSegment(ea + d*s, ea + d*t);
            }
        }
    }
}
inline FloatType edgeCenterX(int idx) { return (borderEdges[idx].bbox.minX + borderEdges[idx].bbox.maxX)*0.5; }
inline FloatType edgeCenterY(int idx) { return (borderEdges[idx].bbox.minY + borderEdges[idx].bbox.maxY)*0.5; }
int buildBVHRec(int l, int r) {
    int id = edgeBVH.size();
    edgeBVH.push_back(BVHNode());
    for (int i=l; i<r; ++i) {
        const BoundingBox& b = borderEdges[edgeOrder[i]].bbox;
        edgeBVH[id].bbox.minX = min(edgeBVH[id].bbox.minX, b.minX);
        edgeBVH[id].bbox.minY = min(edgeBVH[id].bbox.minY, b.minY);
        edgeBVH[id].bbox.maxX = max(edgeBVH[id].bbox.maxX, b.maxX);
        edgeBVH[id].bbox.maxY = max(edgeBVH[id].bbox.maxY, b.maxY);
    }
    if (r-l <= 8) { edgeBVH[id].firstIdx = l; edgeBVH[id].lastIdx = r; return id; }
    FloatType spanX = edgeBVH[id].bbox.maxX - edgeBVH[id].bbox.minX;
    FloatType spanY = edgeBVH[id].bbox.maxY - edgeBVH[id].bbox.minY;
    int m = (l+r)>>1;
    if (spanX >= spanY) {
        nth_element(edgeOrder.begin()+l, edgeOrder.begin()+m, edgeOrder.begin()+r,
                    [](int a, int b) { return edgeCenterX(a) < edgeCenterX(b); });
    } else {
        nth_element(edgeOrder.begin()+l, edgeOrder.begin()+m, edgeOrder.begin()+r,
                    [](int a, int b) { return edgeCenterY(a) < edgeCenterY(b); });
    }
    edgeBVH[id].leftChild = buildBVHRec(l, m);
    edgeBVH[id].rightChild = buildBVHRec(m, r);
    return id;
}
void constructEdgeBVH() {
    edgeBVH.clear();
    edgeOrder.resize(borderEdges.size());
    iota(edgeOrder.begin(), edgeOrder.end(), 0);
    edgeBVHRoot = borderEdges.empty() ? -1 : buildBVHRec(0, edgeOrder.size());
}
bool findClosestViaBVH(const Point2D& q, Point2D& bestPt, FloatType& bestDistSq) {
    if (edgeBVHRoot < 0) return false;
    bestDistSq = LARGE_VAL; bestPt = q;
    bool bestIsEndpoint = true;
    FloatType qx = q.px, qy = q.py;
    vector<int> stk; stk.reserve(64); stk.push_back(edgeBVHRoot);
    auto relax = [&](int idx) {
        const auto& seg = borderEdges[idx];
        FloatType t = ((qx - seg.start.px)*seg.direction.px + (qy - seg.start.py)*seg.direction.py) * seg.invLenSq;
        if (t<0) t=0; else if (t>1) t=1;
        FloatType cx = seg.start.px + seg.direction.px*t, cy = seg.start.py + seg.direction.py*t;
        FloatType d2 = (cx-qx)*(cx-qx) + (cy-qy)*(cy-qy);
        bool candInternal = (t > INTERIOR_EPS && t < 1.0-INTERIOR_EPS);
        bool candEndpoint = (t <= INTERIOR_EPS || t >= 1.0-INTERIOR_EPS);
        bool bestInternal = !bestIsEndpoint;
        if (d2+NEAR_TIE_TOL < bestDistSq ||
            (fabs(d2-bestDistSq)<=NEAR_TIE_TOL && candEndpoint && !bestIsEndpoint)) {
            bestDistSq = d2; bestPt = Point2D(cx,cy); bestIsEndpoint = candEndpoint;
        }
    };
    const auto& local = edgeGrid.fetchBucket(q);
    for (int idx : local) relax(idx);
    while (!stk.empty()) {
        int id = stk.back(); stk.pop_back();
        const auto& node = edgeBVH[id];
        if (pointToBBoxDistSq(q, node.bbox) >= bestDistSq) continue;
        if (node.leftChild<0 && node.rightChild<0) {
            for (int i=node.firstIdx; i<node.lastIdx; ++i) relax(edgeOrder[i]);
            continue;
        }
        int lc = node.leftChild, rc = node.rightChild;
        FloatType dl = lc>=0 ? pointToBBoxDistSq(q, edgeBVH[lc].bbox) : LARGE_VAL;
        FloatType dr = rc>=0 ? pointToBBoxDistSq(q, edgeBVH[rc].bbox) : LARGE_VAL;
        if (dl < dr) {
            if (rc>=0 && dr<bestDistSq) stk.push_back(rc);
            if (lc>=0 && dl<bestDistSq) stk.push_back(lc);
        } else {
            if (lc>=0 && dl<bestDistSq) stk.push_back(lc);
            if (rc>=0 && dr<bestDistSq) stk.push_back(rc);
        }
    }
    return bestDistSq < LARGE_VAL/2;
}
bool findClosestLinearCulled(const Point2D& q, Point2D& bestPt, FloatType& bestDistSq) {
    if (borderEdges.empty()) return false;
    bestDistSq = LARGE_VAL; bestPt = q;
    bool bestIsEndpoint = true;
    FloatType qx = q.px, qy = q.py;
    auto relax = [&](int idx) {
        const auto& seg = borderEdges[idx];
        FloatType t = ((qx - seg.start.px)*seg.direction.px + (qy - seg.start.py)*seg.direction.py) * seg.invLenSq;
        if (t<0) t=0; else if (t>1) t=1;
        FloatType cx = seg.start.px + seg.direction.px*t, cy = seg.start.py + seg.direction.py*t;
        FloatType d2 = (cx-qx)*(cx-qx) + (cy-qy)*(cy-qy);
        bool candInternal = (t > INTERIOR_EPS && t < 1.0-INTERIOR_EPS);
        bool candEndpoint = (t <= INTERIOR_EPS || t >= 1.0-INTERIOR_EPS);
        bool bestInternal = !bestIsEndpoint;
        if (d2+NEAR_TIE_TOL < bestDistSq ||
            (fabs(d2-bestDistSq)<=NEAR_TIE_TOL && candEndpoint && !bestIsEndpoint)) {
            bestDistSq = d2; bestPt = Point2D(cx,cy); bestIsEndpoint = candEndpoint;
        }
    };
    const auto& local = edgeGrid.fetchBucket(q);
    for (int idx : local) relax(idx);
    for (size_t i=0; i<borderEdges.size(); ++i) {
        if (bestDistSq <= 1e-12) break;
        if (pointToBBoxDistSq(q, borderEdges[i].bbox) >= bestDistSq) continue;
        relax(i);
    }
    return bestDistSq < LARGE_VAL/2;
}
bool isOnAnyBorder(const Point2D& q) {
    if (!edgeBBox.isSane() || !edgeBBox.encloses(q)) return false;
    const auto& ids = edgeGrid.fetchBucket(q);
    for (int idx : ids) if (borderEdges[idx].bbox.encloses(q) && isPointOnSegment(borderEdges[idx].start, borderEdges[idx].end, q)) return true;
    static vector<int> near, uniq;
    near.clear();
    edgeGrid.rangeQuery(q, edgeGrid.cellDim*0.8+1e-7, near);
    dedupUsingStamp(near, edgeVisitStamp, edgeStampCounter, uniq);
    for (int idx : uniq) if (borderEdges[idx].bbox.encloses(q) && isPointOnSegment(borderEdges[idx].start, borderEdges[idx].end, q)) return true;
    return false;
}
bool assembleTopoLoops() {
    topoLoops.clear(); topoLoopBBoxes.clear();
    loopV0.clear(); loopV1.clear(); loopMinX.clear(); loopMaxX.clear();
    loopMinY.clear(); loopMaxY.clear(); loopVecX.clear(); loopVecY.clear();
    loopSlope.clear(); loopIsHorizontal.clear(); loopSlabs.clear();
    slabCount=0; slabYOrigin=0; slabInvSize=1;
    int n = borderEdges.size();
    if (n==0 || !edgeBBox.isSane()) return false;
    FloatType scale = max(1.0, max(edgeBBox.maxX-edgeBBox.minX, edgeBBox.maxY-edgeBBox.minY));
    FloatType snap = max(1e-10, scale*1e-8);
    FloatType invSnap = 1.0/snap;
    auto keyOf = [&](const Point2D& p) -> GridKey {
        return GridKey{(long long)std::llround(p.px*invSnap), (long long)std::llround(p.py*invSnap)};
    };
    vector<GridKey> sKey(n), eKey(n);
    unordered_map<GridKey, vector<int>, GridKeyHasher> startMap;
    startMap.reserve(n*3);
    for (int i=0; i<n; ++i) { sKey[i]=keyOf(borderEdges[i].start); eKey[i]=keyOf(borderEdges[i].end); startMap[sKey[i]].push_back(i); }
    vector<char> consumed(n,0);
    int consumedCnt=0;
    bool allClosed=true;
    for (int i=0; i<n; ++i) {
        if (consumed[i]) continue;
        int cur=i;
        GridKey loopStart = sKey[cur];
        vector<Point2D> loop; loop.reserve(16);
        loop.push_back(borderEdges[cur].start);
        bool closed=false;
        for (int guard=0; guard<=n+2; ++guard) {
            if (consumed[cur]) { closed=false; break; }
            consumed[cur]=1; ++consumedCnt;
            loop.push_back(borderEdges[cur].end);
            GridKey need = eKey[cur];
            if (need == loopStart) { closed=true; break; }
            auto it = startMap.find(need);
            if (it==startMap.end()) { closed=false; break; }
            int nxt=-1;
            FloatType bestScore=-LARGE_VAL;
            const Point2D& prevDir = borderEdges[cur].direction;
            FloatType prevL2 = prevDir.lengthSq();
            for (int cand : it->second) {
                if (consumed[cand]) continue;
                const Point2D& dir = borderEdges[cand].direction;
                FloatType l2 = dir.lengthSq();
                if (l2<=TOLERANCE*TOLERANCE || prevL2<=TOLERANCE*TOLERANCE) continue;
                FloatType score = prevDir.dot(dir)/sqrt(prevL2*l2);
                if (score > bestScore) { bestScore=score; nxt=cand; }
            }
            if (nxt<0) { closed=false; break; }
            cur=nxt;
        }
        if (!closed || loop.size()<4) { allClosed=false; continue; }
        if ((loop.back()-loop.front()).lengthSq() <= snap*snap*4) loop.pop_back();
        if (loop.size()<3) { allClosed=false; continue; }
        FloatType area = computePolygonArea(loop);
        if (area < -TOLERANCE) reverse(loop.begin(), loop.end());
        if (fabs(area) <= TOLERANCE) continue;
        BoundingBox bb; for (auto& p : loop) bb.expand(p);
        topoLoops.push_back(loop); topoLoopBBoxes.push_back(bb);
    }
    if (consumedCnt != n) allClosed=false;
    if (topoLoops.empty()) allClosed=false;
    return allClosed;
}
bool setupSlabAcceleration() {
    loopV0.clear(); loopV1.clear(); loopMinX.clear(); loopMaxX.clear();
    loopMinY.clear(); loopMaxY.clear(); loopVecX.clear(); loopVecY.clear();
    loopSlope.clear(); loopIsHorizontal.clear(); loopSlabs.clear();
    slabCount=0; slabYOrigin=0; slabInvSize=1;
    if (topoLoops.empty() || !edgeBBox.isSane()) return false;
    int totalEdges=0;
    for (auto& lp : topoLoops) totalEdges += lp.size();
    if (totalEdges<=0) return false;
    loopV0.reserve(totalEdges); loopV1.reserve(totalEdges);
    loopMinX.reserve(totalEdges); loopMaxX.reserve(totalEdges);
    loopMinY.reserve(totalEdges); loopMaxY.reserve(totalEdges);
    loopVecX.reserve(totalEdges); loopVecY.reserve(totalEdges);
    loopSlope.reserve(totalEdges); loopIsHorizontal.reserve(totalEdges);
    FloatType spanY = max(1e-9, edgeBBox.maxY - edgeBBox.minY);
    slabCount = max(32, min(512, (int)sqrt((double)totalEdges)*10));
    slabYOrigin = edgeBBox.minY;
    slabInvSize = (FloatType)slabCount / spanY;
    loopSlabs.assign(slabCount, {});
    auto slabIndex = [&](FloatType y) -> int {
        int b = (int)floor((y - slabYOrigin) * slabInvSize);
        if (b<0) b=0; if (b>=slabCount) b=slabCount-1; return b;
    };
    for (auto& lp : topoLoops) {
        int sz = lp.size();
        for (int i=0; i<sz; ++i) {
            const Point2D& a = lp[i], & b = lp[(i+1)%sz];
            FloatType dx = b.px - a.px, dy = b.py - a.py;
            if (dx*dx+dy*dy <= TOLERANCE*TOLERANCE) continue;
            int id = loopV0.size();
            loopV0.push_back(a); loopV1.push_back(b);
            FloatType xmin = min(a.px,b.px), xmax = max(a.px,b.px);
            FloatType ymin = min(a.py,b.py), ymax = max(a.py,b.py);
            loopMinX.push_back(xmin); loopMaxX.push_back(xmax);
            loopMinY.push_back(ymin); loopMaxY.push_back(ymax);
            loopVecX.push_back(dx); loopVecY.push_back(dy);
            loopIsHorizontal.push_back((char)(fabs(dy)>TOLERANCE));
            loopSlope.push_back(fabs(dy)>TOLERANCE ? (dx/dy) : 0.0);
            int b0 = slabIndex(ymin), b1 = slabIndex(ymax);
            for (int bi=b0; bi<=b1; ++bi) loopSlabs[bi].push_back(id);
        }
    }
    return !loopV0.empty();
}
bool insideByTopoLoops(const Point2D& q) {
    if (!edgeBBox.isSane() || !edgeBBox.encloses(q) || slabCount<=0) return false;
    FloatType qx=q.px, qy=q.py;
    int b = (int)floor((qy - slabYOrigin) * slabInvSize);
    if (b<0) b=0; if (b>=slabCount) b=slabCount-1;
    const auto& ids = loopSlabs[b];
    bool inside = false;
    for (int id : ids) {
        if (qy < loopMinY[id]-BOUNDARY_TOL || qy > loopMaxY[id]+BOUNDARY_TOL) continue;
        const Point2D& a = loopV0[id];
        const Point2D& bb = loopV1[id];
        if (qx >= loopMinX[id]-BOUNDARY_TOL && qx <= loopMaxX[id]+BOUNDARY_TOL) {
            FloatType apx = qx - a.px, apy = qy - a.py;
            FloatType cr = loopVecX[id]*apy - loopVecY[id]*apx;
            if (fabs(cr) <= BOUNDARY_TOL) {
                FloatType bpx = qx - bb.px, bpy = qy - bb.py;
                if (apx*bpx + apy*bpy <= BOUNDARY_TOL) return true;
            }
        }
        if ((a.py > qy) == (bb.py > qy)) continue;
        if (fabs(loopVecY[id]) <= TOLERANCE) continue;
        FloatType xint = a.px + (qy - a.py) * loopSlope[id];
        if (xint >= qx - BOUNDARY_TOL) inside = !inside;
    }
    return inside;
}
inline bool insideUnionQuickCell(const Point2D& q) {
    const auto& cell = polyGrid.fetchBucket(q);
    for (int idx : cell) if (componentBBoxes[idx].encloses(q) && isPointInsideConvex(nfpComponents[idx], q)) return true;
    return false;
}
bool insideUnionQuick(const Point2D& q) {
    if (!globalBBox.encloses(q)) return false;
    if (insideUnionQuickCell(q)) return true;
    static vector<int> near, uniq;
    near.clear();
    FloatType r = max(1e-8, polyGrid.cellDim * 0.08);
    polyGrid.rangeQuery(q, r, near);
    dedupUsingStamp(near, polyVisitStamp, polyStampCounter, uniq);
    for (int idx : uniq) if (componentBBoxes[idx].encloses(q) && isPointInsideConvex(nfpComponents[idx], q)) return true;
    return false;
}
void fetchContainingComponents(const Point2D& q, vector<int>& out) {
    out.clear();
    if (!globalBBox.encloses(q)) return;
    const auto& cell = polyGrid.fetchBucket(q);
    for (int idx : cell) if (componentBBoxes[idx].encloses(q) && isPointInsideConvex(nfpComponents[idx], q)) out.push_back(idx);
    if (!out.empty()) return;
    static vector<int> near, uniq;
    near.clear();
    polyGrid.rangeQuery(q, polyGrid.cellDim * 1.25, near);
    dedupUsingStamp(near, polyVisitStamp, polyStampCounter, uniq);
    for (int idx : uniq) if (componentBBoxes[idx].encloses(q) && isPointInsideConvex(nfpComponents[idx], q)) out.push_back(idx);
}
bool findClosestExactScan(const Point2D& q, Point2D& bestPt, FloatType& bestDistSq) {
    if (borderEdges.empty() || !edgeBBox.isSane()) return false;
    int cx = (int)floor((q.px - edgeGrid.originX) / edgeGrid.cellDim);
    int cy = (int)floor((q.py - edgeGrid.originY) / edgeGrid.cellDim);
    if (cx<0 || cx>=edgeGrid.cols || cy<0 || cy>=edgeGrid.rows) return false;
    bestDistSq = LARGE_VAL; bestPt = q;
    bool bestIsEndpoint = true;
    FloatType qx=q.px, qy=q.py;
    const int stamp = advanceStamp(edgeVisitStamp, edgeStampCounter);
    auto relax = [&](int idx) {
        if (edgeVisitStamp[idx]==stamp) return;
        edgeVisitStamp[idx]=stamp;
        const auto& seg = borderEdges[idx];
        FloatType t = ((qx - seg.start.px)*seg.direction.px + (qy - seg.start.py)*seg.direction.py) * seg.invLenSq;
        if (t<0) t=0; else if (t>1) t=1;
        FloatType cx = seg.start.px + seg.direction.px*t, cy = seg.start.py + seg.direction.py*t;
        FloatType d2 = (cx-qx)*(cx-qx) + (cy-qy)*(cy-qy);
        bool candInternal = (t > INTERIOR_EPS && t < 1.0-INTERIOR_EPS);
        bool candEndpoint = (t <= INTERIOR_EPS || t >= 1.0-INTERIOR_EPS);
        bool bestInternal = !bestIsEndpoint;
        if (d2+NEAR_TIE_TOL < bestDistSq ||
            (fabs(d2-bestDistSq)<=NEAR_TIE_TOL && candEndpoint && !bestIsEndpoint)) {
            bestDistSq = d2; bestPt = Point2D(cx,cy); bestIsEndpoint = candEndpoint;
        }
    };
    auto cellMinDistSq = [&](int x, int y) -> FloatType {
        FloatType x0 = edgeGrid.originX + x*edgeGrid.cellDim, y0 = edgeGrid.originY + y*edgeGrid.cellDim;
        FloatType x1 = x0+edgeGrid.cellDim, y1 = y0+edgeGrid.cellDim;
        FloatType dx=0, dy=0;
        if (qx < x0) dx = x0 - qx; else if (qx > x1) dx = qx - x1;
        if (qy < y0) dy = y0 - qy; else if (qy > y1) dy = qy - y1;
        return dx*dx+dy*dy;
    };
    auto visit = [&](int x, int y, bool probeOnly, FloatType& ringMin) {
        if (x<0 || x>=edgeGrid.cols || y<0 || y>=edgeGrid.rows) return;
        ringMin = min(ringMin, cellMinDistSq(x,y));
        if (probeOnly) return;
        const auto& ids = edgeGrid.buckets[x*edgeGrid.rows + y];
        for (int idx : ids) relax(idx);
    };
    int maxRing = max({cx, edgeGrid.cols-1-cx, cy, edgeGrid.rows-1-cy});
    for (int r=0; r<=maxRing; ++r) {
        FloatType ringMin = LARGE_VAL;
        if (r==0) { visit(cx,cy,true,ringMin); }
        else {
            int xL=cx-r, xR=cx+r, yB=cy-r, yT=cy+r;
            for (int x=xL; x<=xR; ++x) { visit(x,yB,true,ringMin); visit(x,yT,true,ringMin); }
            for (int y=yB+1; y<=yT-1; ++y) { visit(xL,y,true,ringMin); visit(xR,y,true,ringMin); }
        }
        if (bestDistSq<LARGE_VAL/2 && ringMin>=bestDistSq) break;
        if (r==0) { visit(cx,cy,false,ringMin); }
        else {
            int xL=cx-r, xR=cx+r, yB=cy-r, yT=cy+r;
            for (int x=xL; x<=xR; ++x) { visit(x,yB,false,ringMin); visit(x,yT,false,ringMin); }
            for (int y=yB+1; y<=yT-1; ++y) { visit(xL,y,false,ringMin); visit(xR,y,false,ringMin); }
        }
    }
    return bestDistSq < LARGE_VAL/2;
}
void doPreprocessing() {
    singleNFPolygon.clear();
    nfpComponents.clear();
    componentBBoxes.clear();
    borderEdges.clear();
    edgeOrder.clear();
    edgeBVH.clear();
    edgeBVHRoot = -1;
    convexNFPBBox = BoundingBox();
    convexEdgeAx.clear(); convexEdgeAy.clear(); convexEdgeDx.clear(); convexEdgeDy.clear();
    convexEdgeInvLenSq.clear(); convexEdgeNx.clear(); convexEdgeNy.clear(); convexEdgeC.clear();
    globalBBox = BoundingBox();
    edgeBBox = BoundingBox();
    polyGrid = UniformGrid();
    edgeGrid = UniformGrid();
    polyVisitStamp.clear();
    polyStampCounter = 1;
    edgeVisitStamp.clear();
    edgeStampCounter = 1;
    useAccurateClosest = false; useTreeClosest = false; useTopoInside = false; useFastInside = false;
    polyAvgOccupancy = 0; polyMaxOccupancy = 0; edgeAvgOccupancy = 0; edgeMaxOccupancy = 0;
    topoLoops.clear(); topoLoopBBoxes.clear();

    shapeA = cleanPolygon(shapeA);
    shapeB = cleanPolygon(shapeB);
    if (shapeA.size() < 3 || shapeB.size() < 3) return;

    auto polysA = splitSelfIntersectingPolygon(shapeA);
    auto polysB = splitSelfIntersectingPolygon(shapeB);

    BoundingBox totalBBox;
    for (auto& p : shapeA) totalBBox.expand(p);
    for (auto& p : shapeB) totalBBox.expand(p);
    FloatType globalScale = max(1.0, max(totalBBox.maxX - totalBBox.minX, totalBBox.maxY - totalBBox.minY));
    TOLERANCE = max(1e-10, globalScale * 1e-11);
    BOUNDARY_TOL = max(1e-9, globalScale * 1e-10);
    ZERO_THRESH = max(1e-12, globalScale * 1e-12);
    NEAR_TIE_TOL = max(1e-9, globalScale * 1e-10);
    INTERIOR_EPS = max(1e-8, globalScale * 1e-9); // 更小

    if (polysA.size() == 1 && polysB.size() == 1) {
        shapeA = regularizePolygon(polysA[0]);
        shapeB = regularizePolygon(polysB[0]);
        vertCntA = shapeA.size(); vertCntB = shapeB.size();
        referenceB = shapeB[0];
        vector<Point2D> Bprime(vertCntB);
        for (int i=0; i<vertCntB; ++i) Bprime[i] = referenceB - shapeB[i];
        Bprime = regularizePolygon(Bprime);
        isShapeAConvex = testConvexity(shapeA);
        isShapeBPrimeConvex = testConvexity(Bprime);
        areBothConvex = isShapeAConvex && isShapeBPrimeConvex;
        if (areBothConvex) {
            singleNFPolygon = minkowskiSumOfConvex(shapeA, Bprime);
            const int n = singleNFPolygon.size();
            if (n < 3) return;
            convexEdgeAx.resize(n); convexEdgeAy.resize(n); convexEdgeDx.resize(n); convexEdgeDy.resize(n);
            convexEdgeInvLenSq.resize(n); convexEdgeNx.resize(n); convexEdgeNy.resize(n); convexEdgeC.resize(n);
            for (int i=0; i<n; ++i) {
                const Point2D& a = singleNFPolygon[i];
                const Point2D& b = singleNFPolygon[(i+1)%n];
                convexNFPBBox.expand(a);
                FloatType dx = b.px - a.px, dy = b.py - a.py;
                convexEdgeAx[i]=a.px; convexEdgeAy[i]=a.py; convexEdgeDx[i]=dx; convexEdgeDy[i]=dy;
                FloatType l2 = dx*dx+dy*dy;
                convexEdgeInvLenSq[i] = (l2>TOLERANCE*TOLERANCE) ? 1.0/l2 : 0.0;
                convexEdgeNx[i] = -dy; convexEdgeNy[i] = dx;
                convexEdgeC[i] = dy*a.px - dx*a.py;
            }
            return;
        }
    }

    FloatType totalAreaA = fabs(computePolygonArea(shapeA));
    FloatType totalAreaB = fabs(computePolygonArea(shapeB));
    FloatType minAreaA = max(TOLERANCE, totalAreaA * 0.001);
    FloatType minAreaB = max(TOLERANCE, totalAreaB * 0.001);

    vector<vector<Point2D>> allPartsA, allPartsB;
    allPartsA.reserve(polysA.size() * 4);
    allPartsB.reserve(polysB.size() * 4);
    for (auto& p : polysA) {
        auto parts = decomposeIntoConvexParts(p);
        for (auto& part : parts) {
            auto cleaned = cleanPolygon(part);
            if (cleaned.size() >= 3 && fabs(computePolygonArea(cleaned)) > minAreaA)
                allPartsA.push_back(move(cleaned));
        }
    }
    for (auto& p : polysB) {
        vector<Point2D> Bprime(p.size());
        for (size_t i=0; i<p.size(); ++i) Bprime[i] = referenceB - p[i];
        Bprime = regularizePolygon(Bprime);
        auto parts = decomposeIntoConvexParts(Bprime);
        for (auto& part : parts) {
            auto cleaned = cleanPolygon(part);
            if (cleaned.size() >= 3 && fabs(computePolygonArea(cleaned)) > minAreaB)
                allPartsB.push_back(move(cleaned));
        }
    }

    size_t totalPairs = allPartsA.size() * allPartsB.size();
    vector<vector<Point2D>> temp(totalPairs);
    // 单线程顺序执行 Minkowski 和
    for (size_t idx = 0; idx < totalPairs; ++idx) {
        size_t i = idx / allPartsB.size();
        size_t j = idx % allPartsB.size();
        auto ms = minkowskiSumOfConvex(allPartsA[i], allPartsB[j]);
        if (ms.size() >= 3 && fabs(computePolygonArea(ms)) > BOUNDARY_TOL) {
            temp[idx] = move(ms);
        }
    }
    nfpComponents.clear();
    nfpComponents.reserve(temp.size());
    for (auto& ms : temp) if (!ms.empty()) nfpComponents.push_back(move(ms));

    componentBBoxes.resize(nfpComponents.size());
    globalBBox = BoundingBox();
    for (size_t i=0; i<nfpComponents.size(); ++i) {
        for (auto& v : nfpComponents[i]) {
            componentBBoxes[i].expand(v);
            globalBBox.expand(v);
        }
    }
    if (!nfpComponents.empty()) {
        int polyBuckets = max(400, min(2000, (int)sqrt(nfpComponents.size()) * 20));
        polyGrid.construct(componentBBoxes, globalBBox, polyBuckets);
        long long occSum = 0;
        for (const auto& c : polyGrid.buckets) {
            occSum += c.size();
            if ((int)c.size() > polyMaxOccupancy) polyMaxOccupancy = (int)c.size();
        }
        int cellCnt = max(1, polyGrid.cols * polyGrid.rows);
        polyAvgOccupancy = (FloatType)occSum / (FloatType)cellCnt;
        useFastInside = (polyAvgOccupancy <= 25.0 && polyMaxOccupancy <= 150);
    }
    polyVisitStamp.assign(nfpComponents.size(), 0);
    harvestBordersFromNFPs();
    if ((int)borderEdges.size() >= 900) unifyCollinearBorders();
    // 删除过短线段
    FloatType minSegLen = max(1e-8, globalScale * 1e-8);
    vector<BorderSegment> filteredSegs;
    for (auto& s : borderEdges) {
        if ((s.end - s.start).length() >= minSegLen)
            filteredSegs.push_back(s);
    }
    borderEdges.swap(filteredSegs);
    edgeVisitStamp.assign(borderEdges.size(), 0);
    edgeBVHRoot = -1;
    if (!borderEdges.empty()) {
        vector<BoundingBox> bboxes(borderEdges.size());
        for (size_t i=0; i<borderEdges.size(); ++i) bboxes[i] = borderEdges[i].bbox;
        int edgeBuckets = max(300, min(1500, (int)sqrt(borderEdges.size()) * 15));
        edgeGrid.construct(bboxes, edgeBBox, edgeBuckets);
        long long occSum = 0;
        for (const auto& c : edgeGrid.buckets) {
            occSum += c.size();
            if ((int)c.size() > edgeMaxOccupancy) edgeMaxOccupancy = (int)c.size();
        }
        int cellCnt = max(1, edgeGrid.cols * edgeGrid.rows);
        edgeAvgOccupancy = (FloatType)occSum / (FloatType)cellCnt;
        useAccurateClosest = ((int)borderEdges.size() >= 2500 && edgeAvgOccupancy <= 50.0);
        useTreeClosest = ((int)borderEdges.size() >= 800);
        useTopoInside = assembleTopoLoops() && setupSlabAcceleration();
        if (useTreeClosest) constructEdgeBVH();
    }
}

// ==================== 凸多边形查询 ====================
Point2D handleConvexQuery(const Point2D& q) {
    if (convexEdgeAx.empty()) return {0,0};
    if (!convexNFPBBox.encloses(q)) return {0,0};
    bool inside = true;
    bool onBoundary = false;
    for (size_t i = 0; i < convexEdgeAx.size(); ++i) {
        FloatType dist = convexEdgeNx[i]*q.px + convexEdgeNy[i]*q.py + convexEdgeC[i];
        if (fabs(dist) <= BOUNDARY_TOL) { onBoundary = true; continue; }
        if (dist < -BOUNDARY_TOL) { inside = false; break; }
    }
    if (onBoundary || inside) return {0,0};
    FloatType bestDistSq = LARGE_VAL;
    Point2D bestPt = q;
    FloatType qx = q.px, qy = q.py;
    int n = (int)convexEdgeAx.size();
    for (int i = 0; i < n; ++i) {
        FloatType t = ((qx - convexEdgeAx[i])*convexEdgeDx[i] + (qy - convexEdgeAy[i])*convexEdgeDy[i]) * convexEdgeInvLenSq[i];
        if (t < 0) t = 0;
        else if (t > 1) t = 1;
        FloatType cx = convexEdgeAx[i] + convexEdgeDx[i]*t;
        FloatType cy = convexEdgeAy[i] + convexEdgeDy[i]*t;
        FloatType d2 = (cx - qx)*(cx - qx) + (cy - qy)*(cy - qy);
        if (d2 < bestDistSq) {
            bestDistSq = d2;
            bestPt = Point2D(cx, cy);
        }
    }
    if (bestDistSq <= ZERO_THRESH * ZERO_THRESH) return {0,0};
    return bestPt - q;
}

Point2D handleConcaveQuery(const Point2D& q) {
    if (!globalBBox.encloses(q)) return {0,0};
    if (useTopoInside) {
        if (!(useFastInside && insideUnionQuickCell(q)) && !insideByTopoLoops(q)) return {0,0};
    } else {
        if (!insideUnionQuick(q)) return {0,0};
    }
    if (isOnAnyBorder(q)) return {0,0};
    FloatType bestDistSq = LARGE_VAL;
    Point2D bestPt = q;
    bool ok = false;
    if (useTreeClosest) {
        ok = findClosestViaBVH(q, bestPt, bestDistSq);
        if (!ok) ok = findClosestLinearCulled(q, bestPt, bestDistSq);
    } else if (useAccurateClosest) {
        ok = findClosestExactScan(q, bestPt, bestDistSq);
        if (!ok) ok = findClosestLinearCulled(q, bestPt, bestDistSq);
    } else {
        ok = findClosestLinearCulled(q, bestPt, bestDistSq);
    }
    if (!ok) return {0,0};
    if (bestDistSq <= ZERO_THRESH * ZERO_THRESH) return {0,0};
    return bestPt - q;
}

Point2D processQuery(const Point2D& v) {
    Point2D q = v + referenceB;
    return areBothConvex ? handleConvexQuery(q) : handleConcaveQuery(q);
}

static inline void writeIntToBuffer(vector<char>& buf, int val) {
    if (val==0) { buf.push_back('0'); return; }
    if (val<0) { buf.push_back('-'); val=-val; }
    char tmp[16]; int pos=0;
    while (val) { tmp[pos++] = (char)('0'+(val%10)); val/=10; }
    while (pos--) buf.push_back(tmp[pos]);
}
static inline void writeFixed5ToBuffer(vector<char>& buf, double v) {
    long long scaled = (v>=0) ? (long long)(v*100000.0+0.5) : -(long long)(-v*100000.0+0.5);
    if (scaled==0) {
        buf.push_back('0'); buf.push_back('.');
        for (int i=0;i<5;++i) buf.push_back('0');
        return;
    }
    if (scaled<0) { buf.push_back('-'); scaled=-scaled; }
    long long intPart = scaled/100000;
    int fracPart = (int)(scaled%100000);
    char tmp[24]; int pos=0;
    if (intPart==0) tmp[pos++]='0';
    else while(intPart) { tmp[pos++]=(char)('0'+(intPart%10)); intPart/=10; }
    while(pos--) buf.push_back(tmp[pos]);
    buf.push_back('.');
    buf.push_back((char)('0'+(fracPart/10000)%10));
    buf.push_back((char)('0'+(fracPart/1000)%10));
    buf.push_back((char)('0'+(fracPart/100)%10));
    buf.push_back((char)('0'+(fracPart/10)%10));
    buf.push_back((char)('0'+fracPart%10));
}

int main() {
    scanf("%d %d", &vertCntA, &vertCntB);
    shapeA.resize(vertCntA);
    for (int i=0;i<vertCntA;++i) { double x,y; scanf("%lf%lf",&x,&y); shapeA[i]=Point2D(x,y); }
    shapeB.resize(vertCntB);
    for (int i=0;i<vertCntB;++i) { double x,y; scanf("%lf%lf",&x,&y); shapeB[i]=Point2D(x,y); }
    char dummy[16];
    scanf("%s", dummy);
    doPreprocessing();
    printf("OK\n"); fflush(stdout);
    scanf("%d", &queryCnt);
    
    // 批量读取所有查询点并排序（莫顿序）
    vector<pair<Point2D, int>> queries(queryCnt);
    for (int i=0; i<queryCnt; ++i) {
        double x,y; scanf("%lf%lf",&x,&y);
        queries[i] = {Point2D(x,y), i};
    }
    // 按 (x+y) 排序，近似空间填充曲线
    sort(queries.begin(), queries.end(),
         [](const pair<Point2D,int>& a, const pair<Point2D,int>& b) {
             FloatType s1 = a.first.px + a.first.py;
             FloatType s2 = b.first.px + b.first.py;
             return s1 < s2;
         });
    
    vector<Point2D> results(queryCnt);
    for (auto& qp : queries) {
        results[qp.second] = processQuery(qp.first);
    }
    
    vector<char> output;
    output.reserve((size_t)queryCnt*30+64);
    writeIntToBuffer(output, queryCnt); output.push_back('\n');
    for (int i=0; i<queryCnt; ++i) {
        const Point2D& res = results[i];
        double outX = fabs(res.px)<ZERO_THRESH ? 0.0 : (double)res.px;
        double outY = fabs(res.py)<ZERO_THRESH ? 0.0 : (double)res.py;
        writeFixed5ToBuffer(output, outX); output.push_back(' ');
        writeFixed5ToBuffer(output, outY); output.push_back('\n');
    }
    scanf("%s", dummy);
    output.push_back('O'); output.push_back('K'); output.push_back('\n');
    fwrite(output.data(), 1, output.size(), stdout); fflush(stdout);
    return 0;
}