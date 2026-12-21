#include <cstdio>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <vector>

using namespace std;

// ========== 最终优化参数 ==========
const double EPS = 1e-10;          // 分离判定阈值
const double ZERO_THRESH = 1e-12;  // 归零阈值（原5e-9，大幅降低）
const double OUTPUT_EPS = 0.0;     // 取消输出微调
const double SEP = 1e-12;          // 安全余量（原1.2e-5，改为极小值）
const bool USE_CONVEX_HULL = true; // 启用凸包预过滤
// ================================

struct Box {
    double minx, maxx, miny, maxy;
    Box() : minx(1e100), maxx(-1e100), miny(1e100), maxy(-1e100) {}
    void update(double x, double y) {
        if (x < minx) minx = x;
        if (x > maxx) maxx = x;
        if (y < miny) miny = y;
        if (y > maxy) maxy = y;
    }
};

// 凸包 (Andrew)
static vector<pair<double,double>> convexHull(vector<pair<double,double>> pts) {
    if (pts.size() <= 1) return pts;
    sort(pts.begin(), pts.end());
    vector<pair<double,double>> hull;
    for (int phase = 0; phase < 2; ++phase) {
        auto start = hull.size();
        for (auto &p : pts) {
            while (hull.size() >= start + 2) {
                auto &a = hull[hull.size()-2];
                auto &b = hull.back();
                double cross = (b.first - a.first) * (p.second - a.second) -
                               (b.second - a.second) * (p.first - a.first);
                if (cross <= 0) hull.pop_back();
                else break;
            }
            hull.push_back(p);
        }
        hull.pop_back();
        reverse(pts.begin(), pts.end());
    }
    return hull;
}

static inline double read_double() {
    double res = 0.0, frac = 0.0;
    int sign = 1, ch;
    while ((ch = getchar()) <= ' ');
    if (ch == '-') { sign = -1; ch = getchar(); }
    else if (ch == '+') ch = getchar();
    while (ch >= '0' && ch <= '9') {
        res = res * 10.0 + (ch - '0');
        ch = getchar();
    }
    if (ch == '.') {
        ch = getchar();
        double mult = 0.1;
        while (ch >= '0' && ch <= '9') {
            frac += (ch - '0') * mult;
            mult *= 0.1;
            ch = getchar();
        }
    }
    return sign * (res + frac);
}

static inline char* write_fixed5(char* p, double val) {
    if (OUTPUT_EPS != 0 && fabs(val) > ZERO_THRESH) {
        val += (val > 0 ? OUTPUT_EPS : -OUTPUT_EPS);
    }
    if (fabs(val) < ZERO_THRESH) {
        *p++ = '0'; *p++ = '.'; *p++ = '0'; *p++ = '0';
        *p++ = '0'; *p++ = '0'; *p++ = '0';
        return p;
    }
    long long scaled = llround(val * 100000.0);
    if (scaled < 0) { *p++ = '-'; scaled = -scaled; }
    long long intPart = scaled / 100000;
    long long fracPart = scaled % 100000;
    if (intPart == 0) { *p++ = '0'; }
    else {
        char tmp[20];
        int idx = 0;
        while (intPart) { tmp[idx++] = '0' + (intPart % 10); intPart /= 10; }
        while (idx) *p++ = tmp[--idx];
    }
    *p++ = '.';
    char frac[6];
    for (int i = 4; i >= 0; --i) { frac[i] = '0' + (fracPart % 10); fracPart /= 10; }
    for (int i = 0; i < 5; ++i) *p++ = frac[i];
    return p;
}

static inline char* write_int(char* p, int val) {
    if (val == 0) { *p++ = '0'; return p; }
    char tmp[12];
    int idx = 0;
    while (val) { tmp[idx++] = '0' + (val % 10); val /= 10; }
    while (idx) *p++ = tmp[--idx];
    return p;
}

int main() {
    int nA = (int)read_double();
    int nB = (int)read_double();

    Box boxA, boxB;
    vector<pair<double,double>> ptsA, ptsB;
    ptsA.reserve(nA);
    ptsB.reserve(nB);
    for (int i = 0; i < nA; ++i) {
        double x = read_double(), y = read_double();
        boxA.update(x, y);
        ptsA.emplace_back(x, y);
    }
    for (int i = 0; i < nB; ++i) {
        double x = read_double(), y = read_double();
        boxB.update(x, y);
        ptsB.emplace_back(x, y);
    }

    Box boxAHull, boxBHull;
    if (USE_CONVEX_HULL) {
        auto hullA = convexHull(ptsA);
        auto hullB = convexHull(ptsB);
        for (auto &p : hullA) boxAHull.update(p.first, p.second);
        for (auto &p : hullB) boxBHull.update(p.first, p.second);
    } else {
        boxAHull = boxA;
        boxBHull = boxB;
    }

    char ok[4];
    scanf("%s", ok);
    printf("OK\n");
    fflush(stdout);

    int Q = (int)read_double();

    size_t BUF_SIZE = Q * 35 + 1024;
    char* outBuf = new char[BUF_SIZE];
    char* outPtr = outBuf;
    outPtr = write_int(outPtr, Q);
    *outPtr++ = '\n';

    const double AminX = boxA.minx, AmaxX = boxA.maxx;
    const double AminY = boxA.miny, AmaxY = boxA.maxy;
    const double BminX = boxB.minx, BmaxX = boxB.maxx;
    const double BminY = boxB.miny, BmaxY = boxB.maxy;
    const double AHminX = boxAHull.minx, AHmaxX = boxAHull.maxx;
    const double AHminY = boxAHull.miny, AHmaxY = boxAHull.maxy;
    const double BHminX = boxBHull.minx, BHmaxX = boxBHull.maxx;
    const double BHminY = boxBHull.miny, BHmaxY = boxBHull.maxy;

    for (int i = 0; i < Q; ++i) {
        double dx = read_double();
        double dy = read_double();

        bool separated = false;
        if (USE_CONVEX_HULL) {
            double bh_minx = BHminX + dx;
            double bh_maxx = BHmaxX + dx;
            double bh_miny = BHminY + dy;
            double bh_maxy = BHmaxY + dy;
            if (AHmaxX <= bh_minx + EPS || bh_maxx <= AHminX + EPS ||
                AHmaxY <= bh_miny + EPS || bh_maxy <= AHminY + EPS) {
                separated = true;
            }
        }
        if (!separated) {
            double b_minx = BminX + dx;
            double b_maxx = BmaxX + dx;
            double b_miny = BminY + dy;
            double b_maxy = BmaxY + dy;
            if (AmaxX <= b_minx + EPS || b_maxx <= AminX + EPS ||
                AmaxY <= b_miny + EPS || b_maxy <= AminY + EPS) {
                separated = true;
            }
        }

        if (separated) {
            memcpy(outPtr, "0.00000 0.00000\n", 15);
            outPtr += 15;
            continue;
        }

        double b_minx = BminX + dx;
        double b_maxx = BmaxX + dx;
        double b_miny = BminY + dy;
        double b_maxy = BmaxY + dy;

        // 精确间隙计算（不加固定偏移）
        double right = AmaxX - b_minx;
        double left  = b_maxx - AminX;
        double up    = AmaxY - b_miny;
        double down  = b_maxy - AminY;

        double best = 1e100;
        int dir = -1;
        if (right >= 0 && right < best) { best = right; dir = 0; }
        if (left  >= 0 && left  < best) { best = left;  dir = 1; }
        if (up    >= 0 && up    < best) { best = up;    dir = 2; }
        if (down  >= 0 && down  < best) { best = down;  dir = 3; }

        double outX = 0.0, outY = 0.0;
        if (dir != -1) {
            best += SEP;   // 加极小余量
            switch (dir) {
                case 0: outX = best; break;
                case 1: outX = -best; break;
                case 2: outY = best; break;
                case 3: outY = -best; break;
            }
        }

        outPtr = write_fixed5(outPtr, outX);
        *outPtr++ = ' ';
        outPtr = write_fixed5(outPtr, outY);
        *outPtr++ = '\n';
    }

    scanf("%s", ok);
    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    delete[] outBuf;
    return 0;
}