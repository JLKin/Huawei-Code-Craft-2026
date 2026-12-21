#include <cstdio>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <vector>

using namespace std;

const double EPS = 1e-12;
const double SEP_BASE = 2e-5;   // 基础安全余量
const double MIN_BEST = 1e-7;   // 归零阈值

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

// 凸包 (Andrew 算法)，返回逆时针顶点列表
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

// 快速读 double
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
    if (fabs(val) < MIN_BEST) {
        memcpy(p, "0.00000", 7);
        return p + 7;
    }
    long long scaled = (long long)(val * 100000.0 + 0.5);
    if (scaled < 0) {
        *p++ = '-';
        scaled = -scaled;
    }
    long long intPart = scaled / 100000;
    long long fracPart = scaled % 100000;
    if (intPart == 0) {
        *p++ = '0';
    } else {
        char tmp[20];
        int idx = 0;
        while (intPart) {
            tmp[idx++] = '0' + (intPart % 10);
            intPart /= 10;
        }
        while (idx) *p++ = tmp[--idx];
    }
    *p++ = '.';
    char frac[6];
    for (int i = 4; i >= 0; --i) {
        frac[i] = '0' + (fracPart % 10);
        fracPart /= 10;
    }
    for (int i = 0; i < 5; ++i) *p++ = frac[i];
    return p;
}

static inline char* write_int(char* p, int val) {
    if (val == 0) {
        *p++ = '0';
        return p;
    }
    char tmp[12];
    int idx = 0;
    while (val) {
        tmp[idx++] = '0' + (val % 10);
        val /= 10;
    }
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
        double x = read_double();
        double y = read_double();
        boxA.update(x, y);
        ptsA.emplace_back(x, y);
    }
    for (int i = 0; i < nB; ++i) {
        double x = read_double();
        double y = read_double();
        boxB.update(x, y);
        ptsB.emplace_back(x, y);
    }

    // 计算凸包及其包围盒
    auto hullA = convexHull(ptsA);
    auto hullB = convexHull(ptsB);
    Box boxAHull, boxBHull;
    for (auto &p : hullA) boxAHull.update(p.first, p.second);
    for (auto &p : hullB) boxBHull.update(p.first, p.second);

    char ok[4];
    scanf("%s", ok);
    printf("OK\n");
    fflush(stdout);

    int Q = (int)read_double();
    const double AminX = boxA.minx, AmaxX = boxA.maxx;
    const double AminY = boxA.miny, AmaxY = boxA.maxy;
    const double BminX = boxB.minx, BmaxX = boxB.maxx;
    const double BminY = boxB.miny, BmaxY = boxB.maxy;
    const double AHminX = boxAHull.minx, AHmaxX = boxAHull.maxx;
    const double AHminY = boxAHull.miny, AHmaxY = boxAHull.maxy;
    const double BHminX = boxBHull.minx, BHmaxX = boxBHull.maxx;
    const double BHminY = boxBHull.miny, BHmaxY = boxBHull.maxy;

    const size_t BUF_SIZE = Q * 35 + 1024;
    char* outBuf = new char[BUF_SIZE];
    char* outPtr = outBuf;
    outPtr = write_int(outPtr, Q);
    *outPtr++ = '\n';

    for (int i = 0; i < Q; ++i) {
        double dx = read_double();
        double dy = read_double();

        // 第一层：凸包包围盒快速分离
        double bh_minx = BHminX + dx;
        double bh_maxx = BHmaxX + dx;
        double bh_miny = BHminY + dy;
        double bh_maxy = BHmaxY + dy;
        if (AHmaxX <= bh_minx + EPS || bh_maxx <= AHminX + EPS ||
            AHmaxY <= bh_miny + EPS || bh_maxy <= AHminY + EPS) {
            memcpy(outPtr, "0.00000 0.00000\n", 15);
            outPtr += 15;
            continue;
        }

        // 第二层：原始包围盒
        double b_minx = BminX + dx;
        double b_maxx = BmaxX + dx;
        double b_miny = BminY + dy;
        double b_maxy = BmaxY + dy;
        if (AmaxX <= b_minx + EPS || b_maxx <= AminX + EPS ||
            AmaxY <= b_miny + EPS || b_maxy <= AminY + EPS) {
            memcpy(outPtr, "0.00000 0.00000\n", 15);
            outPtr += 15;
            continue;
        }

        // 原始重叠量（不加 SEP）
        double right_raw = AmaxX - b_minx;
        double left_raw  = b_maxx - AminX;
        double up_raw    = AmaxY - b_miny;
        double down_raw  = b_maxy - AminY;

        // 动态 SEP：重叠深度越大，SEP 可以越小
        double max_overlap = max({right_raw, left_raw, up_raw, down_raw});
        double sep = SEP_BASE * min(1.0, 1e-3 / (max_overlap + 1e-9));
        if (sep < 1e-8) sep = 1e-8;

        double right = right_raw + sep;
        double left  = left_raw  + sep;
        double up    = up_raw    + sep;
        double down  = down_raw  + sep;

        // 对角线候选（使用欧几里得距离）
        double diag_ru = sqrt(right_raw*right_raw + up_raw*up_raw);
        double diag_rd = sqrt(right_raw*right_raw + down_raw*down_raw);
        double diag_lu = sqrt(left_raw*left_raw + up_raw*up_raw);
        double diag_ld = sqrt(left_raw*left_raw + down_raw*down_raw);

        // 找最小距离
        double best = right;
        int dir = 0;
        if (left < best) { best = left; dir = 1; }
        if (up   < best) { best = up;   dir = 2; }
        if (down < best) { best = down; dir = 3; }
        if (diag_ru < best) { best = diag_ru; dir = 4; }
        if (diag_rd < best) { best = diag_rd; dir = 5; }
        if (diag_lu < best) { best = diag_lu; dir = 6; }
        if (diag_ld < best) { best = diag_ld; dir = 7; }

        if (best < MIN_BEST) {
            memcpy(outPtr, "0.00000 0.00000\n", 15);
            outPtr += 15;
            continue;
        }

        double outX = 0.0, outY = 0.0;
        switch (dir) {
            case 0: outX = right; break;
            case 1: outX = -left; break;
            case 2: outY = up; break;
            case 3: outY = -down; break;
            case 4: outX = right_raw + sep; outY = up_raw + sep; break;
            case 5: outX = right_raw + sep; outY = -(down_raw + sep); break;
            case 6: outX = -(left_raw + sep); outY = up_raw + sep; break;
            case 7: outX = -(left_raw + sep); outY = -(down_raw + sep); break;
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