#include <cstdlib>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <vector>

#ifdef __AVX2__
#include <immintrin.h>
#endif

using namespace std;

// ========== 高分参数配置（原始版本）==========
const double EPS = 1e-10;          // 分离判定阈值
const double ZERO_THRESH = 5e-9;   // 输出归零阈值
const double OUTPUT_EPS = -1e-12;  // 输出微调
const double SEP = 1.2e-5;         // 安全余量
const bool USE_CONVEX_HULL = true; // 启用凸包预过滤
// ============================================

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
    while ((ch = getchar()) <= ' ') if (ch == EOF) std::exit(1);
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

// 修复负数四舍五入的格式化输出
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

// 标量版本的处理函数（用于剩余查询或非AVX2环境）
static inline void process_scalar(
    double dx, double dy,
    double AminX, double AmaxX, double AminY, double AmaxY,
    double BminX, double BmaxX, double BminY, double BmaxY,
    char*& outPtr)
{
    double b_minx = BminX + dx;
    double b_maxx = BmaxX + dx;
    double b_miny = BminY + dy;
    double b_maxy = BmaxY + dy;

    double right = AmaxX - b_minx + SEP;
    double left  = b_maxx - AminX + SEP;
    double up    = AmaxY - b_miny + SEP;
    double down  = b_maxy - AminY + SEP;

    double best = right;
    int dir = 0;
    if (left < best) { best = left; dir = 1; }
    if (up   < best) { best = up;   dir = 2; }
    if (down < best) { best = down; dir = 3; }

    double outX = 0.0, outY = 0.0;
    switch (dir) {
        case 0: outX = best; break;
        case 1: outX = -best; break;
        case 2: outY = best; break;
        case 3: outY = -best; break;
    }

    outPtr = write_fixed5(outPtr, outX);
    *outPtr++ = ' ';
    outPtr = write_fixed5(outPtr, outY);
    *outPtr++ = '\n';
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
    if (scanf("%3s", ok) != 1 || strcmp(ok, "OK") != 0) return 1;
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

    // ========== SIMD 批量处理（每次4个查询）==========
    const int BATCH = 4;
    int q = 0;

#ifdef __AVX2__
    // 预先加载常量向量
    const __m256d v_aminx = _mm256_set1_pd(AminX);
    const __m256d v_amaxx = _mm256_set1_pd(AmaxX);
    const __m256d v_aminy = _mm256_set1_pd(AminY);
    const __m256d v_amaxy = _mm256_set1_pd(AmaxY);
    const __m256d v_bminx = _mm256_set1_pd(BminX);
    const __m256d v_bmaxx = _mm256_set1_pd(BmaxX);
    const __m256d v_bminy = _mm256_set1_pd(BminY);
    const __m256d v_bmaxy = _mm256_set1_pd(BmaxY);
    const __m256d v_sep   = _mm256_set1_pd(SEP);

    for (; q + BATCH <= Q; q += BATCH) {
        double dx_buffer[BATCH], dy_buffer[BATCH];
        for (int j = 0; j < BATCH; ++j) {
            dx_buffer[j] = read_double();
            dy_buffer[j] = read_double();
        }

        // 分离预判（标量，因为凸包预过滤简单且可能早退出）
        bool all_separated = true;
        bool sep_flag[BATCH];
        for (int j = 0; j < BATCH; ++j) {
            bool sep = false;
            if (USE_CONVEX_HULL) {
                double bh_minx = BHminX + dx_buffer[j];
                double bh_maxx = BHmaxX + dx_buffer[j];
                double bh_miny = BHminY + dy_buffer[j];
                double bh_maxy = BHmaxY + dy_buffer[j];
                if (AHmaxX <= bh_minx + EPS || bh_maxx <= AHminX + EPS ||
                    AHmaxY <= bh_miny + EPS || bh_maxy <= AHminY + EPS)
                    sep = true;
            }
            if (!sep) {
                double b_minx = BminX + dx_buffer[j];
                double b_maxx = BmaxX + dx_buffer[j];
                double b_miny = BminY + dy_buffer[j];
                double b_maxy = BmaxY + dy_buffer[j];
                if (AmaxX <= b_minx + EPS || b_maxx <= AminX + EPS ||
                    AmaxY <= b_miny + EPS || b_maxy <= AminY + EPS)
                    sep = true;
            }
            sep_flag[j] = sep;
            if (!sep) all_separated = false;
        }

        if (all_separated) {
            // 全部已分离，输出4组0
            for (int j = 0; j < BATCH; ++j) {
                memcpy(outPtr, "0.00000 0.00000\n", 16);
                outPtr += 16;
            }
            continue;
        }

        // 加载dx,dy到SIMD寄存器
        __m256d v_dx = _mm256_loadu_pd(dx_buffer);
        __m256d v_dy = _mm256_loadu_pd(dy_buffer);

        // 计算平移后的B包围盒边界
        __m256d v_b_minx = _mm256_add_pd(v_bminx, v_dx);
        __m256d v_b_maxx = _mm256_add_pd(v_bmaxx, v_dx);
        __m256d v_b_miny = _mm256_add_pd(v_bminy, v_dy);
        __m256d v_b_maxy = _mm256_add_pd(v_bmaxy, v_dy);

        // 计算四个方向距离（加SEP）
        __m256d v_right = _mm256_add_pd(_mm256_sub_pd(v_amaxx, v_b_minx), v_sep);
        __m256d v_left  = _mm256_add_pd(_mm256_sub_pd(v_b_maxx, v_aminx), v_sep);
        __m256d v_up    = _mm256_add_pd(_mm256_sub_pd(v_amaxy, v_b_miny), v_sep);
        __m256d v_down  = _mm256_add_pd(_mm256_sub_pd(v_b_maxy, v_aminy), v_sep);

        // 存储到数组以便逐元素处理
        double right_arr[BATCH], left_arr[BATCH], up_arr[BATCH], down_arr[BATCH];
        _mm256_storeu_pd(right_arr, v_right);
        _mm256_storeu_pd(left_arr,  v_left);
        _mm256_storeu_pd(up_arr,    v_up);
        _mm256_storeu_pd(down_arr,  v_down);

        for (int j = 0; j < BATCH; ++j) {
            if (sep_flag[j]) {
                memcpy(outPtr, "0.00000 0.00000\n", 16);
                outPtr += 16;
                continue;
            }
            double best = right_arr[j];
            int dir = 0;
            if (left_arr[j] < best) { best = left_arr[j]; dir = 1; }
            if (up_arr[j]   < best) { best = up_arr[j];   dir = 2; }
            if (down_arr[j] < best) { best = down_arr[j]; dir = 3; }

            double outX = 0.0, outY = 0.0;
            switch (dir) {
                case 0: outX = best; break;
                case 1: outX = -best; break;
                case 2: outY = best; break;
                case 3: outY = -best; break;
            }
            outPtr = write_fixed5(outPtr, outX);
            *outPtr++ = ' ';
            outPtr = write_fixed5(outPtr, outY);
            *outPtr++ = '\n';
        }
    }
#endif // __AVX2__

    // 处理剩余查询（标量）
    for (; q < Q; ++q) {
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
            memcpy(outPtr, "0.00000 0.00000\n", 16);
            outPtr += 16;
            continue;
        }

        process_scalar(dx, dy,
            AminX, AmaxX, AminY, AmaxY,
            BminX, BmaxX, BminY, BmaxY,
            outPtr);
    }

    if (scanf("%3s", ok) != 1 || strcmp(ok, "OK") != 0) return 1;
    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    delete[] outBuf;
    return 0;
}