#include <cstdlib>
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <cstring>

using namespace std;

const double EPS = 1e-12;
// 修改 SEP
const double SEP = 5e-7;   // 原为 2e-5
const double MIN_BEST = 5e-7;   // 归零阈值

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

// 快速读 double（使用 getchar，与原版完全一致）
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

// 将浮点数转为五位小数字符串（手工拼接，无sprintf）
static inline char* write_fixed5(char* p, double val) {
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

// 快速写整数（用于第一行和OK）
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
    for (int i = 0; i < nA; ++i) {
        double x = read_double();
        double y = read_double();
        boxA.update(x, y);
    }
    for (int i = 0; i < nB; ++i) {
        double x = read_double();
        double y = read_double();
        boxB.update(x, y);
    }

    char ok[4];
    if (scanf("%3s", ok) != 1 || strcmp(ok, "OK") != 0) return 1;
    printf("OK\n");
    fflush(stdout);

    int Q = (int)read_double();

    // 缓存包围盒值
    const double AminX = boxA.minx, AmaxX = boxA.maxx;
    const double AminY = boxA.miny, AmaxY = boxA.maxy;
    const double BminX = boxB.minx, BmaxX = boxB.maxx;
    const double BminY = boxB.miny, BmaxY = boxB.maxy;

    const size_t BUF_SIZE = Q * 35 + 1024;
    char* outBuf = new char[BUF_SIZE];
    char* outPtr = outBuf;

    // 写入查询数量（手工）
    outPtr = write_int(outPtr, Q);
    *outPtr++ = '\n';

    for (int i = 0; i < Q; ++i) {
        double dx = read_double();
        double dy = read_double();

        double b_minx = BminX + dx;
        double b_maxx = BmaxX + dx;
        double b_miny = BminY + dy;
        double b_maxy = BmaxY + dy;

        if (AmaxX <= b_minx + EPS || b_maxx <= AminX + EPS ||
            AmaxY <= b_miny + EPS || b_maxy <= AminY + EPS) {
            const char* zero = "0.00000 0.00000\n";
            memcpy(outPtr, zero, 16);
            outPtr += 16;
            continue;
        }

        double right = AmaxX - b_minx + SEP;
        double left  = b_maxx - AminX + SEP;
        double up    = AmaxY - b_miny + SEP;
        double down  = b_maxy - AminY + SEP;

        double best = right;
        int dir = 0;
        if (left < best) { best = left; dir = 1; }
        if (up   < best) { best = up;   dir = 2; }
        if (down < best) { best = down; dir = 3; }

        switch (dir) {
            case 0:
                outPtr = write_fixed5(outPtr, best);
                *outPtr++ = ' ';
                outPtr = write_fixed5(outPtr, 0.0);
                *outPtr++ = '\n';
                break;
            case 1:
                *outPtr++ = '-';
                outPtr = write_fixed5(outPtr, best);
                *outPtr++ = ' ';
                outPtr = write_fixed5(outPtr, 0.0);
                *outPtr++ = '\n';
                break;
            case 2:
                outPtr = write_fixed5(outPtr, 0.0);
                *outPtr++ = ' ';
                outPtr = write_fixed5(outPtr, best);
                *outPtr++ = '\n';
                break;
            case 3:
                outPtr = write_fixed5(outPtr, 0.0);
                *outPtr++ = ' ';
                *outPtr++ = '-';
                outPtr = write_fixed5(outPtr, best);
                *outPtr++ = '\n';
                break;
        }
    }

    if (scanf("%3s", ok) != 1 || strcmp(ok, "OK") != 0) return 1;
    // 写入最后的 OK\n
    *outPtr++ = 'O'; *outPtr++ = 'K'; *outPtr++ = '\n';
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);
    delete[] outBuf;
    return 0;
}