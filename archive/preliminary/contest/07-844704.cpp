#include <cstdio>
#include <cmath>
#include <algorithm>

using namespace std;

const double EPS = 1e-12;
const double SEP = 2e-5;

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

// 快速读入 double（支持负数和小数点）
static inline double read_double() {
    double res = 0.0, frac = 0.0;
    int sign = 1, ch;
    // 跳过空白
    while ((ch = getchar()) <= ' ') ;
    if (ch == '-') {
        sign = -1;
        ch = getchar();
    } else if (ch == '+') {
        ch = getchar();
    }
    // 整数部分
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

int main() {
    // 快速读入多边形顶点数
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

    // 读取第一阶段的 OK
    char ok[4];
    scanf("%s", ok);

    // 预处理完成，输出 OK
    printf("OK\n");
    fflush(stdout);

    // 读取查询数量
    int Q = (int)read_double();

    // 预分配输出缓冲区（每个结果最多 30 字节）
    const size_t BUF_SIZE = Q * 30 + 1024;
    char* outBuf = new char[BUF_SIZE];
    char* outPtr = outBuf;

    // 写入查询数量
    outPtr += sprintf(outPtr, "%d\n", Q);

    for (int i = 0; i < Q; ++i) {
        double dx = read_double();
        double dy = read_double();

        double b_minx = boxB.minx + dx;
        double b_maxx = boxB.maxx + dx;
        double b_miny = boxB.miny + dy;
        double b_maxy = boxB.maxy + dy;

        // 已分离检查
        if (boxA.maxx <= b_minx + EPS || b_maxx <= boxA.minx + EPS ||
            boxA.maxy <= b_miny + EPS || b_maxy <= boxA.miny + EPS) {
            outPtr += sprintf(outPtr, "0.00000 0.00000\n");
            continue;
        }

        // 计算四个方向推出距离
        double right = boxA.maxx - b_minx + SEP;
        double left  = b_maxx - boxA.minx + SEP;
        double up    = boxA.maxy - b_miny + SEP;
        double down  = b_maxy - boxA.miny + SEP;

        // 无分支求最小距离及其方向
        double best = right;
        int dir = 0;  // 0:right, 1:left, 2:up, 3:down
        if (left < best) { best = left; dir = 1; }
        if (up   < best) { best = up;   dir = 2; }
        if (down < best) { best = down; dir = 3; }

        // 根据方向输出
        switch (dir) {
            case 0: outPtr += sprintf(outPtr, "%.5f 0.00000\n", best); break;
            case 1: outPtr += sprintf(outPtr, "-%.5f 0.00000\n", best); break;
            case 2: outPtr += sprintf(outPtr, "0.00000 %.5f\n", best); break;
            case 3: outPtr += sprintf(outPtr, "0.00000 -%.5f\n", best); break;
        }
    }

    // 读取第二阶段的 OK
    scanf("%s", ok);

    // 追加最后的 OK
    outPtr += sprintf(outPtr, "OK\n");

    // 一次性输出所有结果
    fwrite(outBuf, 1, outPtr - outBuf, stdout);
    fflush(stdout);

    delete[] outBuf;
    return 0;
}