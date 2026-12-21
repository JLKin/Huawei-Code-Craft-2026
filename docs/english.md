# 2026华为软件精英挑战赛 · Huawei Code Craft 2026

[中文](../README.md) · [Preliminary](../src/preliminary.cpp) · [Semifinal](../src/semifinal.cpp) · [21 snapshots](../archive)

Given two polygons and a batch of independent translations of B, find an additional displacement for each query. Both C++17 programs cache axis-aligned bounding boxes. They return zero when the boxes are disjoint or touching, otherwise they pick the shortest of four axis-aligned escape distances and add a small margin.

## Run from the repository root

```bash
g++ -O2 -std=c++17 src/preliminary.cpp -o preliminary
g++ -O2 -std=c++17 src/semifinal.cpp -o semifinal
./preliminary < examples/squares.in
python3 tests/check.py ./preliminary ./semifinal
```

The [input](../examples/squares.in) supplies vertex counts, both vertex lists, an OK marker, the number of queries, translation pairs and a final OK. For two unit squares offset by (0.75, 0), the preliminary program returns (0.25000, 0). The semifinal margin changes this to (0.25001, 0).

On AVX2-capable x86 machines, compile the semifinal source again with `-mavx2 -o semifinal-avx2` and append `./semifinal-avx2` to the test command. The script checks nine expected answers and compares scalar and vector output for 961 translations.

## What changed between two submissions?

[Run the triangle experiment](retrospective.md#复现命令) · [Read the full walkthrough in Chinese](retrospective.md)

For two complementary right triangles we tested 40,401 translations. The original preliminary V6 returned zero for all 19,701 overlapping positions. Negating one condition in the convex query resolved all of them on this grid. V7 separated every pair but moved B unnecessarily in 19,900 cases. The [test](../tests/triangles.py) checks strict geometric overlap using integer coordinates. These are local measurements on one shape pair, independent of contest scores.

## Limits and provenance

Each query takes constant time. Bounding boxes can overlap even when polygons are disjoint, so the displacement may be unnecessary or longer than the true minimum. Five-decimal rounding also limits precision. For a different approach, explore the [Minkowski sum and BVH implementation](../archive/preliminary/contest/06-671930.cpp).

This independent archive records personal contest submissions. Scores in filenames come from local records. The runnable copies fix missing newlines after zero vectors and check input markers and EOF. No official judge or datasets are included.
