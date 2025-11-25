import numpy as np
from numba import njit

@njit
def bresenham_line(x0, y0, x1, y1, counts):
    dx = abs(x1 - x0)
    dy = -abs(y1 - y0)
    sx = 1 if x0 < x1 else -1
    sy = 1 if y0 < y1 else -1
    err = dx + dy
    
    while True:
        if 0 <= x0 < counts.shape[0] and 0 <= y0 < counts.shape[1]:
            counts[x0, y0] += 1
        if x0 == x1 and y0 == y1:
            break
        e2 = 2 * err
        if e2 >= dy:
            err += dy
            x0 += sx
        if e2 <= dx:
            err += dx
            y0 += sy

@njit
def bres_curve_count(x, y, counts):
    x = np.asarray(x, dtype=np.int32)
    y = np.asarray(y, dtype=np.int32)
    counts = np.asarray(counts, dtype=np.int32)
    for i in range(len(x) - 1):
        bresenham_line(x[i], y[i], x[i+1], y[i+1], counts)

# 兼容性包装（可选）
def bres_curve_count_wrapper(x, y, counts):
    x = np.asarray(x, dtype=np.int32)
    y = np.asarray(y, dtype=np.int32)
    counts = np.asarray(counts, dtype=np.int32)
    bres_curve_count(x, y, counts)
