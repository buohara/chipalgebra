"""Free field on all the cells of a square mesh (vertices, edges, faces).
coboundary  d0: vertex -> edge (difference of the two ends), d1: edge -> face (sum around the boundary)
boundary    = minus the transpose of the coboundary.   nabla = coboundary + boundary,  K = m + nabla.
Check: d1 d0 = 0;  K K^T = m^2 - nabla^2 = (M - neighbour sum) on every kind of cell, M = 4 + m^2;
       log det K = 2 * sum over waves of log(M - 2cos a - 2cos b)."""
import numpy as np
L, m = 6, 1.0
M = 4 + m * m
n = L * L
v = lambda x, y: (x % L) * L + (y % L)
d0 = np.zeros((2 * n, n)); d1 = np.zeros((n, 2 * n))
ex = lambda x, y: v(x, y)            # edge from (x,y) to (x+1,y)
ey = lambda x, y: n + v(x, y)        # edge from (x,y) to (x,y+1)
for x in range(L):
    for y in range(L):
        d0[ex(x, y), v(x + 1, y)] += 1; d0[ex(x, y), v(x, y)] -= 1
        d0[ey(x, y), v(x, y + 1)] += 1; d0[ey(x, y), v(x, y)] -= 1
        f = v(x, y)                  # face with corner (x,y), boundary taken anticlockwise
        d1[f, ex(x, y)] += 1; d1[f, ey(x + 1, y)] += 1; d1[f, ex(x, y + 1)] -= 1; d1[f, ey(x, y)] -= 1
print("boundary of a boundary:", np.abs(d1 @ d0).max())
N = 4 * n
up = np.zeros((N, N)); up[n:3 * n, :n] = d0; up[3 * n:, n:3 * n] = d1
nabla = up - up.T
K = m * np.eye(N) + nabla
KK = K @ K.T
# compare with (M - neighbour sum) on vertices
A = np.zeros((n, n))
for x in range(L):
    for y in range(L):
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            A[v(x, y), v(x + dx, y + dy)] += 1
print("K K^T on vertices equals M - neighbour sum:", np.abs(KK[:n, :n] - (M * np.eye(n) - A)).max())
print("K K^T mixes cell kinds by at most:", max(np.abs(KK[:n, n:]).max(), np.abs(KK[n:3*n, 3*n:]).max()))
ks = 2 * np.pi * np.arange(L) / L
waves = sum(np.log(M - 2 * np.cos(a) - 2 * np.cos(b)) for a in ks for b in ks)
print("log det K          :", np.linalg.slogdet(K)[1])
print("2 * sum over waves :", 2 * waves)
