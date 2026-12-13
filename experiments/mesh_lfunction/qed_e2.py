# QED on a periodic 4D mesh (L = 5), Wilson electron.  log Z = log Z_0 + e^2 C + O(e^4).
# Path-integral side: C from the usual second-order expansion (electron loop with one photon), exact on the mesh.
# Prime side: each prime path w keeps its factor, with photon angle e sqrt(M(w,w)); leading primes are the 12 plaquettes.
import numpy as np, itertools
L = 5; V = L**4
s1 = np.array([[0,1],[1,0]],complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.array([[1,0],[0,-1]],complex)
Z2 = np.zeros((2,2)); I2 = np.eye(2); I4 = np.eye(4)
g = [np.block([[Z2,-1j*s],[1j*s,Z2]]) for s in (s1,s2,s3)] + [np.block([[Z2,I2],[I2,Z2]])]
ks = 2*np.pi*np.arange(L)/L
K = np.array(list(itertools.product(ks, repeat=4)))                      # V x 4
R = np.array(list(itertools.product(range(L), repeat=4)))
ph = np.exp(1j * K @ R.T)                                                # V(k) x V(r)
lap = (2*(1-np.cos(K))).sum(1); Gk = np.where(lap > 1e-12, 1/np.where(lap > 1e-12, lap, 1), 0)
G = (Gk @ ph).real / V                                                   # G(r)
idx = {tuple(r): i for i, r in enumerate(R)}
def sh(r, d): return idx[tuple((np.array(r) + d) % L)]
E = np.eye(4, dtype=int)
M_plaq = 4*(G[0] - G[idx[(1,0,0,0)]])

def C(kap):
    Dk = np.array([I4 - kap*sum((I4-g[m])*np.exp(1j*k[m]) + (I4+g[m])*np.exp(-1j*k[m]) for m in range(4)) for k in K])
    Sk = np.linalg.inv(Dk)
    S = np.einsum('kab,kr->rab', Sk, ph) / V                             # S(r)
    tot = 0
    for m in range(4):
        Bf, Bb = -1j*kap*(I4-g[m]), 1j*kap*(I4+g[m])                     # d D / d A on the two blocks of link (0, mu)
        t2 = np.trace(S[sh(0*E[m], E[m])] @ (kap*(I4-g[m])) + S[sh(0*E[m], -E[m])] @ (kap*(I4+g[m])))
        tot += G[0] * t2
        mu = E[m]
        for ri, r in enumerate(R):                                       # second link (r, mu)
            l1 = [((0,)*4, tuple(mu), Bf), (tuple(mu), (0,)*4, Bb)]
            l2 = [(tuple(r), tuple((r+mu) % L), Bf), (tuple((r+mu) % L), tuple(r), Bb)]
            kk = 0
            for a, b, B in l1:
                for c, d, B2 in l2:
                    kk += np.trace(S[idx[tuple((np.array(d)-np.array(a)) % L)]] @ B @ S[idx[tuple((np.array(b)-np.array(c)) % L)]] @ B2)
            tot -= G[ri] * kk
    return (tot / 2).real

if __name__ == "__main__":
    print(f"M(plaquette, plaquette) on this mesh = {M_plaq:.6f}   (infinite mesh: exactly 1/2)")
    print(" kappa    path-integral side C    prime side -48 M kappa^4    ratio")
    for kap in (0.005, 0.01, 0.02, 0.04):
        c = C(kap); pr = -48*M_plaq*kap**4
        print(f" {kap:<6}  {c: .6e}          {pr: .6e}            {c/pr:.5f}")
