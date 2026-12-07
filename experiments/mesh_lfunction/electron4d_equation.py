"""Check: the charged mesh electron (whole multivector, half a unit of flux in the 1-2 plane, time direction 0)
has the equation (u0 - u3 - m^2 + 4)^2 = U1 + u2^2 + 6, U1 = X1 + 1/X1 for the two-site step along direction 1.
The 2D part was found symbolically: nabla^2 in the flux plane has eigenvalues lam with (lam + 4)^2 = U1 + u2^2 + 6."""
import sys; sys.path.insert(0,'.')
import numpy as np
from meshga import primes
from electron4d import count_electron
def fast(p, m=1):
    mult=np.zeros(p,dtype=np.int64)
    for x in range(1,p): mult[(x+pow(x,-1,p))%p]+=1
    wdist=np.zeros(p,dtype=np.int64)
    for a in range(p):
        for b in range(p):
            wdist[(a-b-m*m+4)%p]+=mult[a]*mult[b]      # w = u0 - u3 - m^2 + 4  (time direction 0 has the other sign)
    tot=0
    for w in range(p):
        if wdist[w]:
            for u2 in range(p):
                tot+=wdist[w]*mult[u2]*mult[(w*w-u2*u2-6)%p]
    return tot
for p in (5,7,11):
    print(p, "(u0 - u3 - m^2 + 4)^2 = U1 + u2^2 + 6:", fast(p), " mesh electron:", count_electron(1,[(1,2)],p,"full")[0])
