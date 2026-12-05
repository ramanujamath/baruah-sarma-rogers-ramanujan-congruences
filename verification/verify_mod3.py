# Article: Six congruences for a Rogers--Ramanujan quotient and its reciprocal
# Submitted to: Bulletin of the Belgian Mathematical Society - Simon Stevin
# Complete listing included in the manuscript's computational appendix.

"""Exact Sturm certificate; Python 3 + NumPy. No floating-point arithmetic."""
import numpy as np
import json, math
B=77760
N=(54*B-270)//24

def chi5(n):return {1:1,2:-1,3:-1,4:1}.get(n%5,0)
def sparse(step=1,twist=False):
    terms=[]
    limit=math.isqrt(2*N//(3*step))+3
    for j in range(-limit,limit+1):
        k=step*j*(3*j-1)//2
        if k<=N:
            c=(-1 if j%2 else 1)*(chi5(6*j-1) if twist else 1)
            if c:terms.append((k,c))
    return terms

def times(a,terms):
    out=np.zeros(N+1,dtype=np.int64)
    for k,c in terms:out[k:]+=c*a[:N+1-k]
    # Each input coefficient is 0,1,2 and each sparse coefficient is +/-1.
    assert np.max(np.abs(out))<=2*len(terms)
    return out%3

def product(steps,twist=False):
    a=np.zeros(N+1,dtype=np.int64);a[0]=1
    for step in steps:a=times(a,sparse(step))
    if twist:a=times(a,sparse(twist=True))
    return a

def add(out,a,shift,c):
    out[shift:]=(out[shift:]+c*a[:N+1-shift])%3

# f_5^48 = f_15 f_45^2 f_135 (mod 3).
base=[15,45,45,135]
S=2*product([135,135])%3
add(S,product(base+[3,75]),2,1)
add(S,product(base+[1,1,25,75]),3,2)
add(S,product(base+[1,25,25,75]),4,2)
T=np.zeros(N+1,dtype=np.int64)
add(T,product(base+[3,25,25],True),1,2)
add(T,product(base+[1,1,75],True),2,2)

# q^270 times S(q^24), T(q^24); U_54 then retain k=1 mod 3.
# S and T here include the common multiplier f_5^54.
for name,a in [('sum',S),('difference',T)]:
    failures=[];checked=0
    for k in range(B+1):
        if k%3!=1:continue
        h=54*k-270
        if h<0 or h%24:continue
        j=h//24;checked+=1
        if a[j]:failures.append((k,j,int(a[j])))
    print(json.dumps({'form':name,'sturm_bound':B,'q_degree':N,
      'nonautomatic_coefficients_checked':checked,'failures':failures}))
    assert not failures
print('PASS: both residue projections vanish modulo 3 through the Sturm bound.')
# Independent audit of eta-product modularity conditions at the chosen level.
level=14400
eta_terms=[{120:54},{120:48,24:3,600:3},
 {120:48,24:2,600:4},{120:48,24:1,600:5},
 {120:48},{24:2,600:2},{600:4}]
for r in eta_terms:
    assert all(level%d==0 for d in r)
    assert sum(d*e for d,e in r.items())%24==0
    assert sum((level//d)*e for d,e in r.items())%24==0
    assert all(e>=0 for e in r.values())
assert 27*(14400*3//2*4//3*6//5)//12==B
# Independent exact logarithmic-derivative expansion of the original quotient.
M=400
b=[0]*(M+1)
for d in range(1,M+1):
    e=5*chi5(d)-(chi5(d//5) if d%5==0 else 0)
    for j in range(d,M+1,d):b[j]-=d*e
original=[]
for sign in (1,-1):
    a=[1]
    for n in range(1,M+1):
        v=sum(sign*b[k]*a[n-k] for k in range(1,n+1))
        assert v%n==0
        a.append(v//n)
    original.append(a)
mult=product([135,135])[:M+1]
for arr,sgn in [(S,1),(T,-1)]:
    direct=[(original[0][n]+sgn*original[1][n])%3 for n in range(M+1)]
    assert all(int(arr[n])==sum(int(mult[k])*direct[n-k] for k in range(n+1))%3 for n in range(M+1))
print('PASS: eta conditions, Sturm arithmetic, and independent original-product audit.')
