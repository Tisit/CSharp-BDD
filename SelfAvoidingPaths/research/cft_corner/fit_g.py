import re,sys
from decimal import Decimal as D, getcontext
getcontext().prec=400
src=open('Program.cs',encoding='utf-8').read()
a={int(k):int(v) for k,v in re.findall(r'\[(\d+)\] = BigInteger\.Parse\("(\d+)"\)',src)}
assert sorted(a)==list(range(1,28))
lnC={n-1:D(a[n]).ln() for n in a}   # L = n-1 bonds
def solve(M,y):
    n=len(y);M=[r[:]+[v] for r,v in zip(M,y)]
    for i in range(n):
        p=max(range(i,n),key=lambda r:abs(M[r][i]));M[i],M[p]=M[p],M[i]
        for r in range(n):
            if r!=i:
                f=M[r][i]/M[i][i]
                if f: M[r]=[x-f*z for x,z in zip(M[r],M[i])]
    return [M[i][n]/M[i][i] for i in range(n)]
def basis(L,K,withg,par):
    L=D(L);b=[L*L,L,D(1)]
    if withg:b.append(L.ln())
    b+= [L**(-k) for k in range(1,K+1)]
    if par:b.append(D((-1)**int(L)))
    return b
def fit(Lmax,K,withg=True,par=False):
    nb=3+int(withg)+K+int(par)
    Ls=list(range(Lmax-nb+1,Lmax+1))
    return solve([basis(l,K,withg,par) for l in Ls],[lnC[l] for l in Ls])
print("L  K  lambda        b          g        (exact interpolation of last terms)")
for par in (False,True):
  print("parity term" if par else "no parity term")
  for K in (0,1,2,3,4,5,6):
    for Lmax in (22,24,25,26):
        c=fit(Lmax,K,True,par); lam=c[0].exp(); lnl=c[0]
        print(f"{Lmax:2d} {K}  {float(lam):.9f}  {float(c[1]/lnl):+.6f}  {float(c[3]):+.5f}  C={float(c[2]):+.5f} c={float(c[2]/lnl):+.5f}"+(f" par={float(c[-1]):+.3e}" if par else ""))
print("\ng fixed 0:")
for K in (1,2,3,4,5,6,8):
    for Lmax in (24,26):
        c=fit(Lmax,K,False); lnl=c[0]
        print(f"{Lmax:2d} {K}  lam={float(lnl.exp()):.10f} b={float(c[1]/lnl):+.7f} c={float(c[2]/lnl):+.6f} d1={float(c[3]):+.5f}")
