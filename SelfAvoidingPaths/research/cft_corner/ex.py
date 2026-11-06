import math
exec(open('an.py').read().split('print("targets')[0])
def fitpoly(xs,ys,K):
    # exact interpolation y = sum_{k=0..K} a_k x^k through last K+1 points; return a_0
    from fractions import Fraction as F
    xs=xs[-K-1:];ys=ys[-K-1:]; A=[[F(x)**k for k in range(K+1)]+[F(y)] for x,y in zip(xs,ys)]
    n=K+1
    for i in range(n):
        p=next(r for r in range(i,n) if A[r][i]!=0);A[i],A[p]=A[p],A[i]
        for r in range(n):
            if r!=i:
                f=A[r][i]/A[i][i];A[r]=[u-f*v for u,v in zip(A[r],A[i])]
    return float(A[0][n]/A[0][0])
def power3(Ls,ys):
    # r = r_inf + A L^-w from last three points of equally spaced L: solve for w by bisection
    (a,b,c),(ya,yb,yc)=Ls[-3:],ys[-3:]
    f=lambda w:(ya-yb)/(yb-yc)-(a**-w-b**-w)/(b**-w-c**-w)
    lo,hi=.05,8.
    if f(lo)*f(hi)>0:return None
    for _ in range(200):
        mid=(lo+hi)/2
        if f(lo)*f(mid)<=0:hi=mid
        else:lo=mid
    w=lo;A=(yb-yc)/(b**-w-c**-w);return yc-A*c**-w,w
def rep(name,target,Ls,ys,pw):
    print(f"{name}: target {target:.5f}")
    for sh in (0,1,2):
        L2=Ls[:len(Ls)-sh]; y2=ys[:len(ys)-sh]
        s=[f"K={K}:{fitpoly([1/l for l in L2],y2,K):.5f}" for K in (1,2,3,4) if K+1<=len(L2)]
        p=power3(L2,y2)
        print(f"  upto n={L2[-1]+1:2d} "+" ".join(s)+(f"  free-power r={p[0]:.5f} w={p[1]:.2f}" if p else ""))
Ls=list(range(8,17));rep("adj/opp",2**-.125,Ls,[adj(l+1)/opp(l+1) for l in Ls],1)
Lo=list(range(8,17,2))
rep("near/far",math.tan(math.pi/8)**.25,Lo,[near(l+1)/far(l+1) for l in Lo],1)
rep("midadj/midopp",2**-.125,Lo,[ma(l+1)/mo(l+1) for l in Lo],1)
# exponents: y(L) = ln ratio; local slope s(L) -> exponent
def slopes(f):
    out=[]
    for l in range(8,15,2):
        out.append(((l+1),math.log(f(l+3)/f(l+1))/math.log((l+2)/l)))
    return out
for nm,f,t in (("far/opp",lambda n:far(n)/opp(n),-.125),("midopp/opp",lambda n:mo(n)/opp(n),-.25)):
    sl=slopes(f);xs=[1/(a+.0) for a,_ in sl];ys=[b for _,b in sl]
    print(nm,"target",t,"local slopes",[round(y,4) for y in ys],"lin->",round(fitpoly(xs,ys,1),4),"quad->",round(fitpoly(xs,ys,2),4))
# profile
P={}
for l in open('prof_res.txt'):
    t=l.split();P[tuple(map(int,t[:5]))]=float(t[5])
S=math.gamma(.25)**2/(4*math.sqrt(2*math.pi))  # placeholder, normalise numerically below
def s_of(th,N=400):
    if th<=0: return 0.0
    # arclength on boundary of square under Schwarz-Christoffel z=int (1-t^4)^-1/2
    u=math.sqrt(th) # substitute phi=u^2 to tame endpoint singularity
    h=u/N;tot=0
    for i in range(N):
        x=(i+.5)*h;p=x*x;tot+=2*x*h/math.sqrt(2*math.sin(2*p))
    return tot
side=2*s_of(math.pi/4)
def theta(fr):  # boundary fraction of perimeter from corner in [0,2 sides] -> disk angle
    target=fr*side
    def s(th):
        if th<=math.pi/4: return s_of(th)
        if th<=math.pi/2: return side-s_of(math.pi/2-th)
        return side+ (s(th-math.pi/2))
    lo,hi=1e-9,math.pi-1e-9
    for _ in range(40):
        mid=(lo+hi)/2
        if s(mid)<target:lo=mid
        else:hi=mid
    return lo
def pred(fr):
    th=theta(fr);return abs(math.sin(2*th))**(-1/16)*math.sin(th/2)**.25
for n in (13,15):
    L=n-1
    print(f"profile n={n}: position along perimeter from start corner (0..2 sides), Z/Z(far mid), CFT")
    ref=P[(n,0,0,n-1,L//2)]; rp=pred(1.5)
    errs=[]
    for c in list(range(2,L-1,2)):
        fr=c/L;z=P[(n,0,0,0,c)]/ref;p=pred(fr)/rp;errs.append(z/p-1);print(f"  near c={c:2d} fr={fr:.3f} {z:.4f} {p:.4f} {z/p-1:+.3%}")
    for c in list(range(2,L-1,2)):
        fr=1+c/L;z=P[(n,0,0,n-1,c)]/ref;p=pred(fr)/rp;errs.append(z/p-1);print(f"  far  c={c:2d} fr={fr:.3f} {z:.4f} {p:.4f} {z/p-1:+.3%}")
    print("  max |rel err| over interior points",f"{max(map(abs,errs)):.3%}")
