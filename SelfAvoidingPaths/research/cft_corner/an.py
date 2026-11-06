import math
R={}
for l in open('res.txt'):
    t=l.split(); n,a,b,c,d=map(int,t[:5]); R[(n,a,b,c,d)]=float(t[5])
opp=lambda n:R[(n,0,0,n-1,n-1)]; adj=lambda n:R[(n,0,0,0,n-1)]
m=lambda n:(n-1)//2
near=lambda n:R[(n,0,0,0,m(n))]; far=lambda n:R[(n,0,0,n-1,m(n))]
mo=lambda n:R[(n,0,m(n),n-1,m(n))]; ma=lambda n:R[(n,0,m(n),m(n),n-1)]
print("targets: adj/opp 2^-1/8=%.5f  near/far tan(pi/8)^(1/4)=%.5f  midadj/midopp %.5f"%(2**-.125,math.tan(math.pi/8)**.25,2**-.125))
print(" n  adj/opp")
for n in range(3,18): print(f"{n:2d}  {adj(n)/opp(n):.6f}")
print(" n  near/far  midadj/midopp   far/opp   mo/opp  slope(far/opp)  slope(mo/opp)")
pn=None
for n in range(3,18,2):
    r=far(n)/opp(n); q=mo(n)/opp(n)
    s=""
    if pn: s=f"{math.log(r/pr)/math.log((n-1)/(pn-1)):+.4f}  {math.log(q/pq)/math.log((n-1)/(pn-1)):+.4f}"
    print(f"{n:2d}  {near(n)/far(n):.6f}  {ma(n)/mo(n):.6f}  {r:.6f} {q:.6f}  {s}")
    pn,pr,pq=n,r,q
