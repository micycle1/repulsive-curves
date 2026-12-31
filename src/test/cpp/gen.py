import math,sys,os
d=sys.argv[1]
def w(n,P,E):
    with open(f"{d}/{n}.in","w") as f:
        f.write(f"{len(P)} {len(E)}\n"); [f.write("%.17g %.17g\n"%p) for p in P]; [f.write("%d %d\n"%e) for e in E]
def loop(n,f,o=0): return [f(2*math.pi*i/n) for i in range(n)],[(o+i,o+(i+1)%n) for i in range(n)]
# wobbly closed loop
def blob(t): r=1+.35*math.cos(3*t)+.12*math.sin(5*t); return (r*math.cos(t)*1.3,r*math.sin(t))
w("blob60",*loop(60,blob)); w("blob400",*loop(400,blob))
# open S-curve
n=50; w("open50",[(-1.5+3*i/(n-1),.6*math.sin(5*i/(n-1))+.1*(i/(n-1))**2) for i in range(n)],[(i,i+1) for i in range(n-1)])
# theta graph: two junctions of degree 3 joined by three arcs
m=16;P=[(-1,0),(1,0.1)];E=[]
for h in (-.9,.12,1.0):
    prev=0
    for i in range(1,m):
        t=i/m; P.append((-1+2*t,h*math.sin(math.pi*t)+.1*t)); E.append((prev,len(P)-1)); prev=len(P)-1
    E.append((prev,1))
w("theta47",P,E)
# two nested loops
p1,e1=loop(40,blob); p2,e2=loop(24,lambda t:(.3*math.cos(t)+.05,.25*math.sin(t)),40); w("nested64",p1+p2,e1+e2)
