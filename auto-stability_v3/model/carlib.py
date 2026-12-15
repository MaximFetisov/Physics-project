import math
LD=(0.35,0.45,0.82);_n=math.sqrt(sum(a*a for a in LD));LD=tuple(a/_n for a in LD)
F=[]  # (group, rrggbb, pts)
def rgb(h):return tuple(int(h[i:i+2],16) for i in (1,3,5))
def sub(a,b):return (a[0]-b[0],a[1]-b[1],a[2]-b[2])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def newell(p):
    n=[0,0,0]
    for i in range(len(p)):
        a,b=p[i],p[(i+1)%len(p)]
        n[0]+=(a[1]-b[1])*(a[2]+b[2]);n[1]+=(a[2]-b[2])*(a[0]+b[0]);n[2]+=(a[0]-b[0])*(a[1]+b[1])
    l=math.sqrt(dot(n,n)) or 1
    return tuple(c/l for c in n)
def cen(p):return tuple(sum(q[i] for q in p)/len(p) for i in range(3))
def shade(base,n):
    k=0.40+0.70*max(0,dot(n,LD))+0.10*n[2]
    return '%02x%02x%02x'%tuple(max(0,min(255,int(c*k))) for c in rgb(base))
def add(g,base,p,n=None):
    n=n or newell(p);F.append((g,shade(base,n),p))
def interp(pts,x):
    if x<=pts[0][0]:return pts[0][1]
    for (x0,y0),(x1,y1) in zip(pts,pts[1:]):
        if x<=x1:return y0+(y1-y0)*(x-x0)/(x1-x0)
    return pts[-1][1]
def half(wb,wt,z0,z1,rb,rt):
    rb=min(rb,wb*.9,(z1-z0)/3);rt=min(rt,wt*.9,(z1-z0)/3);h=[]
    for i in range(2):h.append((i/2*(wb-rb),z0))
    for i in range(3):a=math.radians(-90+90*i/2);h.append((wb-rb+rb*math.cos(a),z0+rb+rb*math.sin(a)))
    ya,za,yb,zb=wb,z0+rb,wt,z1-rt
    for i in range(1,4):t=i/4;h.append((ya+(yb-ya)*t,za+(zb-za)*t))
    for i in range(3):a=math.radians(90*i/2);h.append((wt-rt+rt*math.cos(a),z1-rt+rt*math.sin(a)))
    for i in range(1,3):h.append(((wt-rt)*(1-i/2),z1))
    return h
def ring(x,wb,wt,z0,z1,rb,rt):
    h=half(wb,wt,z0,z1,rb,rt)
    pts=h+[(-y,z) for y,z in reversed(h[1:-1])]
    return [(x,y,z) for y,z in pts]
def loft(rings,fn):
    """fn(centroid, normal, is_cap) -> (group, base) ; ориентация нормалей определяется по верхней грани"""
    quads=[]
    for a,b in zip(rings,rings[1:]):
        n=len(a)
        for j in range(n):
            k=(j+1)%n;quads.append([a[j],a[k],b[k],b[j]])
    top=max(quads,key=lambda q:cen(q)[2])
    flip=newell(top)[2]<0
    if flip:quads=[q[::-1] for q in quads]
    caps=[rings[0][::-1],rings[-1]]
    if (newell(caps[0])[0]>0)!=False:caps[0]=caps[0][::-1]
    if newell(caps[1])[0]<0:caps[1]=caps[1][::-1]
    for q in quads+caps:
        n=newell(q);g,base=fn(cen(q),n);add(g,base,q,n)

def endf(x,x0,x1,R,m0):
    d=min(x-x0,x1-x);return m0+(1-m0)*math.sqrt(max(0,1-(1-d/R)**2)) if d<R else 1
def wheel(name,xc,yc,zc,rt,N=20):
    prof=[(rt-.12,-.085),(rt-.03,-.0875),(rt,-.05),(rt,.05),(rt-.03,.0875),(rt-.12,.085)]
    P=lambda th,r,a:(xc+r*math.cos(th),yc+a,zc+r*math.sin(th))
    for i in range(N):
        t0,t1=2*math.pi*i/N,2*math.pi*(i+1)/N;tm=(t0+t1)/2
        T=(xc+(rt-.058)*math.cos(tm),yc,zc+(rt-.058)*math.sin(tm))
        for (r0,a0),(r1,a1) in zip(prof,prof[1:]):
            q=[P(t0,r0,a0),P(t0,r1,a1),P(t1,r1,a1),P(t1,r0,a0)];n=newell(q)
            if dot(n,sub(cen(q),T))<0:q=q[::-1];n=tuple(-c for c in n)
            add(name,'#20272d',q,n)
    for side in (-1,1):
        a=side*.078
        for i in range(10):
            t0,t1=2*math.pi*i/10,2*math.pi*(i+1)/10
            add(name,'#c3cfd1' if i%2==0 else '#6b777c',[(xc,yc+a,zc),P(t0,rt-.12,a),P(t1,rt-.12,a)],(0,side,0))
def write(path,title):
    out=['# '+title,'# Метры. X вперёд, Y влево, Z вверх. Колёса: группы FL FR RL RR, остальное - кузов.','# Цвет грани: usemtl c_rrggbb (оттенки запечены по направлению нормали).']
    i=1;cur=None;grp=None
    for g,col,p in sorted(F,key=lambda f:(f[0]!='body',f[0])):
        if g!=grp:out.append('g '+g);grp=g;cur=None
        if col!=cur:out.append('usemtl c_'+col);cur=col
        for v in p:out.append('v %.4f %.4f %.4f'%v)
        out.append('f '+' '.join(str(i+k) for k in range(len(p))));i+=len(p)
    open(path,'w').write('\n'.join(out)+'\n');print('faces',len(F),'bytes',len('\n'.join(out)))
