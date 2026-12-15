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
PAINT='#d98a52';GLASS='#2f4b5a';TRIM='#39424a';DARK='#1a1f23'
ZC=.308;XW=1.315;RA=.385
def z0f(x):
    s=.30 if x>-1.9 else .32;z=s
    for xc in (XW,-XW):
        d=abs(x-xc)
        if d<RA:z=max(z,ZC+math.sqrt(RA*RA-d*d))
    return z
Z1=[(-2.158,.80),(-1.95,.88),(-1.6,.91),(-1.1,.91),(.6,.92),(1.05,.90),(1.6,.84),(2.0,.78),(2.089,.72)]
WD=[(-2.158,.80),(-1.9,.85),(-1.6,.87),(1.2,.87),(1.7,.86),(2.089,.80)]
def endf(x,x0=-2.158,x1=2.089,R=.32):
    d=min(x-x0,x1-x);return .45+.55*math.sqrt(max(0,1-(1-d/R)**2)) if d<R else 1
xs={-2.158,2.089}
for k in range(1,6):xs|={-2.158+k*.07*k/2.5*.5+0.0, 2.089-k*.07*k/2.5*.5}
x=-2.1
while x<2.05:xs.add(round(x,3));x+=.25
for xc in (XW,-XW):
    t=xc-RA-.02
    while t<xc+RA+.03:xs.add(round(t,3));t+=.09
xs=sorted(v for v in xs if -2.158<=v<=2.089)
rings=[]
for x in xs:
    w=interp(WD,x)*endf(x);z1=interp(Z1,x);z0=min(z0f(x),z1-.12)
    rings.append(ring(x,w-.03,w,z0,z1,.07,.12))
def bodyfn(c,n):
    x,y,z=c;ay=abs(y)
    if x>1.93 and .60<z<.76 and .42<ay<.85:return 'body','#fff0c8'
    if x>1.93 and ay<.30 and .50<z<.74:return 'body',DARK
    if x<-2.04 and .64<z<.82 and .42<ay<.85:return 'body','#c4402e'
    if abs(x)>1.85 and z<.56:return 'body',TRIM
    if z<.33 and abs(n[2])>.6:return 'body',DARK
    return 'body',PAINT
loft(rings,bodyfn)
ZR=[(-1.25,.91),(-1.0,1.20),(-.70,1.50),(-.55,1.534),(.25,1.534),(.55,1.50),(.95,1.06),(1.05,.95)]
cx=[-1.25+i*.125 for i in range(19)]
cr=[]
for x in cx:
    zb=interp(Z1,x)-.12;zr=max(interp(ZR,x),zb+.04)
    cr.append(ring(x,.84,.63,zb,zr,.02,.13))
def cabfn(c,n):
    x,y,z=c
    if n[2]>.6 and -.62<x<.30:return 'body',PAINT
    if abs(n[1])>.5 and z<interp(Z1,x)+.06:return 'body',PAINT
    if abs(n[1])>.5 and (-.47<x<-.33 or x<-.88 or x>.62):return 'body',PAINT
    return 'body',GLASS
loft(cr,cabfn)
# колёса
def wheel(name,xc,yc):
    sgn=1 if yc>0 else -1;N=20
    prof=[(.19,-.085),(.28,-.0925),(.308,-.05),(.308,.05),(.28,.0925),(.19,.085)]
    P=lambda th,r,a:(xc+r*math.cos(th),yc+a,ZC+r*math.sin(th))
    for i in range(N):
        t0,t1=2*math.pi*i/N,2*math.pi*(i+1)/N;tm=(t0+t1)/2
        T=(xc+.25*math.cos(tm),yc,ZC+.25*math.sin(tm))
        for (r0,a0),(r1,a1) in zip(prof,prof[1:]):
            q=[P(t0,r0,a0),P(t0,r1,a1),P(t1,r1,a1),P(t1,r0,a0)];n=newell(q)
            if dot(n,sub(cen(q),T))<0:q=q[::-1];n=tuple(-c for c in n)
            add(name,'#20272d',q,n)
        for side in (-1,1):
            a=side*.078;n=(0,side,0)
            M=10;s0=2*math.pi*(i*M//N)/M if False else None
    for side in (-1,1):
        a=side*.078
        for i in range(10):
            t0,t1=2*math.pi*i/10,2*math.pi*(i+1)/10
            q=[(xc,yc+a,ZC),P(t0,.19,a),P(t1,.19,a)]
            add(name,'#c3cfd1' if i%2==0 else '#6b777c',q,(0,side,0))
wheel('FL',XW,.74);wheel('FR',XW,-.74);wheel('RL',-XW,.735);wheel('RR',-XW,-.735)
import sys
out=['# Dacia Logan I sedan, упрощённая модель для учебного симулятора','# Метры. X вперёд, Y влево, Z вверх. Колёса: группы FL FR RL RR, остальное - кузов.','# Цвет грани: usemtl c_rrggbb (оттенки запечены по направлению нормали).']
i=1;cur=None;grp=None
for g,col,p in sorted(F,key=lambda f:(f[0]!='body',f[0])):
    if g!=grp:out.append('g '+g);grp=g;cur=None
    if col!=cur:out.append('usemtl c_'+col);cur=col
    for v in p:out.append('v %.4f %.4f %.4f'%v)
    out.append('f '+' '.join(str(i+k) for k in range(len(p))));i+=len(p)
open('logan_sedan.obj','w').write('\n'.join(out)+'\n')
print('faces',len(F),'bytes',len('\n'.join(out)))
