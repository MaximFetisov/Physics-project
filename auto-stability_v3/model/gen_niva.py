from carlib import *
# Lada Niva Legend 3d: L 3740, W 1680, H 1640, база 2200, колея 1440/1420, свесы 705/835 мм (auto-data.net, lada.ru)
PAINT='#6f9a5a';GLASS='#2f4b5a';TRIM='#39424a';DARK='#1a1f23'
XW=1.10;RT=.343;ZC=RT;RA=RT+.075;XR,XF=-XW-.835,XW+.705
def z0f(x):
    z=.33
    for xc in (XW,-XW):
        d=abs(x-xc)
        if d<RA:z=max(z,ZC+math.sqrt(RA*RA-d*d))
    return z
Z1=[(XR,.92),(-1.85,.98),(-1.5,1.0),(.6,1.0),(.95,.99),(1.4,.97),(1.75,.93),(XF,.86)]
WD=[(XR,.80),(-1.85,.84),(-1.5,.84),(1.4,.84),(1.7,.83),(XF,.78)]
xs={XR,XF}
x=XR+.1
while x<XF-.05:xs.add(round(x,3));x+=.25
for xc in (XW,-XW):
    t=xc-RA-.02
    while t<xc+RA+.03:xs.add(round(t,3));t+=.09
for d in (.02,.05,.1,.17):xs|={round(XR+d,3),round(XF-d,3)}
xs=sorted(v for v in xs if XR<=v<=XF)
rings=[]
for x in xs:
    w=interp(WD,x)*endf(x,XR,XF,.14,.6);z1=interp(Z1,x);z0=min(z0f(x),z1-.12)
    rings.append(ring(x,w-.03,w,z0,z1,.07,.12))
def bodyfn(c,n):
    x,y,z=c;ay=abs(y)
    if x>XF-.1 and .78<z<.92 and .45<ay<.80:return 'body','#fff0c8'
    if x>XF-.1 and ay<.40 and .48<z<.92:return 'body',DARK
    if x<XR+.1 and .80<z<1.0 and ay>.50:return 'body','#c4402e'
    if (x>XF-.25 or x<XR+.2) and z<.52:return 'body',TRIM
    if z<.35 and abs(n[2])>.6:return 'body',DARK
    return 'body',PAINT
loft(rings,bodyfn)
ZR=[(XR+.07,1.02),(-1.84,1.50),(-1.75,1.62),(-1.65,1.64),(.12,1.64),(.30,1.60),(.62,1.04),(.68,1.0)]
cx=[-1.86,-1.84,-1.80,-1.72,-1.62,-1.4,-1.2,-1.0,-.8,-.6,-.4,-.2,0,.12,.2,.3,.4,.5,.6,.68]
cr=[]
for x in cx:
    zb=interp(Z1,x)-.12;zr=max(interp(ZR,x),zb+.04)
    cr.append(ring(x,.82,.73,zb,zr,.02,.10))
def cabfn(c,n):
    x,y,z=c
    if n[2]>.6 and -1.72<x<.15:return 'body',PAINT
    if abs(n[1])>.5 and z<interp(Z1,x)+.06:return 'body',PAINT
    if abs(n[1])>.5 and (-.56<x<-.44 or x<-1.35 or x>.42):return 'body',PAINT
    return 'body',GLASS
loft(cr,cabfn)
wheel('FL',XW,.72,ZC,RT);wheel('FR',XW,-.72,ZC,RT);wheel('RL',-XW,.71,ZC,RT);wheel('RR',-XW,-.71,ZC,RT)
write('niva_legend_3d.obj','Lada Niva Legend 3-door, упрощённая модель для учебного симулятора')
