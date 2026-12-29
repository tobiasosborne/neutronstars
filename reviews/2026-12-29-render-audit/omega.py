import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
from phys import *
f=mpf(3325.5375505322445)
def pin(x,y): return unit([x,y,f])
def equi(x,y):
    q=sqrt(x*x+y*y); t=q/f
    return [mpf(0),mpf(0),mpf(1)] if q==0 else [sin(t)*x/q,sin(t)*y/q,cos(t)]
def tri(a,b,c_): return 2*atan2(abs(dot(a,cross(b,c_))),1+dot(a,b)+dot(b,c_)+dot(c_,a))
def area(ray,x,y,n):
    # n x n sub-quads so that curved edges of the equidistant map converge
    s=mpf(0); P=lambda i,j: ray(x-mpf(1)/2+mpf(i)/n,y-mpf(1)/2+mpf(j)/n)
    for i in range(n):
        for j in range(n):
            a,b,c_,d=P(i,j),P(i+1,j),P(i+1,j+1),P(i,j+1); s+=tri(a,b,c_)+tri(a,c_,d)
    return s
for x,y in [(0.5,0.5),(480.5,-20.5),(1919.5,1079.5),(-1500.5,700.5),(9000.5,100.5)]:
    x,y=mpf(x),mpf(y); u2=(x*x+y*y)/f**2
    a=area(pin,x,y,1); g=(1+u2)**mpf(-1.5)/f**2
    b=area(equi,x,y,4); t=sqrt(u2); k=sin(t)/t/f**2
    print('offset',(float(x),float(y)),'field angle eq. %.3f'%float(t),'| pinhole formula/area-1',mp.nstr(g/a-1,3),'| equidistant',mp.nstr(k/b-1,3))
