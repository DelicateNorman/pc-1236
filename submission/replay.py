"""Independent checks of the static cross term, projection identity and statistics."""
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
from itertools import product
from math import prod
getcontext().prec=72

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def kernel(x,position):
    d=[x[0],x[1],x[2]-position]
    r=dot(d,d).sqrt()
    return [[int(i==j)/r**3-3*d[i]*d[j]/r**5 for j in range(3)] for i in range(3)]

def samples():
    n=0
    R=D(1)/320
    # Independent direct entries of the Newton-potential Hessians
    for order,sign,pole in product((60,32),(-1,1),(-1,1)):
        a=D(1)/order
        center=(pole*a,pole*a*sign,D(0))
        for shift in product(range(-5,6),repeat=3):
            if dot(shift,shift)>25:
                continue
            x=[c+R*t/5 for c,t in zip(center,shift)]
            g,h=kernel(x,1),kernel(x,-1)
            C=dot(g[0],h[1])
            L=sum(dot(u,u) for u in g+h)/2
            r=dot(x,x)
            alt=3*x[0]*x[1]*(r-5)/(((1+r)**2-4*x[2]**2).sqrt()**5)
            assert abs(C-alt)<D('1e-68')
            if order==60:
                assert D('0.00265')<-sign*C<D('0.00607')
                assert D('5.9857')<L<D('5.9949')
            else:
                assert D('0.01136')<-sign*C<D('0.01830')
                assert D('5.9574')<L<D('5.9731')
            n+=1
    return n

def orthonormal(columns):
    out=[]
    for v in columns:
        for u in out:
            coeff=dot(v,u)
            v=[a-coeff*b for a,b in zip(v,u)]
        norm=dot(v,v).sqrt()
        assert norm>D('1e-30')
        out.append([a/norm for a in v])
    return out

def project(columns,x):
    c=[dot(x,u) for u in columns]
    return [dot(c,y) for y in zip(*columns)]

def projection():
    n=0
    # Orthogonalize the transformed kernel directly, independently of the
    # inverse formula. Coordinates 0,1 represent vacuum point sources.
    chi=D(1)/5000
    for d in range(4,11):
        for k in range(1,d):
            base=[[D((i+1)**j) for i in range(d)] for j in range(k)]
            original=orthonormal(base)
            f=[D(int(i==0)) for i in range(d)]
            g=[D(int(i==1)) for i in range(d)]
            a,b=project(original,f),project(original,g)
            for mask in range(1,2**(d-2)):
                V=[0,0]+[(mask>>j)&1 for j in range(d-2)]
                transformed=orthonormal([[x*(1+v*chi).sqrt() for x,v in zip(col,V)]
                                         for col in base])
                leading=chi*sum(x*y*v for x,y,v in zip(a,b,V))
                actual=dot(f,b)-dot(f,project(transformed,g))
                err=chi**2*prod(sum(t*t*v for t,v in zip(z,V)).sqrt() for z in (a,b))
                assert abs(actual-leading)<=err+D('1e-55')
                n+=1
    return n

def statistical_test():
    # Sequential convolution of the sign distributions, not a binomial sum.
    H=[F(1)]
    for _ in range(33):
        H=[p/4+3*q/4 for p,q in zip(H+[F(0)],[F(0)]+H)]
    err=sum(min(p,q) for p,q in zip(H,reversed(H)))/2
    assert err<F(1,200)
    return err

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    print('72-digit direct kernel points',samples())
    print('finite projection controls',projection())
    print('33-cell error by convolution',statistical_test())
