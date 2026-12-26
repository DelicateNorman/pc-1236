"""Exact checks of all rational margins. No third party modules."""
from fractions import Fraction as F
from math import comb

def certify(K=63,chi=F(1,5000),noise=F(1,2000),nballs=12,
            threshold=F('5.98'),separator=F('0.0085'),orient=-1):
    R=F(1,320)
    ell=F(2,25)
    D=1-2*R
    assert nballs*ell<1-R
    if chi==F(1,5000):
        assert F("1.615e-16")<chi*R**3/(6*F(22,7)*2000)
        assert chi*R**3/(6*F("3.14")*2000)<F("1.625e-16")
    assert 2*F(14143,10000)/32+2*R<2*F('3.14')/K
    assert F(14143,10000)**2>2
    u=ell*K
    assert 9*(1+u*u)<=F('3.06')**2*u*u
    M=F('3.06')/(u*u)
    # pi cancels in 3 M^(2n-2)/(4 pi ell^3 B)
    single=M**(2*nballs-2)*18/(4*ell**3*chi*R**3)
    assert single<F('0.000009')
    t4=F(4*26,14**6)*F(4,3)
    t6=F(6*26,14**6)*F(4,3)
    assert t4<F('.000019')
    ec=t4+chi*(4/D**3+t4)+2*F('.000009')+noise
    el=t6+chi*(6/D**3+t6)+6*F('.000009')+noise
    assert ec<F('.00136') and el<F('.00182')
    for a,ref in [(F(1,60),['.00265','.00607','5.9857','5.9949']),
                  (F(1,32),['.01136','.01830','5.9574','5.9731'])]:
        u0=2*(a-R)**2
        u1=2*(a+R)**2+R**2
        lo,hi,L,H=map(F,ref)
        assert 0<lo<3*(a-R)**2*(5-u1)/(1+u1+2*R)**5
        assert 15*(a+R)**2/D**5<hi
        assert L<6/(1+u1)**3
        assert 3*((1+u0-2*R)**(-3)+(1+u0+2*R)**(-3))<H
        for sign in (1,-1):
            for value in (lo-ec,hi+ec):
                C=-sign*value
                assert (C*orient*sign)>0
                assert (abs(C)<separator)==(a==F(1,60))
            for value in (L-el,H+el):
                assert (value>threshold)==(a==F(1,60))
    return list(map(float,[single,t4,ec,el]))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    print('single tail, remote cross, cross error, local error',certify())
    # Exact majority error and squared Bhattacharyya bound, 33 cells
    error=sum(F(comb(33,i)*3**i,4**33) for i in range(17))
    assert error==F(35084231326971293,36893488147419103232)
    assert error**2<F(1,4)*F(3,4)**33<F('0.005')**2
    print('majority error at n=33',float(error))
    bad=[dict(K=55),dict(K=70),dict(chi=F(1,500)),dict(chi=F(1,50000)),
         dict(noise=F(1,100)),dict(nballs=13),dict(nballs=10),dict(threshold=F('5.97')),
         dict(separator=F('.007')),dict(orient=1)]
    for changes in bad:
        try:
            certify(**changes)
        except AssertionError:
            continue
        raise ValueError('Did not reject '+str(changes))
    print('altered margin claims rejected',len(bad))
