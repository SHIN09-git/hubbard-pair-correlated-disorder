import mpmath as m
import numpy as np
m.mp.dps=85
I=m.eye(2);sx=m.matrix([[0,1],[1,0]]);sz=m.matrix([[1,0],[0,-1]])
def Bs(E,c,W,L,j):
    a=-16*(1-c*c);b=-8*c*E**2
    d=(E*E-4)**2-(2*W*E)**2-16*c*c
    rr=m.polyroots([a,b,d],maxsteps=250)
    s0=s1=m.mpc(0)
    for x,y in (rr,rr[::-1]):
        sq=m.sqrt(x-1)*m.sqrt(x+1)
        decay=1/(x+sq)
        C=(-1)**j*decay**L
        q=-(1+C)/(1-C)/(sq*a*(x-y))
        s0+=q;s1+=x*q
    return E*(((E*E-4)*s0-4*c*s1)*I+2*W*E*s0*sz+4*(c*s0+s1)*sx)
for W in map(m.mpf,['.65','1.1']):
    for L in [1<<14,1<<18]:
        j=L//2-int(round(L**(1/3)/1.6)); j-=j%2
        c=m.cos(m.pi*j/L); ell=L*c**m.mpf('1.5')
        b=W*W; F=m.sqrt(b+2); a=4/F**3;Q=4*(b+1)
        M=2*m.sqrt(b+2+2*c); F0=M/2
        G=m.matrix([(1+W/F0)/2,(1-W/F0)/2]); G/=m.norm(G)
        n=m.matrix([G[1],-G[0]])
        R=(b+1)/(2*b*F**m.mpf('2.5'))
        a2=b*(3*b*b+15*b+16)/2
        U=m.sqrt(c)*(Q-2*b*(b+3)*c)
        a4=R*m.sqrt(a)*a2/ell
        def schur(d):
            B=Bs(M+d,c,W,L,j)
            t=I/U-B
            A=(G.T*t*G)[0]; J=(G.T*t*n)[0]; C=(n.T*t*n)[0]
            assert abs(m.im(C-J*J/A))<m.mpf('1e-60')
            return m.re(C-J*J/A)
        lo=-a4*c**4*m.mpf('1.2');hi=-a4*c**4*m.mpf('.8')
        assert schur(lo)<0<schur(hi),(W,L,c,a4,schur(lo),schur(hi))
        for _ in range(100):
            hh=(lo+hi)/2
            if schur(hh)>0:hi=hh
            else:lo=hh
        d=(lo+hi)/2
        # derivative on real gap by symmetric finite difference; no branch conventions in m.diff
        eps=abs(d)*m.mpf('1e-10')
        deriv=(schur(d+eps)-schur(d-eps))/(2*eps)
        weight=1/(U**2*deriv)/c**m.mpf('1.5')
        assert abs(weight/(R*m.sqrt(a)/ell)-1)<m.mpf('.10')
print('Four entire even-fiber c^4 brackets and true-contact derivative checks pass')
