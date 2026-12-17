import mpmath as m
import numpy as np
m.mp.dps=70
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
def exact_sum(E,c,W,L,j):
    y=np.pi*(np.arange(L,dtype=np.longdouble)-np.longdouble(j)/2)/L
    x=np.cos(2*y); c=np.longdouble(str(c)); W=np.longdouble(str(W))
    E=np.clongdouble(str(float(m.re(E)))+'+'+str(float(m.im(E)))+'j')
    v=E*E-4*(1+c*x); d=2*W*E; k=4*(c+x)
    p=v*v-d*d-k*k
    return E*np.array([[np.mean((v+d)/p),np.mean(k/p)],[np.mean(k/p),np.mean((v-d)/p)]])
for joint in [False,True]:
    for parity in [0,1]:
        for L in [1<<12,1<<16]:
            j=L//2-int(round(L**(1/3)/1.6));j-= (j-parity)%2
            c=m.cos(m.pi*j/L);ell=L*c**m.mpf('1.5')
            b=m.mpf('.64') if not joint else m.mpf('.7')*c; W=m.sqrt(b)
            F=m.sqrt(2 if joint else b+2);a=4/F**3
            M=2*m.sqrt(b+2+2*c); z=m.mpc('.55','.9'); E=M+c**3*z
            B=Bs(E,c,W,L,j)
            direct=exact_sum(E,c,W,L,j)
            assert np.max(abs(direct-np.array([[complex(B[i,j]) for j in range(2)] for i in range(2)]))) < 1e-5*max(1,float(m.norm(B)))
            FB=M/2; n=m.matrix([(1-W/FB)/2,-(1+W/FB)/2]); n/=m.norm(n)
            S=m.sqrt(z)*(m.coth(ell*m.sqrt(z/a)) if parity else m.tanh(ell*m.sqrt(z/a)))
            if joint:
                R=2/m.sqrt(2);xi=2*R; power=m.mpf('2.5')
                U=4*m.sqrt(c)*(b+1+c)/m.sqrt(c*b+(1+c)**2)+2*c**power
                f=z+32*m.mpf('.7')/F**m.mpf('4.5')*S
            else:
                R=(b+1)/(2*b*F**m.mpf('2.5'));xi=2*b*(b+3)*R;power=m.mpf('1.5')
                U=4*(b+1)*m.sqrt(c);f=S
            contact=(I/U-B)**-1/U**2-I/U
            err=abs(c**power*(n.T*contact*n)[0]-R/(f-xi))
            assert err<(m.mpf('.2') if L<1<<16 else m.mpf('.06')),(joint,parity,L,c,err)
print('Eight finite-ring direct sums, independent Poisson checks and two parity crossovers pass')
