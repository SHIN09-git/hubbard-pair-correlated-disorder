import mpmath as m
m.mp.dps=80
def dark(E,c,W,U):
    a=-16*(1-c*c); b=-8*c*E**2
    d=(E*E-4)**2-(2*W*E)**2-16*c*c
    rr=m.polyroots([a,b,d],maxsteps=300)
    s0=s1=m.mpc(0)
    for r,t in (rr,rr[::-1]):
        q=-1/(m.sqrt(r-1)*m.sqrt(r+1)*a*(r-t))
        s0+=q; s1+=r*q
    Id=m.eye(2); sx=m.matrix([[0,1],[1,0]]); sz=m.matrix([[1,0],[0,-1]])
    B=E*(((E*E-4)*s0-4*c*s1)*Id+2*W*E*s0*sz+4*(c*s0+s1)*sx)
    n=m.matrix([(1-W/m.sqrt(W*W+2+2*c))/2,-(1+W/m.sqrt(W*W+2+2*c))/2])
    return (n.T*(Id/U-B)**-1*n)[0]/U**2/(n.T*n)[0]-1/U
for c in map(m.mpf,['.18','.55','.9']):
    F=m.sqrt(2+2*c); rho=2*m.sqrt(c)/F; g=64*m.sqrt(c)/F**m.mpf('6.5')
    for k in [-2,3]:
        for z in [m.mpc(.2,.7),m.mpc(-.8,1.2)]:
            last=None
            for W in map(m.mpf,['.01','.001']):
                Uc=4*m.sqrt(c)*(W*W+1+c)/m.sqrt(c*W*W+(1+c)**2)
                M=2*m.sqrt(W*W+2+2*c)
                a=W**4*dark(M+W**4*z,c,W,Uc+k*W**4)
                err=abs(a-rho/(z+g*m.sqrt(z)-rho*k))
                if last is not None: assert err<last/20 and err<1e-4,(c,k,z,err,last)
                last=err
print('24 physical-sheet contact probes agree with the fixed-momentum probability scaling')
