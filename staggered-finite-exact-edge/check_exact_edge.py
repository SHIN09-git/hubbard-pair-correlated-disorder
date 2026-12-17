import mpmath as m
m.mp.dps=65
I=m.eye(2); sx=m.matrix([[0,1],[1,0]]); sz=m.matrix([[1,0],[0,-1]])
for L,j in [(8,1),(9,1),(13,5),(16,5),(8,2),(9,2),(13,4),(16,6)]:
    for W in map(m.mpf,['0','.65','1.3']):
        K=m.pi*j/L;c=m.cos(K);F=m.sqrt(W*W+2+2*c); M=2*F
        A=16*(1-c*c)+8*c*M*M; B=16*(1-c*c)
        N1=(M*M-4*(1+c))*I+2*W*M*sz+4*(c+1)*sx
        Nd=-4*c*I+4*sx
        Q=M*N1/(A+B); T=M*(B*N1/(A+B)-Nd)
        gap=m.sqrt(A*A-B*B);q=-B/(A+gap); tau=(-1)**j*q**L
        ra=(1+tau)/(1-tau)/gap
        n=m.matrix([(1-W/F)/2,-(1+W/F)/2]);n/=m.norm(n)
        acc=m.matrix(2)
        for k in range(L):
            p=m.pi*k/L; pp=K-p
            es,V=m.eigsy(m.matrix([[W,2*m.cos(p)],[2*m.cos(p),-W]]))
            fs,Z=m.eigsy(m.matrix([[W,2*m.cos(pp)],[2*m.cos(pp),-W]]))
            for i in range(2):
                for ii in range(2):
                    g=m.matrix([V[t,i]*Z[t,ii] for t in range(2)])
                    d=M-es[i]-fs[ii]
                    if abs(d)<m.mpf('1e-60'):
                        assert not j%2 and abs((n.T*g)[0])<m.mpf('1e-60')
                    else:acc+=g*g.T/d/L
        if j%2:
            assert m.norm(acc-(Q*L/2+ra*T))<m.mpf('1e-58')
            assert abs(sum(1/(1-m.cos(2*m.pi*(k-m.mpf(j)/2)/L)) for k in range(L))/L-L/2)<m.mpf('1e-61')
        else:
            actual=(n.T*acc*n)[0]; expected=ra*(n.T*T*n)[0]
            assert abs(actual-expected)<m.mpf('1e-58')
            Uc=4*m.sqrt(c)*(W*W+1+c)/m.sqrt(c*W*W+(1+c)**2)
            assert m.sign(1/actual-Uc)==(-1 if not L%2 else 1)
print('24 exact finite-tensor threshold probes, sine identities, and even-momentum half-ring parity pass')
for L in (4,6,8,10,14):
    for W in map(m.mpf,['0','.8']):
        F=m.sqrt(W*W+2); M=2*F; j=L//2; c=m.mpf(0)
        delta=m.mpf('1e-21') if L%4==0 else m.mpf(0)
        E=M+delta; acc=m.matrix(2)
        for k in range(L):
            x=m.cos(2*m.pi*(k-m.mpf(j)/2)/L)
            N=(E*E-4)*I+2*W*E*sz+4*x*sx
            acc+= E*N/((E*E-4)**2-4*(W*E)**2-16*x*x)/L
        if L%4:
            expected=M*L/32*((M*M-4)*I+2*W*M*sz)
            assert m.norm(acc-expected)<m.mpf('1e-58')
        else:
            p=(1+W/F)/2; q=(1-W/F)/2
            expected=2*m.matrix([[p*p,0],[0,q*q]])/L
            assert m.norm(delta*acc-expected)<m.mpf('1e-19')
print('Ten exact fold-edge checks verify one-quarter ring commensuration')
