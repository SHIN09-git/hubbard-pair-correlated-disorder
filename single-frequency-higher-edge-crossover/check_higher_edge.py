from mpmath import iv
iv.dps=110
def zero():return iv.mpc(0)
def run(n):
    alp=iv.mpf(1)/(2*n)+iv.sqrt(2)/(10000*n*n)
    q=iv.pi*alp; z=iv.exp(iv.mpc(0,q))
    N=5*n+3
    t={j:2*iv.sin(j*q) for j in range(-N,N+1)}
    M=2*t[n]
    for j in range(-N,N+1):
        if abs(j)==n or j==0:continue
        assert M-2*abs(t[j])>iv.mpf('1e-9')
        assert iv.sqrt(M*M+4*t[j]*t[j])-M>iv.mpf('1e-9')
    roots={j:2*t[j]/(M+iv.sqrt(M*M-4*t[j]**2)) for j in range(1,n)}
    def site(g, r):
        delta,terms=g
        return (delta if r==0 else zero())+sum(c*(roots[j]*z**m)**r for (j,m),c in terms.items())
    def mul(g):
        delta, terms=g
        nxt={}
        for (j,l),c in terms.items():
            for v in [-1,1]:
                k=(j,l+v);nxt[k]=nxt.get(k,zero())+c/2
        return delta,nxt
    def green(g,j):
        nxt={}
        for (v,l),c in g[1].items():
            w=roots[v]*z**l
            s=M-t[j]*(w+1/w)
            assert not (0 in s.real and 0 in s.imag), (j,v,l,s)
            nxt[(v,l)]=c/s
        need=site(g,0)+2*t[j]*site((zero(),nxt),1)
        nxt[(j,0)]=-need/(2*t[j]*roots[j])
        return zero(),nxt
    f=(iv.mpc(1),{})
    for j in range(1,n):f=green(mul(f),j)
    f=mul(f)
    shell=f[0]
    for (j,l),c in f[1].items():
        w=roots[j]*z**l
        shell+=c*(1+2*w/(1-w)-2*w/(1-w)**2)
    assert abs(shell.imag)<iv.mpf('1e-65')
    k=2*iv.sqrt(2*M)/M**2*shell.real**2
    print(n,"vertex",float(shell.real.mid),"kappa",float(k.mid))
    assert (-1)**(n-1)*shell.real>iv.mpf('1e-10')
    count=0
    for j in (-n,n):
        cj=t[j]/abs(t[j])
        for jj in (-n,n):
            for l in range(-2*N,2*N+1):
                if j==jj and l==0:continue
                df=M-2*t[jj]*cj*iv.cos(l*q)
                assert abs(df)>iv.mpf('1e-9')
                count+=1
    return count

if __name__=='__main__':
    print(sum(run(n) for n in range(1,25)),'finite edge checks')
