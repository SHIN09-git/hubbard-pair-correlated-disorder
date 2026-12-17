import numpy as np
k=(np.arange(1<<17)+.5)*np.pi/(1<<17)-np.pi/2
z=.4+.8j
def direct(U,w,L):
    e=U+w*w*z
    t1=2*np.cos(k);t2=2*np.cos(w*L-k)
    a=e-2*w-(t1*t1+t2*t2)/e
    d=e+2*w-(t1*t1+t2*t2)/e
    c=-2*t1*t2/e
    den=a*d-c*c
    B=np.array([[np.mean(d/den),np.mean(-c/den)],[np.mean(-c/den),np.mean(a/den)]])
    n=np.array([1.,-1.])/np.sqrt(2)
    return w*w*n@np.linalg.inv(np.linalg.inv(B)-U*np.eye(2))@n
for U in [1.2,2.3,3.45]:
    for L in [0.,.4,-1.1]:
        want=1/(z-2*L*L/U+(U+1j*np.sqrt(16-U*U))/4)
        a=abs(direct(U,.05,L)-want);b=abs(direct(U,.025,L)-want)
        assert b<.65*a and b<.015, (U,L,a,b)
print("9 independent contact integrations resolve the q~W kinetic center shift")
