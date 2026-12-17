import numpy as np
k=(np.arange(1<<18)+.5)*np.pi/(1<<18)-np.pi/2
z=.4+.8j
def direct(w,L,xi):
    F=np.sqrt(4+w*w);U=4*(w*w+2)/F+xi*w**4
    e=2*F+w**4*z
    t1=2*np.cos(k);t2=2*np.cos(w*w*L-k)
    a=e-2*w-(t1*t1+t2*t2)/e
    d=e+2*w-(t1*t1+t2*t2)/e
    c=-2*t1*t2/e
    den=a*d-c*c
    B=np.array([[np.mean(d/den),np.mean(-c/den)],[np.mean(-c/den),np.mean(a/den)]])
    n=np.array([1.,-1.])/np.sqrt(2)
    return w**4*n@np.linalg.inv(np.linalg.inv(B)-U*np.eye(2))@n
for xi in [-1.1,.0,.7]:
    for L in [0.,.45,1.2]:
        want=1/(z-xi-L*L/2+np.sqrt((z+L*L/2)/2))
        a=abs(direct(.08,L,xi)-want);b=abs(direct(.04,L,xi)-want)
        assert b<.50*a and b<.015, (xi,L,a,b)
print("9 independent tensor contact probes confirm the W²-width threshold shift")
