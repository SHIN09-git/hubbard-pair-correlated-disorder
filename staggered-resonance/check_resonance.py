import sympy as S
w,z,x,U,s=S.symbols("w z x U s",real=True)
assert S.expand(-S.Rational(1,4)*(U+S.I*s)*(S.I*s-U)).subs(s**2,16-U**2)==4
F=S.sqrt(w+4);M=2*F;T=4*(w+2)/F+w*w*x;E=M+w*w*z*z
G=(x-z*z)*E/M+(2*w/F)*z*z/M+(-2/F+w*(z*z-x))*z*S.sqrt((2*M+w*w*z*z)*(16+(2*M+w*w*z*z)*w*w*z*z))/(T*M)
G0=S.simplify(G.subs(w,0))
assert S.simplify(G0-(x-z*z-z/S.sqrt(2)))==0
z0=-1/(2*S.sqrt(2));x0=-S.Rational(1,8);p={w:0,z:z0,x:x0}
assert G.subs(p)==0 and S.simplify(S.diff(G,z).subs(p))==0
assert S.diff(G,x).subs(p)==1 and S.diff(G,z,z).subs(p)==-2
assert -S.simplify(S.diff(G,w).subs(p))==S.Rational(11,64)
print("Retarded pole shift, two-sheet quadratic normal form, and 11/64 coalescence correction exact")
