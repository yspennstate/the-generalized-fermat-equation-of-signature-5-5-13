"""Local logarithm numerators. Pairs denote a + b sqrt(5) modulo 25."""
from math import comb

def add(*terms):
    return (sum(x for x,y in terms)%25, sum(y for x,y in terms)%25)

def mul(x,y):
    a,b=x
    c,d=y
    return ((a*c+5*b*d)%25, (b*c+a*d)%25)

def scale(s,x):
    return mul((s,0),x)

zero=(0,0)
one=(1,0)
u=(2,1)
inv_u=(-2,1)
assert mul(u,inv_u)==one
def coeff(A,i):
    return A[i] if 0<=i<len(A) else zero
def product(A,B,n):
    return [add(*(mul(a,coeff(B,k-i)) for i,a in enumerate(A)))
            for k in range(n)]
A=[(a,0) for a in [1,3,0,2,0,2,0,2,1,0,0,1,4,1]]
B=[(b,0) for b in [2,0,3,4,4,4,1]]
f=[scale(4*comb(13,i),u) for i in range(14)]
f[0]=add(f[0],one)
aa=product(A,A,27)
fbb=product(f,product(B,B,13),27)
H=[add(aa[j],scale(-1,fbb[j])) for j in range(27)]
assert H.pop()==one
assert all(a%5==0 for a,b in H)
H2=product(H,H,52)
W=[add(coeff(H,i-26),scale(-13,H2[i])) for i in range(52)]

# Solve Y^2=f, then YS=1, recursively through degree 51.
Y=[u]
S=[inv_u]
for i in range(1,52):
    yy=add(*(mul(Y[j],Y[i-j]) for j in range(1,i)))
    Y.append(mul(scale(13,inv_u),add(coeff(f,i),scale(-1,yy))))
    ys=add(*(mul(Y[j],S[i-j]) for j in range(1,i+1)))
    S.append(mul(scale(-1,inv_u),ys))
assert product(Y,Y,52)==f+[zero]*38
assert product(Y,S,52)==[one]+[zero]*51
result=product(W,S,52)
# Division by 26 is the identity in this ring.
print([result[51-i] for i in range(6)])
