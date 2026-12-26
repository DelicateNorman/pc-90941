"""Rational constant checks and an independent variance recursion for (16)."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F

getcontext().prec=80


def check(c):
    if not c:
        raise ValueError("failed bound")


def reject(test):
    try:
        test()
    except ValueError:
        return
    raise RuntimeError("false control accepted")


def constants():
    # q0 <= d, q1 >= q0 + 2d/9.
    check(F(11,9) > F(11,10)**2)
    theta = F(1,10**8)   # (A/T)/eps^2
    r = F(1,4)**2*theta
    check(F(1,100)/r == 16*10**6)
    S = 6*F(1,10**6)+16*r
    check(S<=F(7,10**6))
    Cu = 6*S+12*121*r
    check(Cu <= F(5,10**5) and Cu/8 < F(1,100)**2)
    # Use sqrt(8) < 3 and sqrt(S)<0.003 instead of decimal square roots.
    check(S<F(3,1000)**2)
    b = (121*theta+F(2+33,10000)+22*F(3,1000)*F(1,10000)
         + 100*S*theta)
    check(b<F(1,100))
    # Lower proof surplus in small steps, including M=8.
    check((1-F(4,8))*F(4,5)**2-F(1,16)>F(1,4))
    check(F(1,6)*(1-F(3,10))**2+F(1,10)>=F(1,6))
    print("Rational ceilings on S, control energy and mean abs-log / eps:",S,Cu,b)


def solve_ode(a,b,h,z0,rhs):
    # z' = -(a - b t) z + rhs on [0,h]. Sum Taylor coefficients
    # for z(h t) evaluated at t=1. Independent of the paper's integrals.
    x = z0
    y = h*(rhs-a*x)
    total=x+y
    for n in range(2,141):
        x,y = y,(b*h*h*x-a*h*y)/n
        total+=y
    check(abs(y)<D('1e-44'))
    return total


def one_grid(M,h):
    T=M*h
    v=D(1)/3
    q=D(1)/3
    mean=prior=frob=D(0)
    n=0
    for k in range(M):
        lam=D(2)*(M-k)/M
        slope=D(2)/T
        B=solve_ode(lam,slope,h,D(1),D(-1))
        w=solve_ode(2*lam,2*slope,h,D(0),D(2))
        # F from the homogeneous response and B from a forced ODE.
        F=(-(lam-slope*h/2)*h).exp()-B
        check(B*B*q+w-q >= (1-D(4)/M)*F**2-D("1e-44"))
        if h<D(".1"):
            check(B>=(-5*h).exp() and w>=h and v>=D(1)/6)
            if M>=8 and T*h>=32:
                check(B*B*q+w-q-2/D(M)>=h*h/4)
        if h>=D(".1"):
            check(F>=(1-D("-.2").exp())/2-D("1e-44"))
        mean+=v/M
        frob+=v*v+2*prior
        prior=B*B*(prior+v*v)
        v=B*B*v+w
        q=D(1)/(1+lam-slope*h)
        n+=1
    varnorm=frob/(M*M)
    check(varnorm>=mean**2/M-D("1e-44"))
    if h<D(".1"):
        check(varnorm>=sum((-10*h*l).exp() for l in range(M//2+1))/(72*M))
    return n,mean,varnorm


if __name__ == "__main__":
    constants()
    cells=grids=0
    for h in map(D,("1e-8",".01",".099",".1",".2","1","2")):
        for M in (1,2,8,31,128):
            cells+=one_grid(M,h)[0]
            grids+=1
    cells+=one_grid(4000,D(".095"))[0]
    print("Exact-algorithm Gaussian grids and cells checked by Taylor recurrences:",grids+1,cells)
    # Reject three changes to the one-step argument.
    h=D(".1")
    lam,slope=D(2),D(2)/8/h
    B=solve_ode(lam,slope,h,D(1),D(-1))
    w=solve_ode(2*lam,2*slope,h,D(0),D(2))
    k=(-(lam-slope*h/2)*h).exp()
    reject(lambda: check(k-B==h))             # ignores the continuous linear force
    reject(lambda: check(B*B/3+w<=D(1)/3))    # spurious one-step stationarity
    reject(lambda: check((1-D(4)/8)*D(".64")-D(1)/16>=D(".30")))
    print("Three false variants rejected.")
