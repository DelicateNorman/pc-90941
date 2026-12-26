"""OU covariance checks independent of the martingale estimates, in scaled units."""
from decimal import Decimal as D, getcontext

getcontext().prec = 70
ONE = D(1)
TOL = D("1e-52")


def check(ok):
    if not ok:
        raise ValueError("failed covariance check")


def reject(test):
    try:
        test()
    except ValueError:
        return
    raise RuntimeError("false control accepted")


def integral(r, t):
    """Integral of exp(-r u) from zero to t."""
    return (1-(-r*t).exp())/r


def evolve(v, c, s, a, t):
    """v=E[D^2], c=E[DX]. Exact solution driven by the same Gaussian noise."""
    p, r = (-t).exp(), (-a*t).exp()
    if a == 1:
        F = t*p
        IF2 = (1-p*p*(1+2*t+2*t*t))/4
        IFX = (1-p*p*(1+2*t))/4
    else:
        F = (p-r)/(a-1)
        IF2 = (integral(2,t)-2*integral(1+a,t)+integral(2*a,t))/(a-1)**2
        IFX = (integral(1+a,t)-integral(2*a,t))/(a-1)
    C = F-(1-p)
    # D(t)=p D(0)+s C X(0)+sqrt(2) s times the noise integral of F.
    # X(t)=r X(0)+sqrt(2) times the exponential noise integral.
    return (p*p*v+s*s*(C*C/a+2*IF2)+2*p*s*C*c,
            p*r*c+r*s*C/a+2*s*IFX)


def quadratic(s, h, M):
    # V(x)=s x^2/2, grid midpoint choices.
    T = h*M
    A = (1/s**2-1/(s+2)**2)/4
    mean_log = ((s+2)/s).ln()/2
    a_prev = s+2
    v = c = sample = accumulated_jump = total_jump = D(0)
    var_time = past_integral = bound_time = D(0)
    mean_sample = D(0)
    samples = 0
    for k in range(M):
        a = s+2-D(2*k+1)/M
        # Optimal transport by the positive scaling factor gamma.
        gamma = (a_prev/a).sqrt()
        jump = (1-gamma)**2/a_prev
        v = v+2*(1-gamma)*c+jump
        c = gamma*(c+(1-gamma)/a_prev)
        accumulated_jump += jump/h
        total_jump += jump/h
        sample += h*v
        mean_sample += 1/a/M
        # Var of integrated x^2 via Cov(X^2,Y^2)=2 Cov(X,Y)^2.
        # The standardized X is continuous across the transports.
        b = integral(2*a,h)
        var_time += 2*(h-b)/a**3 + 4*b/a*past_integral
        past_integral = past_integral*(-2*a*h).exp()+b/a
        bound_time += 2*h/a**3
        for j in (0, 1, 2, 3, 4):
            u = h*j/4
            w, z = evolve(v,c,s,a,u)
            check(w >= -TOL and w/a >= z*z-TOL)
            check(w <= 6*h*h+4*(-u).exp()*accumulated_jump+TOL)
            samples += 1
        v,c = w,z
        a_prev = a
        accumulated_jump *= (-h).exp()
    check(abs(mean_sample-mean_log) <= 1/s/M)
    check(total_jump <= 2*A/T)
    check(sample <= 6*T*h*h+16*A/T)
    check(var_time <= bound_time+TOL and bound_time <= 2*T*A+TOL)
    check(A >= ONE/100 and 1/s <= 121*A)
    return samples, var_time/bound_time


if __name__ == "__main__":
    cases = points = 0
    ratios=[]
    for s in (ONE,ONE/2,ONE/10,ONE/1000):
        for h in (ONE,ONE/8,ONE/128,ONE/10**9):
            for M in (1,2,7,16,63,128):
                n, ratio = quadratic(s,h,M)
                points += n
                ratios.append(ratio)
                cases += 1
    # For constant-rate stationary OU with rate one, integrated X^2 has
    # variance 2t-1+exp(-2t). A factor-one substitute for (10) fails.
    t = D(4)
    reject(lambda: check(2*t-1+(-2*t).exp() <= t))
    # Ignoring transport of the first marginal already violates D(0)=0.
    reject(lambda: check((ONE/3).sqrt()==(ONE/2).sqrt()))
    # A missing factor of 2 in (8) fails for small OU increments.
    u = ONE/100
    reject(lambda: check(2*(1-(-u).exp()) <= u))
    print("OU grids and segment time points:",cases,points)
    print("Largest centered-time variance / bound:",str(max(ratios))[:16])
    print("Three false variants rejected.")
