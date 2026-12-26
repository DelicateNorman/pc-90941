---
title: "The sharp cubic accuracy exponent for uniform-grid annealed importance sampling"
author: "Xinglang Zhang and Zhiqing Cui"
date: "26 December 2026"
geometry: margin=26mm
fontsize: 11pt
---

# Theorem

Consider Phase 2 in PC-90941, with exact initial normalizer and sample, one trajectory, and the linear schedule of Guo, Tao and Chen [1, Eq. (10)]. Assume $V\in C^2(\mathbb R^d)$, $-\beta I\preceq\nabla^2V\preceq\beta I$, $\nabla V(0)=0$, and $\pi_1\propto e^{-V}$ is a probability law with finite second moment. Assume
$$
 \pi_\theta(dx)=Z_\theta^{-1} e^{-V(x)-\beta(1-\theta)|x|^2}\,dx,
 \qquad 0\le\theta\le1,
$$
is absolutely continuous in $W_2$ with action at most $\mathcal A_1$, a supplied upper bound. For $0<\varepsilon\le1/4$, use physical time and step count
$$
 T_{\rm phys}=10^8\mathcal A_1\varepsilon^{-2},\qquad
 M=\left\lceil10^{15}\sqrt d\,(\beta\mathcal A_1)^{3/2}
              \varepsilon^{-3}\right\rceil.                         \tag{1}
$$
Then the probability of relative error at most $\varepsilon$ is at least $3/4$, uniformly over the class. Conversely, even for the fixed one-dimensional standard Gaussian target, every successful choice of horizon uses $M=\Omega(\varepsilon^{-3})$ as $\varepsilon\downarrow0$. Thus $\alpha_\varepsilon^*=3$. The upper-bound constants allow slack.

**Idea.** We compare the actual algorithm to a continuous controlled process. Its difference from an auxiliary sequence of stationary diffusions contracts linearly, with jumps at the grid boundaries and a signed gradient error within each step. Reversibility controls the accumulated signed error through the Hessian bound. This yields an energy cost of order $dTh^2$ for the discretization, where $h=T/M$ in scaled units. All transports and stationary diffusions below serve only in the proof.

## Scaled problem

Change space to $\sqrt\beta\,x$ and time to $\beta t$. The transformed potential is $V(\cdot/\sqrt\beta)$, the work and normalizer ratio are unchanged, and the action bound becomes $A=\beta\mathcal A_1$. Use $V$ for the transformed potential, $g=\nabla V$, $f(x)=|x|^2$, $\lambda(\theta)=2(1-\theta)$, and $U_\theta=V+\lambda(\theta)f/2$. Then $g$ is 1-Lipschitz. Write
$$
 T=10^8 A/\varepsilon^2,\qquad M=\lceil10^3\sqrt d\,T^{3/2}\rceil,
 \qquad h=T/M,\qquad t_k=kh .
$$
The continuous interpolation of the specified chain starts at $Z(0)\sim\pi_0$ and on $[t_k,t_{k+1})$ solves
$$
 dZ(t)=[-g(Z(t_k))-\lambda(t/T)Z(t)]\,dt+\sqrt2\,dB(t).
                                                                    \tag{2}
$$
Here $Z(t)$ denotes the process, while $Z_\theta$ denotes a normalizer. The log relative estimate is exactly
$$
 \log(\widehat Z/Z_1)=
 \frac1M\sum_{k=0}^{M-1}f(Z(t_k))-\log(Z_1/Z_0).                    \tag{3}
$$
In particular the step uses the continuously varying linear force and the work uses left endpoints.

# Consequences of the action bound

Set $q(\theta)=\pi_\theta f$ and $m_*^2=q(1)$. At $\theta<1$ the additional Gaussian factor gives all polynomial moments. Differentiation, followed by dominated convergence at the endpoint for $q$ and $Z_\theta$, gives
$$
 q'(\theta)=\operatorname{Var}_{\pi_\theta} f,\qquad
 \log(Z_1/Z_0)=\int_0^1 q(\theta)\,d\theta .
$$
For $X\sim\pi_\theta$, $\theta<1$, let $H=X\cdot\nabla U_\theta(X)$. Integration by parts gives $\mathbb EH=d$ and
$$
 \operatorname{Cov}(f,H)=2q,\qquad
 \operatorname{Var}(H)=d+\mathbb E[X^\top\nabla^2U_\theta(X)X]
 \le d+3q .
$$
Indeed $\mathbb E[(H-d)\phi(X)]=\mathbb E[X\cdot\nabla\phi(X)]$ for $\phi=1,f,H$, by cutoff. Since $\nabla U_\theta(0)=0$, we have $q\ge d/3$, and $q(0)\le d$ by $\nabla^2 U_0\succeq I$. Thus $q'\ge4q^2/(d+3q)\ge2d/9$. The difference of the endpoint root mean squares is at most the Wasserstein length. Consequently
$$
 \sqrt A\ge m_*-\sqrt{q(0)}
 \ge(\sqrt{11/9}-1)\sqrt d\ge\sqrt d/10,\qquad
 m_*\le11\sqrt A.                                                   \tag{4}
$$
In particular $h\le1$ and (1) is $O(d\beta^2\mathcal A_1^2\varepsilon^{-3})$ including the ceiling, as required by the question.

Let $a(\theta)=|\dot\pi|_\theta$ where the metric derivative exists. For every such interior point with finite derivative and $\phi\in C_c^\infty$,
$$
 |\pi_\theta[(f-q(\theta))\phi]|\le a(\theta)
          (\pi_\theta |\nabla\phi|^2)^{1/2}.                         \tag{5}
$$
Indeed, differentiate $\pi_\theta\phi$. In an optimal coupling with $\pi_{\theta+u}$, Taylor expansion at the first coordinate bounds the absolute difference of expectations by the gradient norm times $W_2$ plus $\|\nabla^2\phi\|_\infty W_2^2/2$. Divide by $|u|$ and take the limit.

Choose a point $\xi_k$ in the interior of each cell $(k/M,(k+1)/M)$ at which (5) holds and $a_k^2=a(\xi_k)^2$ is at most twice the cell average of $a^2$. Such points exist by integrability and almost-everywhere metric differentiability. Put $\mu_k=\pi_{\xi_k}$, $q_k=q(\xi_k)$, $\lambda_k=\lambda(\xi_k)$. We have
$$
 h\sum_{k=0}^{M-1}a_k^2\le2TA,\qquad
 \left|\frac1M\sum_k q_k-\log(Z_1/Z_0)\right|\le m_*^2/M.           \tag{6}
$$
The second bound follows from monotonicity. No fourth moment of $\pi_1$ is needed.

# Stationary segments and two estimates

Sample $Y(0)\sim\pi_0$. Couple it optimally in quadratic cost to $X(0)\sim\mu_0$. On each interval $[t_k,t_{k+1})$ run
$$
 dX(t)=[-g(X(t))-\lambda_kX(t)]\,dt+\sqrt2\,dB(t).
$$
At $t_k$ for $k\ge1$ with $k<M$, transport $X(t_k-)$ to $X(t_k)$ using an optimal coupling of $\mu_{k-1},\mu_k$, sampled conditionally on the incoming point with fresh randomness. Use fresh Brownian increments after each boundary. Write $J_0=X(0)-Y(0)$ and $J_k=X(t_k)-X(t_k-)$ for $1\le k<M$. Absolute continuity in $W_2$ gives $W_2(\pi_u,\pi_v)\le\int_u^v a$ for $u\le v$. The successive parameter intervals starting at zero are disjoint up to endpoints and of length at most $2/M$. Hence
$$
 \sum_k\mathbb E|J_k|^2/h\le2A/T .                                   \tag{7}
$$

The segments are stationary and reversible with respective laws $\mu_k$. For completeness, on a segment with potential $U=U_{\xi_k}$, the path law up to time $h$, restricted to paths staying inside a ball, has density proportional to
$$
 \exp\left\{-\tfrac12[U(X(0))+U(X(h))]
       +\int_0^h(\tfrac12\Delta U-\tfrac14|\nabla U|^2)(X(t))\,dt\right\}
$$
against Brownian motion of variance rate 2 with Lebesgue initial measure, under the same restriction and using times measured from the start of this segment. This follows by stopped Girsanov and Itô's formula. The latter Brownian measure is reversal invariant by symmetry of its transition densities. Increasing the balls proves reversibility since the drift is globally Lipschitz, and using any shorter duration proves stationarity. Thus the reversed sequence runs stationary segments in reverse order, with the boundary couplings disintegrated in the other direction. This follows by factoring the chain of segment laws and boundary kernels, or by conditional independence of the past and future given each boundary state.

## Signed increments

Write $L_k=\Delta-\nabla U_{\xi_k}\cdot\nabla$. Within each segment, use the continuous path up to the **pre-jump** endpoint. For scalar or vector functions $F_k$ and piecewise smooth deterministic weights $b(t)$, define
$$
 I=\sum_k\int_{t_k}^{t_{k+1}} b(t)\,dF_k(X(t))
$$
by integration by parts within each smooth subinterval, excluding all boundary jumps. Then
$$
 \mathbb E|I|^2\le
 2\sum_k\int_{t_k}^{t_{k+1}} b(t)^2\,dt\,
     \mu_k\|\nabla F_k\|_{\rm HS}^2.                                 \tag{8}
$$
Here the matrix norm is the Hilbert–Schmidt norm, or the Euclidean norm for scalar functions. For smooth compactly supported functions the forward Itô decomposition is $I=D+M^+$, where $D=\sum_k\int bL_kF_k(X)\,dt$. In reverse time, with the weights reversed, $-I=D+M^-$. Each martingale sum has second moment equal to the right side of (8), by stationarity and orthogonality across segments in its own time direction. Therefore $I=(M^+-M^-)/2$ satisfies (8). Also
$$
 \mathbb E|D|^2\le
 2\sum_k\int_{t_k}^{t_{k+1}} b(t)^2\,dt\,
     \mu_k\|\nabla F_k\|_{\rm HS}^2                                  \tag{9}
$$
since $D=-(M^++M^-)/2$. The two martingales need not be independent. Bound (8) applies to $F_k=f$ and $F_k=g$ by truncation and mollification. The functions and their first derivatives converge in $L^2(\mu_k)$, which suffices by stationarity and deterministic integration by parts. This avoids differentiating $g$ twice.

## Centered time averages

We claim
$$
 \mathbb E\left|\sum_k\int_{t_k}^{t_{k+1}}(f(X(t))-q_k)dt\right|^2
 \le 2h\sum_k a_k^2.                                                \tag{10}
$$
For one segment write $\mu=\mu_k$, $L=L_k$, $r=f-q_k$. For each $\delta>0$ the image of $C_c^\infty$ under $\delta-L$ is dense in $L^2(\mu)$. To verify this, suppose $w\in L^2(\mu)$ is orthogonal to the image. With $p$ the density of $\mu$, $u=pw$ satisfies $\Delta u=\delta u-\operatorname{div}(u\nabla U)$ distributionally. For each smooth compact cutoff $\chi$, $\Delta(\chi u)$ is the divergence of an $L^2$ vector plus an $L^2$ function, by the product rule. Fourier transformation on frequencies of norm at least one, and $\chi u\in L^2$ on the remaining frequencies, give $\chi u\in H^1$. Thus $w\in H^1_{\rm loc}$ and $\operatorname{div}(p\nabla w)=\delta pw$. Testing with $\chi^2w$ by local approximation gives
$$
 2\delta\int\chi^2w^2d\mu+\int \chi^2|\nabla w|^2 d\mu\le4\int w^2|\nabla\chi|^2d\mu.
$$
Cutoffs equal to one on balls of radius $R$ and with gradients $O(1/R)$ imply $w=0$.

Choose $\phi_\delta\in C_c^\infty$ with $\|(\delta-L)\phi_\delta-r\|_{L^2(\mu)}\le\delta$. By integration by parts and (5), using norms in $L^2(\mu)$,
$$
 E_\delta^2:=\delta\|\phi_\delta\|^2+\|\nabla\phi_\delta\|^2
 \le a_k\|\nabla\phi_\delta\|+\delta\|\phi_\delta\|
 \le (a_k+\sqrt\delta)E_\delta .
$$
Thus $-L\phi_\delta\to r$ in $L^2(\mu)$ and $\limsup_{\delta\downarrow0}\|\nabla\phi_\delta\|\le a_k$. Apply (9) to these functions separately chosen for the finitely many segments with $b=1$, then take the limit by stationarity. This proves (10).

Write $\mathcal W(X)=M^{-1}\sum_k f(X(t_k))$. On each segment the difference between the integrated $f$ and its left rectangle equals $\int_{t_k}^{t_{k+1}}(t_{k+1}-t)\,df(X(t))$. By (8), $\mu_k|\nabla f|^2=4q_k$, and (6), (10),
$$
 \mathbb E|\mathcal W(X)-\log(Z_1/Z_0)|
 \le \frac{m_*^2 h}{T}+2\sqrt{A/T}+\sqrt{8}\,h m_*/\sqrt T .       \tag{11}
$$

# A controlled version of the specified algorithm

On the same probability space, keep $Y$ continuous across the boundaries. Starting at the initial point already drawn, define on each segment
$$
 dY(t)=[-g(X(t_k))-\lambda_k X(t)-(Y(t)-X(t))]dt+\sqrt2\,dB(t).
$$
Write $D(t)=Y(t)-X(t)$. For $t$ in segment $k$, it has derivative $-D(t)+g(X(t))-g(X(t_k))$ and jumps by $-J_k$ at each grid point, including the initial discrepancy. Thus
$$
 D(t)= R(t)-\sum_{t_j\le t} e^{-(t-t_j)}J_j,\qquad
 R(t)=\int_0^t e^{-(t-u)}[g(X(u))-g(X(t_{\lfloor u/h\rfloor}))]du .
$$
The endpoint $u=T$ is immaterial. For fixed $t$ the integral $R(t)$ equals the quantity $I$ in (8) for $F_k=g$ and the deterministic weights
$$
 b_t(r)=\mathbf 1_{\{r<t\}}
 \int_r^{\min(t,t_{k+1})} e^{-(t-u)}du,
 \qquad t_k\le r<t_{k+1}.
$$
This identity is integration by parts on individual segments. Since $b_t(r)\le h\exp(-(t-r-h)_+)$ for $r<t$, we have $\int b_t^2\le h^2(h+1/2)$. The Hessian bound gives $\|\nabla g\|_{\rm HS}^2\le d$. Therefore
$$
 \mathbb E|R(t)|^2\le 3dh^2 .                                        \tag{12}
$$
In particular there is no division by $h$ in (12).

By Cauchy–Schwarz and $h/(1-e^{-h})\le2$,
$$
 \mathbb E|D(t)|^2\le 6dh^2+
 4\sum_{t_j\le t}e^{-(t-t_j)}\mathbb E|J_j|^2/h .
$$
Each exponential has integral at most one from its start to $T$ and sum multiplied by $h$ at most two over the grid from its start. By (7),
$$
 \max\left\{\int_0^T\mathbb E|D(t)|^2dt,\ h\sum_{k=0}^{M-1}\mathbb E|D(t_k)|^2\right\}
 \le S:=6dTh^2+16A/T .                                                \tag{13}
$$
Consequently
$$
 \mathbb E|\mathcal W(Y)-\mathcal W(X)|\le
 2m_*\sqrt{S/T}+S/T.                                                 \tag{14}
$$

The extra drift of $Y$ relative to the algorithm (2), evaluated on $Y$'s own history, is
$$
 u(t)=g(Y(t_k))-g(X(t_k))+(\lambda(t/T)-1)D(t)
        +(\lambda(t/T)-\lambda_k)X(t).
$$
This is an adapted control in the joint filtration. Since $|\lambda-1|\le1$ and $|\lambda(t/T)-\lambda_k|\le2h/T$ on the step, (13) gives
$$
 \mathbb E\int_0^T |u(t)|^2dt\le 6S+12h^2m_*^2/T =: C_u .            \tag{15}
$$

To transfer probabilities, the total variation distance between the laws of $Y$ and $Z$ on continuous paths is at most $\sqrt{C_u/8}$. Here are details allowing the additional randomness and avoiding an exponential moment assumption. Stop the control when its integrated squared norm reaches $n$, using the uncontrolled drift on the resulting process's own history thereafter. This process $Y_n$ agrees with $Y$ up to the stop. Define a new probability by the stochastic exponential with integrand $-u/\sqrt2$ stopped at that time against $B$. Its bounded quadratic variation gives a true martingale. Under the new probability the shifted noise is Brownian, the initial law is unchanged and $Y_n$ solves (2), which is uniquely solvable stepwise. The relative entropy from the original probability to the new probability is one quarter of the expected stopped control energy under the original probability, by taking expectations of the negative log density. Data processing and Pinsker's inequality give the stated bound for $Y_n$. Its law converges in total variation to that of $Y$ since the stop probability is at most $C_u/n$.

# Accuracy of the upper bound

From (1), (4), $A/T=10^{-8}\varepsilon^2$, $T\ge16\cdot10^6$, and $dTh^2\le10^{-6}$. Thus $S\le7\cdot10^{-6}$ and $C_u\le5\cdot10^{-5}$. The sum of the right sides of (11) and (14) is less than $\varepsilon/100$. Indeed, after division by $\varepsilon$, upper bounds on the five terms are respectively
$$
 121\cdot10^{-8},\quad 2\cdot10^{-4},\quad
 11\sqrt8\cdot10^{-4},\quad
 22\sqrt{7\cdot10^{-6}}\cdot10^{-4},\quad
 7\cdot10^{-6}\cdot10^{-8}\cdot100 .
$$
Markov's inequality gives probability at most $1/50$ for an absolute log error exceeding $\varepsilon/2$ under $Y$. Transferring to (2) adds at most $\sqrt{5\cdot10^{-5}/8}<1/100$. An absolute log error at most $\varepsilon/2$ implies relative error at most $\varepsilon$ on the prescribed range. This proves the upper bound with room in the success probability.

The proof uses the parameters in (1) independently of the individual potential. The only oracle calls in sampling are the $M$ prescribed gradient evaluations. At comparable accuracy the second term in the previous upper bound [1, Theorem 4] carried $d\beta^2\mathcal A_1^2\varepsilon^{-4}$. The present estimate has exponents $1/2,3/2,3/2$ on $d,\beta,\mathcal A_1$ and exponent $3$ on inverse accuracy, for the exact initialization and linear schedule specified here. It concerns no other phase or schedule. In particular the asymptotic bounds for MALA and random-walk Metropolis transitions in [2, Table 1] address different kernels.

# Matching lower bound for the same algorithm

Take $d=\beta=m=1$ and $V(x)=x^2/2$. Here $\pi_\theta$ is centered Gaussian of variance $q(\theta)=1/(3-2\theta)$. The positive rescaling coupling is optimal by Cauchy–Schwarz. Thus the action is $\int_0^1(3-2\theta)^{-3}d\theta=2/9$, and $L=\log(Z_1/Z_0)=\frac12\log 3$. We allow **any** $T>0$ and $M\ge1$ in this section and write $h=T/M$, $\zeta_k=Z(t_k)$ for the algorithm states, and $Q=M^{-1}\sum_{k<M}\zeta_k^2$. We show that for all sufficiently small accuracies any successful choice satisfies $M\ge c\varepsilon^{-3}$ with a fixed $c>0$.

## Success controls both fluctuations and bias

Let $w_i$ be the eigenvalues of $\operatorname{Cov}(\zeta_0,\ldots,\zeta_{M-1})/M$, and $\nu^2=\sum_i w_i^2>0$. The states are jointly centered Gaussian, so $Q$ has the law of $\sum_iw_i G_i^2$ for independent standard Gaussians. Its characteristic function satisfies
$$
 |\varphi_Q(t)|=\prod_i(1+4t^2w_i^2)^{-1/4}
 \le(1+4t^2\nu^2)^{-1/4}.
$$
Success implies $|Q-L|\le2\varepsilon$ on an event of probability at least $3/4$. With a separate standard Gaussian $G$, Fourier smoothing gives
$$
 \tfrac34\le e^{1/2}\mathbb E\exp(-(Q-L)^2/(8\varepsilon^2))
 \le e^{1/2}\mathbb E|\varphi_Q(G/(2\varepsilon))|
 \le e^{1/2}\sqrt{\varepsilon/\nu}\,\mathbb E|G|^{-1/2}.
$$
The last expectation is finite, so $\nu=O(\varepsilon)$. Since $\operatorname{Var} Q=2\nu^2$, Chebyshev's inequality and intersection with the success event give $|\mathbb EQ-L|=O(\varepsilon)$. Hence $\sqrt M\,\nu\ge\sum_i w_i=\mathbb EQ$ forces $M=\Omega(\varepsilon^{-2})$. These constants are uniform in the horizon.

## One-step variance surplus

For the step starting at $t_k$ use the local functions
$$
 \lambda_k^0(r)=2(1-(t_k+r)/T),\quad
 K(r)=\exp\left(-\int_r^h\lambda_k^0(v)dv\right),\quad
 F=\int_0^h K(r)dr,\quad G_2=\int_0^h K(r)^2dr.
$$
Equation (2) gives $\zeta_{k+1}=B_k \zeta_k+\eta_k$ with $B_k=K(0)-F$, and independent Gaussian innovations of variance $2G_2$. Put $a_k^0=1+\lambda_k^0(0)$, $q_k^0=1/a_k^0$, $v_k=\mathbb E \zeta_k^2$ and $e_k=v_k-q_k^0$. Since $1-K(r)=\int_r^h\lambda_k^0(v)K(v)dv$, we have
$$
 B_k=1-bF,\quad a_k^0-2/M\le b\le a_k^0,\qquad
 2(F-G_2)\le\lambda_k^0(0) F^2 .
$$
Here $b$ is the $K$-weighted average of $1+\lambda_k^0$. The last bound integrates over the triangle $r\le v$ and uses monotonicity of $\lambda_k^0$. Consequently
$$
 B_k^2 q_k^0 + 2G_2-q_k^0
 \ge 2(1-b/a_k^0)F+(b^2/a_k^0-\lambda_k^0(0))F^2
 \ge(1-4/M)F^2,
$$
using $((a_k^0)^2-b^2)/a_k^0\le4/M$. Since $0\le q_{k+1}^0-q_k^0\le2/M$,
$$
 e_{k+1}\ge B_k^2 e_k+(1-4/M)F^2-2/M,\qquad e_0=0 .                 \tag{16}
$$
If $h\ge1/10$, then $F\ge(1-e^{-2h})/2\ge(1-e^{-1/5})/2>0$. Since $M\to\infty$, (16) implies $e_k$ is bounded below by a positive constant for all $k\ge1$ at sufficiently small accuracy. This contradicts $|\mathbb EQ-L|=O(\varepsilon)$ because $M^{-1}\sum_{k<M}q_k^0$ differs from $L$ by at most $1/M$. Thus $h<1/10$ for all sufficiently small $\varepsilon$.

## Time and step constraints

Now $B_k\ge 1-3h\ge e^{-5h}$, and $2G_2\ge 2h e^{-4h}\ge h$. Starting from $v_0=1/3$, induction using $(1-3h)^2/6+h\ge1/6$ gives $v_k\ge1/6$. For $j\ge i$,
$$
 \operatorname{Cov}(\zeta_i,\zeta_j)=v_i\prod_{k=i}^{j-1}B_k
 \ge \tfrac16 e^{-5h(j-i)}.
$$
Summing the squared entries of the covariance matrix divided by $M^2$ yields
$$
 \nu^2\ge\frac1{72M}\sum_{l=0}^{\lfloor M/2\rfloor}e^{-10hl}
 \ge\frac{c_0}{1+T}
$$
with an absolute $c_0>0$, by restricting to $l\le\min(M/2,1/(10h))$. Thus $T=\Omega(\varepsilon^{-2})$.

If $Th<32$, we already have $h=O(\varepsilon^2)$. Otherwise $2/M\le h^2/16$. For $M\ge8$ the bound $F\ge he^{-2h}\ge4h/5$ shows that the last two terms of (16) together are at least $h^2/4$. Iterating with $B_k^2\ge e^{-10h}$, all $e_k$ are nonnegative and for $M/2\le k<M$,
$$
 e_k\ge\frac{h^2}{4}\frac{1-e^{-10hk}}{1-e^{-10h}}
 \ge\frac{h}{40}(1-e^{-5T}).
$$
Hence $\mathbb EQ-L\ge c_1 h-1/M$ for an absolute $c_1>0$ at sufficiently small accuracy. The bias estimate forces $h=O(\varepsilon)$. In both cases $M=T/h=\Omega(\varepsilon^{-3})$.

At this fixed admissible parameter tuple even an arbitrary fixed power of the logarithm in PC-90941 cannot bridge the gap between any exponent below 3 and this lower bound. Together with (1) we conclude $\alpha_\varepsilon^*=3$.

# References

[1] W. Guo, M. Tao and Y. Chen, *Complexity Analysis of Normalizing Constant Estimation: from Jarzynski Equality to Annealed Importance Sampling and beyond*, [arXiv:2502.04575v3](https://arxiv.org/abs/2502.04575v3), 2026. See Eq. (10), Algorithm 1, Theorem 4 and Appendix D.

[2] A. R. Patel, T. Campbell and A. Bouchard-Côté, *Densely Annealed Importance Sampling: Asymptotic Normality, Adaptive Schedules and Parallel-in-Time Implementation*, [arXiv:2612.40430v1](https://arxiv.org/abs/2612.40430v1), 2026. See Table 1.
