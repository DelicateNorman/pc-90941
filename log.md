# Verification and work log

26 December 2026 UTC. See also [selected timestamped actions](trace/actions.jsonl).

## Scope and status

The official problem card listed PC-90941 as open. The acceptance thread for #8114 narrows the task to the exponent in uniform-grid Phase 2. The article by Guo, Tao and Chen specifies the exponential integrator in (10), including the continuously varying linear force. Phase 1 is outside the question. The more recent comparison in Patel, Campbell and Bouchard-Côté, Table 1, gives asymptotic bounds for different kernels. A repository search for the problem number did not return an earlier solution.

## Proof development

The initial target was an exponent strictly below four. We used a controlled process to reduce the discrepancy between a reference path and the algorithm. In the proof the reference uses stationary diffusions, with transport between segments. Choosing one parameter strictly inside each cell gives a finite sum of squared speeds bounded by the action and provides finite polynomial moments in each segment. Each stationary segment can be read in both directions. This controls the signed integral of gradient differences even with only a bounded continuous Hessian.

The energy estimate for the centered observable needs gradient control as well as approximation in mean square. We used the shifted operator $\delta-L$ to obtain both and supplied a density argument by localization. The stopped drift comparison avoids any assumption of exponential integrability. The finite-energy estimates charge the initial transport and all internal transports. Only the controlled process is continuous across boundaries.

After obtaining the cubic upper bound, we checked the actual discretization on one fixed Gaussian target. A concentration bound for Gaussian quadratic forms forces both the standard deviation and bias of log work to be small. Within a single step the frozen gradient gives a positive variance surplus. Combining its accumulation with a lower bound on temporal correlation gives the matching obstruction for any horizon.

## Audits

1. The change of units gives scaled time $\beta T_{\rm phys}$ and scaled action $\beta\mathcal A_1$. A lower bound on action absorbs the ceiling and converts the improved exponents into the precise format in the question. The supplied action can be a strict upper bound. No tail condition beyond the assumptions on the class is added.
2. We rechecked the forward and reversed martingale signs, the treatment of each pre-jump endpoint, and the factor $1/4$ for drift-control entropy with variance rate two. We checked the Cauchy–Schwarz step for the jump discrepancy separately in continuous time and at the sampled grid points.
3. In the Gaussian segment audit the positive-scaling coupling preserves the standardized coordinate across transports. Integrating its two-time covariance gives the variance of the centered quadratic additive functional without using the proof's martingale argument. A separate two-dimensional covariance recursion follows the coupled displacement and the reference coordinate. We tested 96 grids with 17,360 segment times, including tiny steps, unit steps, and a single segment.
4. The algorithm audit computes the step multiplier and innovation variance by Taylor recurrence for the scalar mean and variance differential equations. It covers 36 grids with 5,190 cells, including large steps and a grid with $Th>32$. The universal constant checks use exact fractions. Floating calculations are diagnostics with no claim of enclosing the infinite Taylor remainder.
5. Six deliberately false variants were rejected. These reduce martingale factors, omit the initial transport, replace the linear-force integral by the step size, assume one-step stationarity of the algorithm, or overstate a small-step arithmetic margin.
6. For the lower bound the fixed tuple is $d=\beta=m=1$, $\mathcal A_1=2/9$. We checked that the large-step exclusion does not presume stability. Only after that exclusion do we use a positive lower bound on the step multiplier. A fixed logarithmic power cannot compensate for an inverse-accuracy exponent below three at this tuple.

Neither the auxiliary optimal transports nor the covariance checks change the sampling algorithm or count as its calls to the gradient oracle.
