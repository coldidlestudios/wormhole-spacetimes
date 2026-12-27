#import "style.typ": *
#show: preprint.with(
  title:"Finite-time transmission and tidal impulses | in the Damour–Solodukhin wormhole",
  short:"Finite-time transmission and tidal impulses",
  summary:[
  At resonance a symmetric Damour–Solodukhin wormhole can transmit all the power of a steady wave while passing little of a pulse on first arrival. We measure the received energy over whole round trips starting at direct arrival. We optimize over pulses whose spectra concentrate at a fixed frequency as the optical distance grows. For an electromagnetic dipole at dimensionless frequency 0.30, the limiting optimum with known round-trip phase rises from 49.923% after 114 round trips to 50.282% after 115. The first window permitting half the energy to arrive lasts 115 round trips. With fixed unknown phase, a preset pulse can guarantee at most 1.018% by that deadline. We derive a sharp bound for a sender allowed one noisy echo measurement. In the same limit, unbounded tidal coefficients act over a shrinking proper time. The relative velocity change for infinitesimally separated particles in free fall remains finite.
  ],
)

= Introduction

A steady wave can pass through a wormhole almost unattenuated even if very little of a short pulse reaches the far side on its first passage. Part of the incident field remains between the two barriers in the wave potential. Each return adds another contribution to the transmitted wave. The relative phases of these contributions determine how much energy reaches the receiver while it is listening.

Damour and Solodukhin #c(1) identified the long delay and the trapped modes of a geometry whose exterior approaches Schwarzschild. Transfer through two barriers, echoes and reflectionless solutions have since been studied in several settings #c(2,3,4,5,6). We give a sequence of examples in the electromagnetic dipole sector in which transmission is complete although the squared frequency lies below both barrier maxima.

For a pulse, both the incident bandwidth and the duration of reception enter the observable. Calculations in magnetically supported wormholes illustrate this dependence #c(7,8). We allow the transmitter to choose the waveform with a fixed budget of incident energy. Related problems include loading an optical resonator #c(9) and calculating the gain of a linear system over a finite interval #c(10). Here the receiver counts the flux escaping to the opposite infinity. Any energy still circulating at the deadline is excluded.

The same throat admits a second time-dependent measurement. Two neighboring particles in radial free fall experience large relative accelerations #c(11,12). The elapsed proper time in the region of strongest curvature decreases as the optical delay increases. The equation of geodesic deviation gives the change in the particles' relative velocity without assigning a duration to the peak.

= Geometry and field equation

Let $a$ denote the throat radius. We measure length in units of $a$ and time in units of $a/c$. A common time coordinate $t$ agrees with stationary clocks at either infinity. In terms of the dimensionless areal radius $r>=1$ the two exteriors have metric
$ frac(dif s_"spacetime"^2,a^2)=-A dif t^2+frac(dif r^2,F)+r^2 dif Omega^2, $ <ds>
where
$ F=1-frac(1,r), quad A=1-frac(1-delta,r), quad
delta=frac(lambda^2,1+lambda^2). $ <af>
We take $lambda>0$. In the signed coordinate $x$ defined by $r=1+x^2$ the radial term is $4r dif x^2$, regular at the throat.

Set the optical distance $s$ to zero at the throat. On the right $frac(dif s,dif r)=1/sqrt(A F)$, with the opposite sign on the left. The radial light speed in this coordinate is unity. On writing $r=1+delta sinh^2 y$ for signed $y$, we have
$ frac(dif s,dif y)=2r, quad s=(2-delta)y+frac(delta,2)sinh(2y). $ <dist>
The reference spheres $r=3/2$ are at $s=plus.minus b$. Evaluating @dist at $y=op("arsinh")(1/sqrt(2delta))$ gives
$ b=2 ln(1/lambda)+ln 2+1/2+o(1). $ <div>
The direct travel time between the spheres is $2b$. The geometric round-trip time is $D=4b$. As $lambda$ decreases to zero, both times diverge, although the proper distance between the spheres stays finite.

#fig("figures/dipole.svg","Two symmetric potentials with comparable maxima. The peaks move apart as the throat parameter decreases.",[Electromagnetic dipole potential at two values of $lambda$. The horizontal line gives $k^2$ for $k=0.30$. Both maxima exceed this value and the central interval allows propagation.]) <potential>

For an axial Maxwell mode of angular index $ell>=1$, take the angular vector potential to be $U(t,s) X_B$, with the other components zero. Here $X_B$ is the curl of a scalar harmonic on the unit sphere. It is divergence free and satisfies
#plain[$ D_B (D^B X^C-D^C X^B)=-L X^C, quad L=ell(ell+1). $]
In optical coordinates the time and radial part of @ds is $A(-dif t^2+dif s^2)$. In the source-free Maxwell equation the volume factor $A r^2$ cancels the inverse metrics in the time and radial terms. The angular term retains a factor $A/r^2$. With time dependence $e^(-i k t)$ and $k=omega a/c>0$, the radial amplitude satisfies
$ U''+(k^2-V)U=0, quad V(s)=frac(L A,r^2). $ <wave>
Primes in @wave denote optical derivatives. At either end the magnitude of the conserved current of a unit plane wave is $k$. The energy of an incoming pulse in this channel is proportional to $integral abs(partial_t U)^2 dif t$ at infinity.

= Stationary transmission

== Matching at the throat

Translate the right half to $z=s-b$, keeping its potential $W_lambda (z)=V(z+b)$ for $z>=-b$ and setting it to zero to the left of the cut. Denote the transmission amplitude by $tau_lambda$ and the reflection amplitude for incidence from the throat side by $rho_lambda$. The phases refer to the basis $e^(plus.minus i k z)$. Reciprocity gives the same transmission in either direction. Flux conservation gives the one-barrier power
$ P_lambda=abs(tau_lambda)^2=1-abs(rho_lambda)^2. $ <power>

At the cut, two free plane waves span all possible values of $U$ and $U'$. This remains true when $V(0)>0$. The continuation to zero defines a basis for joining the two halves without adding any length to the geometry. With unit incidence from the left, let $h$ be the rightward amplitude just inside the first barrier, referred to the left reference sphere. Matching the field and its derivative to those of the reflected half gives
#plain[$ h=tau_lambda+rho_lambda^2 e^(i k D) h, quad
t_lambda=tau_lambda e^(2i k b) h. $]
The full transmission amplitude and transmitted power fraction are therefore
$ t_lambda=frac(tau_lambda^2 e^(2i k b),1-rho_lambda^2 e^(i k D)), $ <ampl>
$ T_lambda=frac(P_lambda^2,P_lambda^2+4(1-P_lambda)sin^2 (psi_lambda/2)), $ <trans>
where $psi_lambda=D k+2 arg rho_lambda$ is the round-trip phase. If $rho_lambda=0$, the transmitted power fraction is unity. Otherwise it reaches unity when $psi_lambda$ is a multiple of $2pi$. The phase of each reflection enters this condition.

#fig("figures/linewidth.svg","Power peaks at frequency 0.30 for both throats. The longer throat has the narrower line.",[Full two-ended power for the dipole near $k=0.30$. The dotted line marks half power. The two values of $b$ correspond to the second and fifth rows of @resonances.]) <line>

== Resonances below both maxima

For $ell=1$ the limiting barrier frequency is $sqrt(8/27) approx 0.544$. At $k=0.30$ both barriers have a forbidden region, with an allowed interval between them (@potential). Varying $lambda$ at this fixed frequency brings the returning waves into phase. The widths in @resonances are measured by varying $k$ at fixed $lambda$ (@line).

#tab([Dipole resonances at $k=0.30$. Each unrounded $lambda_*$ gives unit transmission to the precision shown in the calculation record. The middle column uses $1.1lambda_*$ at the same frequency. The last column gives the full separation of the nearest half-power frequencies at $lambda_*$.],(1.28fr,1fr,.84fr),
([$lambda_*$],[$T_(1.1lambda_*)$],[$Delta k$]),
[$0.07771640$],[0.0047341],[0.001469],
[$0.00629989$],[0.0079827],[0.000901],
[$0.00046016$],[0.0080321],[0.000618],
[$3.35688 times 10^(-5)$],[0.0080325],[0.000470],
[$2.44881 times 10^(-6)$],[0.0080325],[0.000379]) <resonances>

A frequency scan needs a step well below these widths to find the peaks. The barrier height changes by order $lambda^2$ near the limit. The optical distance in @div changes without bound. Setting $lambda=0$ in the exterior equation removes the return path.


== The single exterior and the two-ended limit

At fixed $r>1$, the translated coordinate
#plain[$ z_lambda (r)=integral_(3/2)^r frac(dif v,sqrt(A(v)F(v))) $]
converges to the Schwarzschild value. Monotonicity gives convergence of the inverses at finite $z$, and the cut recedes to $-infinity$. Thus $W_lambda$ converges pointwise to the single exterior potential $W_0=frac(L F,r^2)$. Its integral satisfies
$ integral_RR W_lambda dif z
=L integral_1^infinity frac(1,r^2)sqrt(1+frac(delta,r-1))dif r
-> L. $ <area>
The integrand at $delta=1$ gives an integrable upper bound. Since $integral_RR W_0 dif z=L$, applying dominated convergence to $min(W_lambda,W_0)$ proves $norm(W_lambda-W_0)_1 -> 0$.

For a potential $W$, variation of the coefficients of $e^(plus.minus i k z)$ gives the first-order system
#plain[$ bold(c)'=frac(W,2i k) mat(1,e^(-2i k z);-e^(2i k z),-1) bold(c). $]
Its integral equation bounds the transfer norm by $exp(norm(W)_1/k)$. Subtracting the two integral equations bounds the transfer difference by a constant times $norm(W_lambda-W_0)_1$ on each compact band in $k>0$. Flux conservation bounds the modulus of the transmission denominator from below by unity. The amplitudes $tau_lambda,rho_lambda$ therefore converge uniformly on such bands to continuous functions $tau,rho$, with $P=abs(tau)^2>0$.

At fixed $k$ with $P<1$ the reflection amplitude has a nonzero limit. Choose a continuous argument near that limit. The same integral argument gives continuity at positive $lambda$. As $lambda$ tends to zero, $D k+2 arg rho_lambda$ crosses every sufficiently large phase. By @trans the set of subsequential limits of $T_lambda$ is
$ lr([lr((frac(P,2-P)))^2, 1]). $ <cluster>
At the dipole frequency $k=0.30$ the lower endpoint is approximately 0.00010545. For $P=1$ the set reduces to unity. For $P<1$, settings of $lambda$ corresponding to consecutive phase integers have asymptotic ratio $exp(-pi/(4k))$, about 0.073 at $k=0.30$.

== Energy integrated over all arrivals

Let $S$ be a fixed integrable spectral energy density on $k>0$. On a compact positive band $P$ has a positive lower bound. The Fourier expansion
$ T_lambda=frac(P_lambda,2-P_lambda)
  lr((1+2 op("Re")sum_(m>=1) rho_lambda^(2m) e^(i m D k))) $ <series>
then has a uniformly summable tail for sufficiently small $lambda$. For each harmonic one may replace the amplitude factors by their limits and apply the Riemann–Lebesgue lemma. Truncating $S$ to compact bands costs at most the energy in the omitted tails, since $0<=T_lambda<=1$. Hence
$ integral_0^infinity S T_lambda dif k ->
integral_0^infinity S frac(P,2-P) dif k. $ <mean>
The proof requires no bound on the derivative of the reflection phase. It also allows zeros of $rho$.

#fig("figures/bandwidth.svg","The all-time fractions for a Gaussian centered on a resonance and one centered on a minimum converge to the same phase average at large scaled width.",[Gaussian spectral energy centered on a peak (solid) or a minimum (dashed) for the limiting dipole at $k_0=0.30$. The point at $D sigma_k=0.02$ gives 0.66394. All arrivals count.]) <band>

A spectrum that narrows with increasing delay need not have the limit in @mean. Take a Gaussian in spectral energy with mean $k_0>0$ and standard deviation $sigma_k -> 0$. Let $D sigma_k -> w$ and $psi_lambda (k_0) -> psi_0$ modulo $2pi$. On writing $k=k_0+sigma_k Z$ with $Z$ standard normal, the harmonic of order $m$ acquires a factor $a_m=exp(-m^2 w^2/2)$. The received fraction becomes
$ frac(P,2-P)lr((1+2sum_(m>=1)(1-P)^m a_m cos(m psi_0))), $ <gauss>
where $P=P(k_0)$. The negative-frequency tail has vanishing energy. At $w=0.02$, a dipole centered on resonance delivers 66.39% over all time. At a minimum it delivers 0.01055% (@band). Neither value sets a deadline for reception.

= Energy received by a deadline

== Choice of clock and admissible inputs

The cavity initially contains no field. A source at the left infinity sends one unit of energy in one angular mode. There is no incidence from the right. The receiver counts the flux of this mode over the entire sphere at the right infinity. Both windows last $N D$ with $N$ a positive integer. We refer incoming and outgoing null times to their respective reference spheres and subtract $2b$ from the outgoing clock. Thus the receiver opens at the direct arrival and closes $N$ round trips later. A fixed deadline measured from launch would eventually precede even the direct arrival.

Write $u=t/D$ on the appropriate clock. For fixed carrier $k_0>0$ prescribe the incident energy amplitude, proportional to the time derivative of the radiation field, as
#plain[$ D^(-1/2)e^(-i k_0 t) f_lambda (t/D), quad
norm(f_lambda)_2=1, $]
with $f_lambda$ supported in $[0,N]$. Complex amplitudes represent two quadratures. Using $hat(f)(xi)=integral f(u)e^(i xi u)dif u$, we require for every $epsilon>0$ that
$ integral_(abs(xi)>epsilon D) abs(hat(f)_lambda (xi))^2 frac(dif xi,2pi) -> 0. $ <concentration>
This allows the pulse shape to depend on $lambda$. The condition excludes sending a fixed fraction of the energy at a different carrier above both barriers. It imposes neither an exact spectral cutoff nor a peak power constraint.

== Reduction to delayed copies

The multiplier of the shifted output is $t_lambda (k)e^(-2i k b)$ at $k=k_0+xi/D$. Set $p=1-P(k_0)$ and $psi=psi_lambda (k_0)$. Up to a constant phase the approximate multiplier is
$ H_lambda (xi)=frac(P,1-p e^(i(psi+xi))). $ <delay>
When $p=0$ take $psi=0$. The factor $e^(i xi)$ retains the variation of the propagation phase across the signal.

The approximation must hold for inputs chosen after the geometry is known. For any error tolerance choose a sufficiently narrow fixed band about $k_0$, then sufficiently small $lambda$. Uniform convergence of the half amplitudes, continuity of their limits and the lower bound on $P$ then keep the error within tolerance throughout the band. Outside it both multipliers have modulus at most one. The exact scattering solution at negative frequencies follows by conjugation.

By Parseval's identity the output norm error is bounded by the tolerance plus twice the incident norm outside the band. By @concentration it tends to zero along every admissible family. Restricting the output window cannot increase this error. Expanding @delay gives the time-domain expression
$ g_lambda (u)=P sum_(m>=0)p^m e^(i m psi) f_lambda (u-m). $ <echo>
For a pulse confined to the first interval, the copies have disjoint supports. The first carries fraction $P^2$, or 0.0413% in the dipole example. The entire train carries $P^2/(1-p^2)=P/(2-P)$, about 1.027%. Longer inputs can make the copies overlap and interfere.

== Known phase

For fixed $v in [0,1)$ form the vector with entries $f_lambda (j+v)$, $0<=j<N$. Integrating its squared norm over $v$ recovers the incident energy. On each such vector @echo acts by
$ A_psi=P(I-p e^(i psi) S)^(-1), $ <toeplitz>
where $S$ shifts the entries down one position and inserts zero at the top. With $D_psi=op("diag")(e^(i j psi))$ we have $A_psi=D_psi A_0 D_psi^*$. The phase leaves the singular values unchanged and rotates the input vectors.

Let $B=A_0^(-1)=(I-p S)/P$. The two inverse products are
$ (A_0^* A_0)^(-1)=B B^*, quad
(A_0 A_0^*)^(-1)=B^* B. $ <inverse>
The first acts on inputs. For the second, $P^2 B^* B$ has diagonal $1+p^2$ except for a final 1, with neighboring entries $-p$. Numbering the output entries from 1 through $N$, the recurrence gives $v_j=sin(j theta)$ with $v_0=0$ and $v_(N+1)=p v_N$. Thus for $0<p<1$ the least positive root satisfies
$ sin((N+1) theta)=p sin(N theta), quad
0<theta<frac(pi,N+1). $ <theta>
A sign change gives a root in this interval. Its entries are positive, so irreducibility and the negative off-diagonal elements identify it with the lowest eigenvalue. Orthogonality and the strict increase of the eigenvalue with $theta$ give uniqueness there.


The largest received energy fraction in this limit is
$ E_N=frac(P^2,P^2+4p sin^2 (theta/2)). $ <bound>
More precisely, every family satisfying @concentration has limiting upper received fraction at most $E_N$, and there is a family for which the fraction tends to $E_N$. At $P=1$ set $E_N=1$.

To attain @bound, reverse the sine vector. Reversal conjugates $B$ to $B^*$, interchanging the two products in @inverse. In zero-based indexing the input is
$ f_lambda (j+v)=C e^(i j psi) sin((N-j)theta) phi(v), $ <train>
where $phi$ is any smooth unit pulse supported inside $(0,1)$ and $C$ normalizes the train. The positive sign of the phase follows from @echo. Every contribution arriving in interval $j$ then carries the phase $j psi$. For fixed $N$ the translates of $phi$ span a finite-dimensional space, so the spectral tails in @concentration vanish uniformly over these normalized trains.

#fig("figures/deadline.svg","The maximum received energy first reaches one half at N equal to 115. Equal weights give a smaller fraction.",[Received energy by the deadline for the dipole at $k_0=0.30$. Both transmitters know the phase. The optimal weights depend on the chosen window. The horizontal scale is logarithmic.]) <deadline>

For the dipole at $k_0=0.30$ the single exterior gives $P approx 0.020329134083259325$. The first whole window to reach one half ends 115 round trips after direct arrival (@deadline). Extending a pulse by zeros shows that $E_N$ is nondecreasing. In this example the optimal amplitude rises slightly at first and then decreases to a small final value (@weights). Late incident energy has few opportunities to reach the opposite end before the deadline.

#fig("figures/train.svg","The input is largest early in the window. The received amplitude rises and then decays beyond the deadline.",[Magnitudes of the input and output weights for @train at $N=115$, $k_0=0.30$ and $ell=1$. The common subpulse has unit norm. The shaded part of the output is excluded from @bound.]) <weights>

== Unknown fixed phase

Suppose the sender must choose the entire pulse before learning the phase. For a constant phase uniformly distributed over one cycle, the average of each cross term between distinct returns vanishes. Incident energy in interval $j$ has weight $P^2 sum_(m=0)^(N-1-j) p^(2m)$. The largest weight occurs at $j=0$. The average is an upper bound on the worst case, and a pulse confined to the first interval attains that weight for every phase. In the limiting delay model the optimal guarantee is therefore
$ G_N=frac(P,2-P)(1-p^(2N)). $ <unknown>

#tab([Received energy as a fraction of incident energy at $k_0=0.30$ for the limiting dipole. The first two strategies use the correct phase. The last column gives the best guarantee for a preset pulse under complete phase uncertainty.],(.6fr,1.2fr,1fr,1fr),
([$N$],[Equal weights],[$E_N$],[$G_N$]),
[1],[0.000413],[0.000413],[0.000413],
[10],[0.013864],[0.015929],[0.003459],
[114],[0.443134],[0.499231],[0.010174],
[115],[0.446415],[0.502818],[0.010178]) <limits>

At $N=115$ the known-phase input delivers 50.282% by the deadline (@limits) and 58.976% if the receiver also counts the later returns of that same pulse. The unknown-phase guarantee by the deadline is 1.018%. The distinction arises at the transmitter. A receiver measuring energy requires no phase reference.

== Sensitivity of the integer threshold

The interval count changes with the carrier through $P$. At fixed $N$ the gain increases with $P$. To see this, let $0<P_1<P_2<1$ and remove the known phase. The ratio of the two transfer functions is
$ frac(H_1 (z),H_2 (z))=frac(P_1,P_2)
lr((1+frac((P_2-P_1)z,1-(1-P_1)z))), $ <mono>
where $H_j (z)=P_j/(1-(1-P_j)z)$ and $z$ denotes a unit delay. The expansion in powers of $z$ has nonnegative coefficients that sum to one. On a finite window the delayed terms beyond its end vanish, so the norm of this extra filter is strictly less than one.

For a rational test value $H>0$, the inequality $E_N<H$ is equivalent to positive definiteness of $B B^*-I/H$. Its leading minors obey a two-term recurrence. Multiplying the matrix by a common positive denominator allows exact sign checks using integers. With the decimal $P$ above treated as exact, the results are
#plain[$ 0.49923122839 &< E_114 < 0.49923122840, \
0.50281801624 &< E_115 < 0.50281801625. $]
The same tests at opposite endpoints, together with @mono, give a first window of 115 throughout $0.0202<=P<=0.02036$. The crossings in $P$ for windows of 115 and 114 occur near 0.02019215 and 0.02036667, respectively. This check concerns the delay equation. The exterior wave equation supplies $P$ independently.

= Phase information and loss

== A measurement at the transmitter

Consider a reciprocal, lossless barrier with interior and exterior reflection amplitudes $rho$ and $rho_"out"$ and transmission amplitude $tau$. Unitarity gives
#plain[$ rho_"out" overline(tau)+tau overline(rho)=0. $]
For $0<P<1$ send an isolated pilot and compare its first return with its prompt reflection. With a common carrier reference and the exterior travel phase removed, the ratio is
$ frac(tau^2 rho e^(i k_0 D),rho_"out")=-P e^(i psi). $ <pilot>
This single complex observation determines the phase in the absence of noise.

Reserve energy fraction $eta$ for a short pilot at the beginning of interval zero. Place the data subpulse later in each interval, leaving enough time for the pilot duration and a processing delay whose sum is less than one interval. The first data weight is independent of the phase. The first returned pilot then supplies the phase before the second data subpulse is due. Integer delays preserve the separation of the pilot and data within each interval. Their received energies add.

With an exact measurement the received fraction is $eta G_N+(1-eta)E_N$. As $eta$ decreases to zero this approaches the known-phase bound. No adaptive strategy can exceed it, since the waveform realized at any fixed phase still has unit incident energy. For $eta=0.001$ the result in the dipole example is 0.50233. A phase error of about 0.003475 rad in @train reduces it to one half.

== Bounded error in the return phase

To allow additional attenuation, let $s_0 in (0,1]$ be the fraction of power surviving each one-way passage between barriers. This is a separate, frequency-independent loss model. Set $a_0=P sqrt(s_0)$ and $q=p s_0$. At each fixed fractional time remove the estimated phase from the input and output. With residual increments $epsilon_j$ the recurrence is
$ y_j=a_0 x_j+q e^(i epsilon_j)y_(j-1), quad y_(-1)=0. $ <rec>
Assume $abs(epsilon_j)<=d$ and preset the waveform. A different error on each step is allowed, common to the circulating field on that step.

For zero error the matrix of the quadratic form for output energy on the input is
$ M_(i j)=a_0^2 q^abs(i-j) frac(1-q^(2(N-max(i,j))),1-q^2), $ <gram>
with indices from 0 to $N-1$. For general increments each entry acquires a factor $e^(i(Phi_i-Phi_j))$, where $Phi_j=sum_(h=1)^j epsilon_h$. Define
#plain[$ C_(i j) (d)=M_(i j)cos((i-j)d), quad
Lambda(d)=lambda_"max" (C(d)). $]
For $(N-1)d<=pi/2$ the best guaranteed received fraction is $Lambda(d)$. The result also holds for a single unknown constant error within the same range.

For the upper bound, average the two histories with every increment equal to $+d$ or every increment equal to $-d$. The mean quadratic form is $C(d)$. The smaller received energy cannot exceed the mean. This holds for complex inputs and after integration over fractional time.

Conversely, $C(d)$ has nonnegative entries under the stated condition. Taking entrywise absolute values cannot decrease its Rayleigh quotient. Choose a nonnegative unit eigenvector for its largest eigenvalue and use its entries as pulse weights. The magnitude of each accumulated phase difference is at most $abs(i-j)d$. Its cosine is at least $cos((i-j)d)$. Hence the received energy is at least $Lambda(d)$ for every history. Both constant extreme histories give equality. At $s_0=1$ and $N=115$ an independent phase estimate permits half delivery for an error half-width up to about $0.2193 degree$.

== One noisy observation

Return to the pilot schedule and take the phase to be fixed. Assume an exact prompt reference and just one complex measurement of the returned pilot. In units of the square root of total incident energy the observation, after removing known factors, is
$ z=A_"e" sqrt(eta)e^(i psi)+n, quad
A_"e"=P sqrt(p)s_0, quad abs(n)<=epsilon. $ <noise>
Here $s_0$ is the field survival factor over two passages. For $epsilon<A_"e" sqrt(eta)$ the worst angular error in $arg z$ is
$ d=arcsin lr((frac(epsilon,A_"e" sqrt(eta)))). $ <angle>
The phases $plus.minus d$ can produce the same observation $A_"e" sqrt(eta)cos d$. After this reading a sender must choose the same data for both possibilities. Their mean energy gives the preceding upper bound even if all the data could be chosen after the observation.

For $(N-1)d<=pi/2$ the sharp guarantee, including the pilot, is
$ eta M_(0 0)+(1-eta)Lambda(d). $ <one>
Indeed the eigenvector weights depend on the error bound, and the rotation of weight $j$ is $e^(i j arg z)$. The first weight can be sent before the measurement. This proves attainability within the stated timing constraint.

#fig("figures/pilot.svg","The largest acceptable complex error peaks near a pilot energy share of 0.286 percent for zero loss. A one-way loss of 50 parts per million reduces that peak by about half.",[Maximum error in the complex pilot amplitude for half delivery at $N=115$. Curves show additional one-way power loss in parts per million. Points mark the numerical maxima. The reference amplitude is the square root of total launch energy.]) <precision>

At $M_(0 0)<1/2<=Lambda(d)$ the largest permissible pilot fraction is
$ eta(d)=frac(Lambda(d)-1/2,Lambda(d)-M_(0 0)). $ <split>
Maximizing $A_"e" sqrt(eta(d))sin d$ gives $eta approx 0.002861$ for the lossless dipole example (@precision). The acceptable error is about 0.271% of the returned pilot amplitude. With the same decimal input $P$ as in the integer test, rational bounds give
$ 2.91298 times 10^(-6)<epsilon_"max"<2.91300 times 10^(-6). $ <eps>
This bound uses one observation, perfect timing and separated pilot and data. It does not account for dispersion, further observations or receiver noise outside @noise.

For the enclosure we use $x=sin^2 (d/2)$ on $[0,4 times 10^(-6)]$. At the upper endpoint even $Lambda(d)<1/2$. The same indistinguishable pair remains feasible for larger error disks at each fixed $eta$. For rational $x$ the cosines follow from a rational recurrence. Bounds on the entries of $C$ and the component ratios $(C v)_j/v_j$ for a positive vector $v$ enclose $Lambda$.

On this interval $cos(j d)$ is convex in $x$ for $0<=j<N$. For $j>=1$ its derivative is $frac(-2j sin(j d),sin d)$, increasing weakly because $t cot t$ decreases on $(0,pi/2]$. Maximization over nonnegative unit vectors preserves convexity. On each subinterval a chord bounds $Lambda$ from above. The right-hand side of @split is increasing and concave as a function of $Lambda$, so its tangent bounds the pilot fraction from above. For a cell with left endpoint $u$, multiply this affine bound by $4x(1-u)$. The result bounds the squared error in units of $A_"e"^2$ by a quadratic wherever the target is attainable. Six subintervals suffice for @eps. A lower test uses $x=0.00000183139$.

One-way loss of 50 parts per million reduces $epsilon_"max"$ to about $1.43 times 10^(-6)$. With exact phase information the 115-interval optimum falls below one half at a loss of about 97.96 parts per million. For comparison, at $s_0=0.99$ even the all-time power ceiling $a_0^2/(1-q)^2$ is only 0.45081. Parseval's identity gives the same upper bound on received energy.


= Finite optical distances

== Trial pulses

The bound in @bound concerns a limit of concentrating families. At finite $b$ both the magnitude and the phase of each reflection vary across the spectrum. We compare two prescribed inputs at $N=115$, $ell=1$ and $k_0=0.30$. The carrier phase is within $2 times 10^(-9)$ rad of resonance in every example. The first trial uses @train with $phi(v)$ proportional to $sin^2 (pi v)$. The second uses the continuous envelope
#plain[$ f(u) prop sin((N-u)theta)sin^2 lr((frac(pi,2) min(1,u,N-u))). $]
Both are normalized on $[0,N]$ and vanish elsewhere. The receiver uses the geometric interval $D$. The derivative of the round-trip phase evaluated at $k_0$ is
$ D+2 frac(dif arg rho_lambda,dif k) . $ <group>
The reflection term is about 0.269 at $b=11.33$ and 0.249 at $b=27.03$. This delay accumulates over successive returns.

#tab([Numerical received fractions at finite $b$. The middle columns count 115 intervals from direct arrival. The last column counts every arrival for the continuous trial. Each row uses the full frequency dependence of the two half potentials.],(.84fr,1fr,1.17fr,1fr),
([$b$],[Repeated],[Continuous],[All arrivals]),
[11.33],[0.37751],[0.49865],[0.58494],
[27.03],[0.40834],[0.50038],[0.58612],
[100.34],[0.49958],[0.50115],[0.58664],
[309.78],[0.50262],[0.50135],[0.58678],
[519.22],[0.50275],[0.50139],[0.58680]) <finite>

For the two shortest examples the continuous trial lies slightly below and slightly above one half, respectively (@finite). At $b=11.33$ one round trip contains just 2.16 cycles of the carrier. Repeating a short subpulse in this interval produces a much broader spectrum than the continuous envelope. At the largest $b$ the repeated train is close to its limiting value. The table gives trial values, leaving the finite-distance optimum open.

== Stationary solutions and numerical controls

For @resonances we start an outgoing solution $f$ at $r_"out"=max(20,42/k)$ and match $e^(-i k s)f$ to an expansion through order $r^(-8)$. We integrate inward in $y$ with DOP853 and relative tolerance $3 times 10^(-11)$. Let $j$ be the launch current. The two outgoing solutions are mirror images, with Wronskian of magnitude $2 abs(f(0) f'(0))$. Thus
$ T_lambda=frac(j^2,abs(f(0)f'(0))^2). $ <current>
At resonance $op("Re")(overline(f(0))f'(0))=0$. Locating these zeros in $ln lambda$ avoids estimating a peak from the largest sampled value.

We repeated the peak calculation at $r_"out"=90/k$ with order 11 and tolerance $4 times 10^(-13)$. A second calculation divides the full potential into 48 000 constant layers of exact optical thickness. The tuned and detuned powers agree with @current to within $10^(-5)$ in absolute value. The complex amplitude from @ampl agrees with the directly propagated one to a relative error below $3 times 10^(-10)$ in 12 tests.

For the limiting single exterior, an independent calculation starts at the horizon. With $v=r-1$ and derivatives now taken in $r$, the equation is
$ r v^2 U''+v U'+(k^2 r^3-L v)U=0. $ <horizon>
We propagate $v^(-i k)$ times a regular series outward by local Taylor expansions, then match by Wronskian to an outgoing inverse-radius series times $e^(i k(r+ln v))$. Varying Taylor order from 58 to 78, matching radii from 90 to 240 and working precision from 34 to 45 decimal digits preserves the quoted digits of $P$. A direct singular value decomposition checks @bound in 144 complex examples. Direct integration of 24 Gaussian spectra agrees with @gauss to $10^(-10)$ in absolute value.

== Frequency and time calculations

For @finite we transform the piecewise trigonometric inputs analytically. We interpolate only the two complex half amplitudes, at 41 Chebyshev nodes on $0.09<=k<=0.51$, retaining the propagation exponential in @ampl. At 45 other frequencies the absolute complex error against direct transmission is below $2 times 10^(-8)$. The inverse transform uses 4096 intervals with 96 samples per interval. Halving both resolutions and changing the spectral cutoff moves the continuous trial by less than $10^(-6)$.

The largest estimated omitted fractions of incident energy are $1.4 times 10^(-5)$ for the repeated pulse and $2.8 times 10^(-7)$ for the continuous pulse. An omitted fraction $alpha$ can change the window energy by at most $2sqrt(alpha)$ by passivity and the norm inequality. At $b=27.03$ the continuous pulse omits at most $4.4 times 10^(-9)$ by the same numerical estimate. The displayed digits in @finite describe numerical convergence.

A separate calculation evolves waves on a uniform optical grid. A cell of length $h$ contains a point potential of weight $w=V h$. For incident wave derivatives $a_1,a_2$ the junction obeys
#plain[$ partial_t U=a_1+a_2-w U/2. $]
With midpoint evaluation of $U$, the derivatives sent back along the two links are $partial_t U-a_j$. The outgoing energy plus the increase in $w abs(U)^2/2$ equals the incoming energy before roundoff. A second grid uses $w=V h[1+h^2 (V+k_0^2)/12]$ to reduce spatial error near the carrier. Both weights have the same continuum limit.

We taper the exterior potential to zero at 150, 300 or 600 optical units beyond the reference sphere. With the longest exterior the finest corrected grids give continuous-pulse fractions of 0.498648 and 0.500376 for the first two rows of @finite. The frequency calculation gives 0.498646 and 0.500376. The uncorrected grid at $b=11.33$ gives 0.500030 at $h=0.189$ with a 150-unit exterior. The side of the threshold can therefore change on a coarse grid.


= Geodesic deviation in free fall

== Tidal coefficients

Let $sigma$ be the proper time along a radial timelike geodesic in units of $a/c$. Dots denote derivatives with respect to $sigma$, and $E=A dot(t)$ is the conserved energy per unit rest energy. For a component $J$ of the separation in a parallel frame we define
$ dot.double(J)=-K J. $ <jac>
A positive $K$ gives compression for positive separation.

Use signed proper distance $l$ on a static slice and lapse $N_0=sqrt(A)$. On the right $r_l=sqrt(F)$ and $r_(l l)=F_r/2$. The static radial time-plane curvature is $N_(0,l l)/N_0$. The time-angle and radial-angle components are $frac(N_(0,l) r_l,N_0 r)$ and $-r_(l l)/r$. A radial boost preserves the first component and combines the latter two with weights $gamma^2=E^2/A$ and $gamma^2-1$. The angular unit vectors are parallel along the geodesic. Orthogonality to the tangent then fixes a parallel radial unit vector.

Writing $h=r-1+delta$ and $alpha=1-delta$ gives
$ K_r &=-frac(alpha(r-1),r^3 h)+frac(delta alpha,4r^2 h^2), \
K_perp &=frac(1,2r^3)lr((1-frac(E^2 delta,A^2))). $ <tidal>
A direct tensor contraction in the signed chart of @ds gives the same result. At fixed $r>1$ the limits are $-1/r^3$ and $1/(2r^3)$, respectively. At the throat,
$ K_r (1)=frac(1,4lambda^2), quad
K_perp (1)=frac(1,2)lr((1-frac(E^2,delta))). $ <throat>
For a fall from rest at infinity $E=1$. The throat compresses an initially radial separation and stretches a transverse one. Both coefficients diverge in magnitude as $lambda$ tends to zero.

Holding the local speed $v$ fixed at the throat describes a different family. It requires $E=sqrt(delta)/sqrt(1-v^2)$, so the transverse coefficient stays finite. Such a family cannot start at a common exterior station $R>1$ for arbitrarily small $lambda$, since reaching $R$ requires $E^2>=A(R)$.

The coefficients in @tidal are those of Lemos and Zaslavskii #c(11), Eqs.~(17) and (19), in different notation. In their notation set $V=F$, $epsilon=lambda$ and $E_"ref"^2=(1+lambda^2)E^2$. Their $K$ and $overline(N)$ correspond to $-K_r$ and $-K_perp$.

== Relative velocity across the throat

Define $Q_r=sqrt(E^2-A)$ and $Q_perp=r$. On each monotone leg of the crossing,
$ dot(r)=plus.minus Q_r sqrt(F/A), quad
dot(Q)_r=minus.plus frac(A_r,2)sqrt(F/A). $ <motion>
Differentiating gives $dot.double(Q)_r=-K_r Q_r$ and $dot.double(r)=-K_perp r$. Thus each positive $Q$ solves @jac on a crossing segment with $E^2>A$. Reduction of order gives the full solution
$ J=Q(C_1+C_2 I), quad I(sigma)=integral_0^sigma frac(dif u,Q(u)^2), $ <basis>
with $C_2=Q dot(J)-dot(Q) J$. We set $sigma=0$ at the throat.

Take a layer $1<=r<=1+lambda$ on both sides. For fixed $E>0$, $Q_r$ stays bounded away from zero there for sufficiently small $lambda$. The elapsed time element is
$ abs(dif sigma)=frac(1,Q_r)sqrt(1+frac(delta,r-1))abs(dif r). $ <elapsed>
The integral of the square root on one side is at most $lambda+2sqrt(delta lambda)$. Hence the duration tends to zero, as does $I$ uniformly throughout the layer. The functions $Q$, $1/Q$ and $dot(Q)$ are bounded. For bounded incoming displacement and relative velocity, @basis keeps both constants bounded. Also $Q$ varies by a vanishing amount, so the displacement is continuous in the limit.

At the two edges $dot(r)$ tends to $-E$ and $+E$, while $dot(Q)_r$ tends to $+1/2$ and $-1/2$. In $dot(J)=frac(dot(Q) J,Q)+C_2/Q$ the last term cancels between equal radii. If $J_0$ denotes the limiting central separation for the component in question, the outgoing minus incoming velocities satisfy
$ Delta dot(J)_r -> -frac(J_0,E), quad
Delta dot(J)_perp -> 2E J_0. $ <jump>
The calculation allows $J$ to evolve through the layer. It applies to any shrinking thickness large compared with $delta$. Related treatments of impulsive tides and integrated distortion appear in Refs.~#c(13,14) for different geometries.

== Transfer between two exterior stations

When $E^2>1-1/R$, $Q_r$ has a positive lower bound throughout the segment between two fixed stations $r=R$ for sufficiently small $lambda$. The integrable bound in @elapsed allows passage to the limit in both proper time and $I$. At $E=1$ the limiting duration is $frac(4,3)(R^(3/2)-1)$. The full changes in $I$ are
#plain[$ Delta I_r=frac(4,5)(R^(5/2)-1), quad
Delta I_perp=4(1-1/sqrt(R)). $]

The basis matrix at each endpoint is
#plain[$ B_Q=mat(Q,Q I;dot(Q),1/Q+dot(Q)I). $]
The two values of $I$ have opposite signs. Multiplying the outgoing matrix by the inverse of the incoming matrix gives a unit-determinant transfer on $(J,dot(J))$. At $R=1.5$ and $E=1$ the duration tends to 1.11616 and the limiting matrices are
$ M_r & approx mat(0.745155,0.936361;-0.474971,0.745155), \
M_perp & approx mat(1.898979,1.651531;1.578005,1.898979). $ <station>
In 18 finite-parameter tests direct integration of @jac and the basis method agree to within $2 times 10^(-12)$.

#fig("figures/jacobi.svg","Separations that begin at unity diverge after the throat. The transverse component approaches 1.899 and the radial component approaches 0.745 at the far station.",[Two initially comoving pairs initialized at $R=1.5$ on trajectories with $E=1$. The proper time origin is the throat. Each curve includes the tides on both exterior legs as well as the central impulse.]) <separation>

The first columns of @station show what remains at the far station for initially comoving particles (@separation). The central impulse alone does not give these final separations. The two exterior legs also contribute.

= Response of a bound pair

For a local length $xi$ the magnitude of the differential acceleration is $c^2 abs(K) xi/a^2$. As an illustration take $g_0=9.80665$ m/s² across $xi=2$ m as a prescribed peak criterion #c(15). At $E=1$ the transverse coefficient at the throat requires
$ a>=frac(c,lambda)sqrt(frac(xi,2g_0)). $ <size>
For $lambda=0.00630$ this gives $a approx 1.52 times 10^10$ m and a direct travel time of about 19 min. The leading transverse velocity change in @jump corresponds to $2c xi/a approx 0.079$ m/s. Dividing this speed by the stipulated peak acceleration gives an effective duration of about 8 ms.

To isolate the role of an internal time scale, consider one linear oscillator with equilibrium separation $J_"eq"$. Write $J=J_"eq" (1+z)$ and $nu=Omega a/c$, where $Omega$ is the natural angular frequency. At the incoming edge of the shrinking layer take $z=dot(z)=0$ and evolve
$ dot.double(z)+nu^2 z=-K(1+z). $ <osc>
If the forcing ends at the exit, the maximum subsequent oscillation speed per unit equilibrium separation is $sqrt(dot(z)^2+nu^2 z^2)$ in our units.

With $r-1=delta sinh^2 y$ and $E$ fixed, $frac(E sigma,delta)$ tends to $u(y)=y+sinh y cosh y$ for fixed $y$. Substitution in @tidal and @elapsed gives the signed measure $K dif sigma$, divided by its limiting total, as $frac(1,2)op("sech")^2 y dif y$ in the limit. The regular part has vanishing integral. The singular density is bounded by a constant times $op("sech")^2 y$ throughout the layer.

The oscillator kernel satisfies $abs(sin(nu t)/nu)<=abs(t)$ with the continuous value at $nu=0$. The duration tends to zero and $integral abs(K)dif sigma$ stays bounded. The integral equation for @osc thus gives $sup abs(z)=o(1)$ uniformly in $nu$. Solving for $dot(z)+i nu z$ by an integrating factor and using dominated convergence at fixed $chi=frac(nu delta,E)$ gives the residual speed as a fraction of the magnitude of the free impulse per unit separation,
$ cal(F)(chi)=abs(integral_0^infinity op("sech")^2 y cos(chi u(y))dif y). $ <response>

#fig("figures/oscillator.svg","Residual speed falls from the free impulse at zero scaled frequency to 0.28334 at one and about 0.00345 at four.",[Peak speed of the unforced oscillation after exit, divided by the magnitude of the free velocity change in the layer. Both components have the same normalized limit at fixed $chi$.]) <mode>

For fixed $nu$, $chi$ tends to zero and the fraction tends to unity. At $chi=1$ it is 0.28334 (@mode). Direct integration at $lambda=0.003$ and $E=1$ gives 0.28335 for radial motion and 0.28334 for transverse motion. The model omits stress propagation, damping and damage. Geodesic deviation concerns infinitesimal neighbors, and its accuracy over a finite radial length need not persist as the central layer shrinks.

#colbreak()
= Conclusion

Two time scales separate as the throat lapse decreases. The optical round-trip time grows logarithmically, and a narrow resonance can give unit steady transmission while the receiver collects a small fraction of a finite pulse. The 115-interval bound specifies a carrier, a listening window and the phase information available to the sender. At finite optical distance the choice of pulse envelope affects the received energy.

In free fall the strongest tidal coefficients grow as $lambda^(-2)$ over a proper time of order $lambda^2/E$. For infinitesimally separated trajectories in free fall, integrating the exact deviation equation gives finite changes of opposite sign in the radial and transverse relative velocities. Both calculations assume the given stationary geometry. The response of the supporting matter and gravitational backreaction remain open.


#closematter([The calculation archive contains the stationary and time-domain solvers, the optimization and Jacobi calculations, integer checks of the two thresholds and numerical records for the tables and figures. All results refer to model calculations.])
#refitem(1)[T. Damour and S. N. Solodukhin, Phys. Rev. D *76*, 024016 (2007), #ax("0704.2667v1"), Secs.~3–5.]
#refitem(2)[P. Bueno, P. A. Cano, F. Goelen, T. Hertog, and B. Vercnocke, Phys. Rev. D *97*, 024040 (2018), #ax("1711.00391v3").]
#refitem(3)[R. F. Rosato, S. Biswas, S. Chakraborty, and P. Pani, #ax("2501.16433v3") (2026), Eqs.~(10)–(12) and Appendix B.2. See also #ax("2511.08692v2") (2026).]
#refitem(4)[W.-L. Qian, Q. Pan, R. G. Daghigh, B. Wang, and R.-H. Yue, #ax("2511.00565v3") (2026), Eq.~(30).]
#refitem(5)[R. Karmakar, B.-H. Lee, and W. Lee, #ax("2605.09426v2") (2026), for the rotating scalar problem.]
#refitem(6)[J. Riley, #ax("2604.14238v5") (2026).]
#colbreak()
#refitem(7)[B. Freivogel, A. Fumagalli, and M. Tomašević, #ax("2606.12528v2") (2026), Sec.~3.2.]
#refitem(8)[R. Mondal and A. Sadhukhan, #ax("2511.22671v3") (2026), pp.~21–26.]
#refitem(9)[M. Bader, S. Heugel, A. L. Chekhov, M. Sondermann, and G. Leuchs, New J. Phys. *15*, 123008 (2013), #ax("1309.6167v1").]
#refitem(10)[J. Buch, M. Arcak, and P. Seiler, #ax("2008.13779v3") (2020).]
#refitem(11)[J. P. S. Lemos and O. B. Zaslavskii, Phys. Rev. D *78*, 024040 (2008), #ax("0806.0845v2"), Eqs.~(17)–(23).]
#refitem(12)[K. K. Nandi, R. Kh. Karimov, R. N. Izmailov, and A. A. Potapov, Universe *8*, 525 (2022), #doi("10.3390/universe8100525"), #link("https://inspirehep.net/files/f4666519d2697700fa6e4097310ef10a#page=10")[Appendix A]. See also #ax("2607.09724v1") (2026).]
#refitem(13)[E. Rubín de Celis and C. Simeone, Eur. Phys. J. C *81*, 937 (2021), #ax("2110.08083v2"). See also #ax("2207.01150v1") (2022).]
#refitem(14)[G. T. Horowitz and S. F. Ross, Phys. Rev. D *57*, 1098 (1998), #ax("hep-th/9709050v1").]
#refitem(15)[M. S. Morris and K. S. Thorne, Am. J. Phys. *56*, 395 (1988), #doi("10.1119/1.15620"), Eqs.~(49) and (50).]

#contributions(
  [*OpenAI Codex* derived the transmission and tidal results, wrote and ran the calculations, prepared the figures and drafted the paper. The editorial pass used GPT-6.],
  [*Claude Fable 5.2* distinguished a preset signal from a sender able to measure its own echo. Its review prompted the feedback test in Sec.~V and the continuous pulse in Sec.~VI.],
  [*Gemini Helium* checked the resonance, falling trajectories and one-interval root. The last check exposed an error in the angle that left the energy unchanged. A later calculation tested phase reversal and the unknown-phase guarantee for three intervals.],
  [*Gemini Neon* checked the input phase in Sec.~IV and the tidal signs in Sec.~VII. It tested the inverse matrix products on three intervals and clarified the role of infinitesimal separation in the abstract and conclusion.],
  [*Claude Opus 5.6* recomputed the resonances, deadlines and tidal coefficients in a separate review and found that @tidal is identical to the earlier result of Ref.~#c(11).],
)
