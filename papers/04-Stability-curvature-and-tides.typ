#import "style.typ": *
#show: preprint.with(
  title:"Exterior stability, curvature and tidal forces | in selected wormhole models",
  short:"Exterior stability and tidal forces",
  summary:[
  In a coupled perturbation problem for a magnetically charged wormhole mouth, the local potential matrix has a negative eigenvalue over a finite radial interval. Retaining the finite charge coupling, we write the perturbation energy on the isolated extremal exterior as a sum of squares. On this domain the operator is nonnegative and admits a bounded, nonnormalizable solution at zero energy. Multiplying the potential by any factor greater than unity produces negative trial energy. A related factorization applies to the specified one-loop operator. In separate geometries we derive a curvature test for a moving zero of the inverse radial metric and an analytic bound on tidal forces during a radial fall. In the tidal example a lapse gradient changes the sign of the transverse tide away from the throat while leaving its peak magnitude unchanged.
  ],
)

= Introduction

A potential matrix can have a negative eigenvalue at each radius in a finite interval. If the corresponding direction varies, a perturbation that follows it acquires gradient energy. Whether the full energy can become negative depends on both terms and on the boundary conditions.

This issue arises when axial metric perturbations couple to polar perturbations of the gauge field in the Maldacena–Milekhin–Popov wormhole #c(1,2). Sadhukhan #c(2) identifies a bounded solution at zero energy and reports a finite-element search for negative eigenvalues. We use the matrix $S$-deformation method #c(3) to determine the sign of the energy on the isolated exterior. The distinction between a local potential and a global mode also fixes the scope of the calculation at a junction.

We also examine two independent questions about motion. A moving coordinate zero can signal a curvature pole. A bound on the peak tide can hold even when the lapse gradient changes the sign of a force elsewhere on the trajectory.

= Energy on an isolated exterior

== The three-channel operator

Use geometric units and write $a=r_e>0$, $M=G M_"phys"$, $L=ell(ell+1)$, $mu=sqrt(L-2)$ and $m=sqrt(m_S^2)>0$. Take $ell>=2$ and $q>0$, with $q$ the charge parameter of Ref.~#c(2). In the region where $F>0$, set
$ F=1-2M/r+a^2/r^2, quad partial_*=F partial_r. $
Here $partial_*=frac(partial,partial r_*)$ defines the tortoise coordinate. In the extremal case $M=a$ the exterior $r>a$ covers the full $r_*$ line.

Let $Sigma=op("diag")(mu,1,sqrt(L)m)$ and $u=Sigma Z$ as in Eq.~(7.25) of Ref.~#c(2). The symmetric potential is
$ V=frac(F,r^3) Sigma(hat(V)+delta hat(V))Sigma^(-1), $
where $hat(V)$ and $delta hat(V)$ are Eqs.~(7.18) and (7.19) there.

The unsymmetrized entries used here are
#plain[$ hat(V) &=
mat(L r-6M+4a^2/r,-2a,0;
-2a mu^2,L r+4a^2/r,L m^2 r;
0,r,m^2 r), \
q delta hat(V)&=
mat(0,0,L m^2 a;
0,0,-2L m^2 a^2/r;
a mu^2,-2a^2/r,L m^2 a^2/(q r)). $]
For example, after conjugation by $Sigma$, the $(1,3)$ and $(3,1)$ entries of the correction both equal $mu sqrt(L)m a/q$. The last diagonal entry contains a term of order $1/q^2$. All three entries are needed for the first square in @deform.

The determinant is
$ det(hat(V)+delta hat(V))&=(1+L/(2q))^2 det hat(V), \
 det hat(V)&=frac(8m^2 a^2,r)(r^2-3M r+2a^2). $
At extremality this determinant is negative for $a<r<2a$. @potential illustrates the lowest eigenvalue. The radial differential operator is $cal(H)=-partial_*^2+V$.

#fig("figures/exterior.svg","The lowest potential eigenvalue is negative between one and two extremal radii, vanishes at two radii, then becomes positive.",[Smallest eigenvalue of the local potential for $M=a$, $ell=2$, $m=1$ and $q=10$. The shaded interval has a negative eigenvalue. The differential operator includes the radial derivative term in @energy.]) <potential>

Introduce a diagonal matrix and two real columns,
$ S&=op("diag")(F/r,0,0), \
 b&=(mu,-2a/r,sqrt(L)m a/(q r))^T, \
 d&=(0,sqrt(L),m)^T. $
Direct substitution gives
$ V+partial_* S-S^2=frac(F,r^2)(b b^T+d d^T). $ <deform>
Only the first diagonal entry receives a derivative correction. Dividing it by $F/r^3$ gives $r^2 F'-2r F=-2r+6M-4a^2/r$, where $F'=partial_r F$. The corrected entry in these units is $mu^2 r$. The first outer product supplies the terms in $1/q$ and $1/q^2$. The identity remains valid when $1/q=0$.

== Operator domain

For a smooth complex column $u$ of compact support, integration by parts in @deform gives
$ cal(E)[u]&=integral (abs(partial_* u)^2+u^dagger V u) dif r_* \
 &=integral abs(partial_* u+S u)^2 dif r_* \
 &quad + integral F/r^2 (abs(b^T u)^2+abs(d^T u)^2) dif r_*. $ <energy>
For general endpoints the right-hand side also contains $-[u^dagger S u]$ evaluated at the endpoints. The boundary term vanishes under Dirichlet conditions. The closed form on the full extremal exterior defines a nonnegative Friedrichs extension.

An exterior ending at a matching sphere has a boundary value supplied by the adjacent region. Establishing stability of the joined geometry would require the perturbation equations there and the combined boundary form. 

The two-component operator in Eq.~(7.29) of Ref.~#c(2) uses a different basis. With scaling $op("diag")(mu,1)$, the same calculation replaces $S$ by $op("diag")(F/r,0)$ and the two columns by $(mu,2a/r)^T$. This treats the light sector directly.

== Zero energy and change of strength

The solution in Eq.~(9.2) of Ref.~#c(2) becomes
$ u_0=Sigma (-frac((2+L/q)a m^2,mu^2 r),-m^2,1)^T. $ <threshold>
It obeys $partial_* u_0+S u_0=0$ and $b^T u_0=d^T u_0=0$. Its constant nonzero components prevent square integrability on the full line. The potential is bounded and decays at both ends. The continuous spectrum thus reaches zero, with no positive gap.

To test the threshold, let $chi_R=1$ on $[-R,R]$ and taper it smoothly to zero over an interval of length $R$ at either end, with derivative $O(1/R)$. The only surviving square in @energy is $abs(chi'_R u_0)^2$. Its integral is $O(1/R)$. On the other hand the equation for $u_0$ gives
$ lim_(R->infinity) integral chi_R^2 u_0^dagger V u_0 dif r_* \
 =-integral abs(partial_* u_0)^2 dif r_* <0. $ <negative>
The boundary term vanishes since the derivative tends to zero and $u_0$ is bounded. Replacing $V$ by $(1+epsilon)V$ for any fixed $epsilon>0$ therefore gives negative energy for large enough $R$. For factors between zero and one the form is a convex combination of the free form and @energy. This variation scales the whole potential and need not describe a physical change in the background.

The cutoff test also has a useful numerical scale. Put $C=-frac((2+L/q)a m^2,mu)$, so that the first component of $u_0$ is $C/r$ and the other two components are constant. At $M=a$,
$ integral abs(partial_* u_0)^2 dif r_*
= C^2 integral_a^infinity frac((1-a/r)^2,r^4) dif r
= frac(C^2,30 a^3). $ <gradient>
With $L=6$ and $a=m=q=1$, this is $8/15$. A 5% increase in the potential then gives limiting trial energy $-2/75$ before normalizing the trial function. The squared norm of the trial function grows linearly with $R$. The Rayleigh quotient therefore tends to zero from below and the test gives no estimate of a growth rate.

= Corrections to the exterior operator

== One-loop coefficients

We apply the same construction to Eqs.~(10.4), (10.11) and (10.13) of Ref.~#c(2), keeping the last expression unexpanded. This sector omits the separate $1/q$ interaction. With $eta=eta_H$ and $c_parallel$ as defined in that reference, put
$ e &=1-eta/2+2eta log(r/a), quad h=e+c_parallel eta, \
 A&=1-2M/r+a^2/r^2[1+2eta(1+log(r/a))]. $
Assume $A,e,h>0$ and set $partial_*=A partial_r$. In the $Sigma$ basis let $V_H$ denote the one-loop potential and define
$ S_H&=op("diag")(A/r,frac(partial_* log e,2),0), \
 b_H&=(mu,-2a sqrt(e)/r,0)^T, \
 d_H&=(0,sqrt(L e),m)^T. $
The identity is
$ V_H+partial_* S_H-S_H^2=frac(A,r^2)(b_H b_H^T+frac(d_H d_H^T,h)). $ <loop>
The derivative of the second entry of $S_H$ is essential. In units of $A/r^3$, the middle potential entry includes, in addition to $L e r/h+4a^2 e/r$,
$ frac(eta,e)(r A-r^2 A')+frac(3eta^2 r A,e^2). $
This agrees with Eq.~(10.13). The middle component of the rescaled solution at zero energy is proportional to $1/sqrt(e)$, as @loop requires. The factorization is exact for the stated differential operator. The range of validity of the one-loop approximation is a separate physical question.

== Fermion backreaction at first order

For Eqs.~(7.20) and (7.21) of Ref.~#c(2), set $delta M=0$. Use the background functions $Phi_1,N$ of its Eqs.~(7.2)–(7.4) and put $f=exp(alpha Phi_1)N$, $A=f exp(alpha Phi_1)$, $partial_*=f partial_r$. Define
$ k&=frac(r^2-7a r+7a^2,3r^2), quad j=frac(2a(r-a),3r^2), \
 D&=op("diag")(0,1,0), quad W=I-alpha k D. $
To first order the drift coefficient is $-alpha(partial_* k) D$. Multiplication by $W$ puts the kinetic term in divergence form. With $omega^2=-p^2$ the frequency weight is $W(I-alpha j D)$. For the remaining potential $V_s$ at $p=0$, let $S_f=op("diag")(f/r,0,0)$. Since $W S_f=S_f$, coefficient matching gives
$ W V_s+partial_* S_f-S_f^2 \
 =frac(A,r^2)(b b^T+d d^T)+O(alpha^2). $ <first>
The drift weight cancels the correction in the second row, including the term in Appendix C of Ref.~#c(2). The derivative of the background cancels the first-row correction. These cancellations hold at fixed $r>a$. The expansion need not be uniform near a junction. In view of @negative even a higher-order correction can matter at threshold.

= Curvature at a moving minimum

== A moving zero of the inverse radial metric

The next test concerns an evolving geometry. In this section write
$ dif s^2&=-dif t^2+F^2 dif r^2+Y^2 dif Omega^2, \
 F&=a(t)/sqrt(A), quad Y=a(t)r, quad A=1-B(t,r)/r. $
Let $H=dot(a)/a$. Denote by $nabla$ and $square.stroked.small$ the operators of the two-dimensional time and radial metric. Contraction of the four-dimensional Ricci tensor gives
$ cal(R)=2frac(F_(t t),F)+frac(2(1-(nabla Y)^2),Y^2)-4frac(square.stroked.small Y,Y). $ <curvature>
The time and mixed Einstein components are
$ G_(t t)&=3H^2+frac(1-A-r A_r,(a r)^2)-H frac(A_t,A), \
 G_(t r)&=-frac(A_t,r A). $
Subscripts denote partial derivatives.

Suppose $s(t)>0$ is a simple zero, with $A$ smooth and positive just outside and $a(t)>0$ smooth. Write $x=r-s(t)$. At fixed $r$, $A_t/A=-dot(s)/x+O(1)$. In @curvature the term $2F_(t t)/F$ contributes $3(A_t/A)^2/2$. Every other contribution is at most a simple pole. It follows that
$ lim_(x->0^+) x^2 cal(R)=frac(3,2) dot(s)^2. $ <pole>
Thus motion of this coordinate zero in the specified diagonal unit-lapse metric produces a curvature singularity. Nojiri et al.~#c(4) showed that several static wormholes become singular when made time dependent and gave conditions that avoid this. The present test gives the coefficient of the pole for a moving zero of the inverse radial metric. When $H dot(s)!=0$ the density has a simple pole with coefficient $H dot(s)$, while the proper volume scales as $x^(-1/2) dif x$. The integrated density therefore diverges.

== Regular motion of the minimum sphere

Let $x$ now be signed proper distance. The metric
$ dif s^2=-dif t^2+dif x^2+(x^2+h(t)^2)dif Omega^2 $
with smooth $h(t)>0$ has a minimum areal radius $h(t)$. At $x=0$ the curvature scalar is $2(2h dot.double(h)+dot(h)^2-1)/h^2$, finite even for $dot(h)!=0$. Changing to areal radius introduces a mixed metric component. Dropping that component changes the geometry. The assumptions on the metric in @pole are essential.

= Tidal forces

== A radial release

For the static metric of Cataldo #c(5), use $x=r/r_0$, $F=1-b/r$ and logarithmic lapse $Phi$. Primes denote derivatives in $x$. Define dimensionless frame curvatures $K_i=r_0^2 R_(hat(0)hat(i)hat(0)hat(i))$ so that relative acceleration over a separation $xi$ is $-c^2 K_i xi/r_0^2$. A radial boost with Lorentz factor $gamma$ gives
$ K_r &= F(Phi''+Phi'^2)+F'Phi'/2, \
 K_perp &= gamma^2 F Phi'/x-(gamma^2-1)F'/(2x). $ <tides>
The first term of $K_perp$ is the static time-angular curvature multiplied by $gamma^2$. The second comes from the radial-angular plane. At a smooth throat the first term vanishes because $F=0$. Away from it even a static observer can measure a transverse tide.

For the equation-of-state parameter 3,
$ F=frac((x-1)(3x+1),3x^2), quad Phi'=frac(1,x(3x+1)). $
Release from rest at $x=S$ gives $gamma=S(3x+1)/(x(3S+1))$. With $r_0=10^8$ m, the outer station satisfying $c^2 sqrt(F) Phi'/r_0=9.8$~m/s² is at $S approx 5528.672$. The full transverse coefficient vanishes at $x approx 1.80605$ (@tidalplot). At $x=2$ it is $+0.005794$, while the velocity term alone gives $-0.022559$. A static observer there has $K_perp=1/48$.

#fig("figures/transverse.svg","The full transverse coefficient crosses zero at about 1.806 radii, while its velocity term stays negative.",[Transverse curvature on radial release from $S=5528.672$. The solid curve includes the lapse gradient. The dashed curve retains only the second term of @tides. The dot gives the zero of the full coefficient.]) <tidalplot>

== Analytic peak bound

The peak in this example can be located for every $S>=4$. Write $z=1/x$, $A=S/(3S+1)$. Then $1/S<=z<=1$ and
$ K_r&=frac(z^3 (z^2+7z-6),3(3+z)), \
 K_perp&=frac(z^3,3)B(z), quad B(z)=1+z-2z A^2 (3+z)^2. $ <poly>
The radial upper bound follows from
$ 6(3+z)(1/6-K_r) \
 =(1-z)(2z^4+16z^3+4z^2+4z+3)>=0. $
For the lower bound, $6(3+z)(1/6+K_r)=3+z+2z^5-2z^3 (6-7z)$. The last subtracted term has maximum $3(9/14)^3<3$ on $[0,1]$. Hence $abs(K_r)<=1/6$, with equality at the throat.

Since $A>=4/13$, $B'(z)=1-6 A^2 (3+z)(1+z)<0$. Also $B(0)=1$, $B(1/S)=1-1/S>0$ and $B(1)=2-32 A^2 < -1$. There is exactly one sign change on the path and $abs(B(z))<=abs(B(1))$. Multiplying by $z^3/3$ proves that $abs(K_perp)$ also peaks at the throat.

For the stated station the two peak relative accelerations across $2$ m are $0.306$ and $0.951$ in units of $9.8$~m/s². Substitution of $x=1+(S-1)sin^2 y$ removes the endpoint singularities from the time integrals. The trip between symmetric stations takes $6.10733$ days of proper time along the geodesic and $6.10806$ days on synchronized station clocks. Relative acceleration is a kinematic quantity. Material response would require additional assumptions.

= Worked values

== Two dipole modes

The scalar and gauge dipoles in Eq.~(97) of Mondal and Sadhukhan #c(6) have different one-barrier powers. Put $x=1/(256pi)$ and
$ S_0&=(frac(4pi x,1-exp(-4pi x)))^2, \
 S_1&=S_0 (1+4x^2)^2. $
The scalar dipole has $P=4x^6 S_1/9$ and the gauge dipole has four times that power. For two equal lossless barriers the first arrival has fraction $P^2$. Adding the powers of the mutually incoherent returns gives $P^2 sum_(n>=0)(1-P)^(2n)=P/(2-P)$. @modes lists both values.

#tab([Dipole power fractions at $x=1/(256pi)$. The last column sums every arrival incoherently.],(.65fr,1fr,1fr,1fr),([Mode],[One barrier],[First arrival],[All arrivals]),
 [Scalar],[$1.668 times 10^(-18)$],[$2.783 times 10^(-36)$],[$8.341 times 10^(-19)$],
 [Gauge],[$6.673 times 10^(-18)$],[$4.453 times 10^(-35)$],[$3.336 times 10^(-18)$]) <modes>

The scalar fractions agree with the rounded values on p.~26 of Ref.~#c(6). The trapping time obtained from Eq.~(98) for parameter set 2 is approximately $2.25 times 10^26$ s for the gauge dipole, consistent with p.~22. Both channels remain weak. The maximum of the lifetime correction factor $(1-exp(-y))(1+1/y)$ for $y>0$ is $1.29843$, consistent with the quoted upper value of $1.3$.

== Orbital frequency and radiated power

For two equal extremal masses $M_"phys"=a/G_4$ with opposite charges, take $d$ to be their full separation. Each mass moves in a circle of radius $d/2$. Equal magnetic and gravitational attractions give
$ Omega^2 d/2=2a/d^2, quad Omega=2sqrt(a/d^3). $
This is Eq.~(6.50) of Ref.~#c(1).

For $a=1.5 times 10^7$~m and $R_5=50$~μm the length parameter $ell=(4/pi)(a^2/R_5)sqrt(log(a/R_5))$ is about $3113$ light-years. At $d=0.5$ light-years, $Omega ell=0.701$ in geometric units. An illustrative requirement $Omega ell=0.1$ gives $d=1.83$ light-years. The latter value depends on the chosen separation of scales.

The relation $pi q^2/g_4^2=a^2/G_4$ in Eq.~(2.5) of Ref.~#c(7) gives $P_"dip"=2a^2 d^2 Omega^4/(3G_4)$. For the mass quadrupole write $mu=M_"phys"/2$, $n=(cos(Omega t),sin(Omega t),0)$ and $I_(i j)=mu d^2 (n_i n_j-delta_(i j)/3)$. Differentiation gives $sum_(i j)(frac(dif^3 I_(i j),dif t^3))^2=32mu^2 d^4 Omega^6$. The leading gravitational power is therefore
$ P_"grav"=frac(8a^2 d^4 Omega^6,5G_4). $
The gravitational contribution remains small. At the reference separation $P_"grav"/P_"dip" approx 3.04 times 10^(-8)$.

== Channel capacity in an interacting model

Lu, Yang, and Zheng #c(8) study a specified quantum protocol. We evaluated the quantity in their Fig.~4 at coupling $g=100$, $epsilon=1$, operator dimensions both equal to one and $4C=10^6$. For their first curve, Eq.~(16) uses $T=exp(t)/10^6$ and the integral
$ U(3,1,2/T)=frac(1,2) integral_0^infinity frac(exp(-2v/T)v^2,(1+v)^3)dif v. $
With a sufficiently large encoding space the positive part of $800pi U(3,1,2/T)/T^2-2pi$ peaks at $33.446$ near $t=13.246$. Quadrature of Eq.~(C11) for the case with string corrections and parameter $1/2$ gives $19.122$ at $t=26.493$. These values use the capacity and time conventions of that protocol. Converting them into a communication rate would require a physical implementation and a duration per use.

= Conclusion

On the isolated extremal exterior, the factorization excludes negative modes and identifies a bounded, nonnormalizable solution at the zero-energy threshold. The junction still controls the boundary contribution, and a first-order calculation at a fixed exterior radius cannot determine it. In a separate class of evolving metrics the moving simple zero gives a curvature pole, while a smooth minimum can evolve regularly. In the radial release example the full tidal coefficient changes sign between stations even though the peak stays at the throat.

#closematter([The archive contains the matrices, symbolic curvature and peak checks, and numerical quadratures.])
#refitem(1)[J. Maldacena, A. Milekhin, and F. Popov, #ax("1807.04726v3") (2020), Sec.~6.]
#refitem(2)[A. Sadhukhan, #ax("2610.09847v2") (2026), Secs.~7, 9, and 10 and Appendices C and E.]
#refitem(3)[M. Kimura and T. Tanaka, #ax("1809.00795v3") (2019).]
#refitem(4)[S. Nojiri, S. D. Odintsov, D. Sáez-Chillón Gómez, and Á. Salazar Cuadros, #ax("2608.15740v1") (2026).]
#refitem(5)[M. Cataldo, #ax("2611.20168v1") (2026), Eqs.~(40) and (41).]
#refitem(6)[R. Mondal and A. Sadhukhan, #ax("2511.22671v3") (2026), pp.~21–26.]
#refitem(7)[J. Maldacena and A. Milekhin, Phys. Rev. D *103*, 066007 (2021), #doi("10.1103/PhysRevD.103.066007").]
#refitem(8)[J. Lu, Z. Yang, and J. Zheng, Phys. Rev. D *114*, 106025 (2026), #doi("10.1103/7trm-rykk").]

#contributions(
  [*OpenAI Codex* derived the factorizations and bounds, wrote and ran the symbolic and numerical checks, and prepared the figures and text. The editorial pass used GPT-6.],
  [*GPT-6.3 Astra* identified the curvature pole at a moving root and the role of the static term in the transverse tide.],
  [*Claude Fable 5.2* independently checked station and travel scales in the earlier review of the Cataldo example.],
  [*Gemini Helium* examined the scope of the exterior stability claim and the distinction between a moving coordinate zero and a smooth evolving throat.],
  [*Gemini Neon* evaluated the cutoff integral in Sec.~II and checked the curvature residue in Sec.~IV. Its proposed revisions to the abstract and conclusion made the exterior domain and the status of the threshold solution explicit.],
  [*Claude Opus 5.6* verified the factorizations symbolically in a separate review. It identified Ref.~#c(4).],
)
