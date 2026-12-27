#import "style.typ": *
#show: preprint.with(
  title:"Polar and axial gravitational scattering | by a massless Ellis–Bronnikov wormhole",
  short:"Gravitational scattering by an Ellis–Bronnikov wormhole",
  summary:[
  Axial and polar perturbations of a massless Ellis–Bronnikov wormhole share a quasinormal spectrum. The mode frequencies alone do not determine the reflected flux in each field. For a purely gravitational incident wave, the axial and polar transmission amplitudes agree, whereas the reflected gravitational flux depends on parity. At the quadrupole frequency $omega a=sqrt(6)$, where $a$ is the throat radius, the axial reflection amplitude vanishes. In the polar sector the reflected gravitational wave carries $8.06%$ of the incident flux. A reflected phantom scalar wave carries an equal negative flux, so the signed sum vanishes. We derive the scattering matrices in a radiation gauge, evaluate their finite limit at the axial reflection zero and compare them with direct integration of the coupled metric and scalar equations.
  ],
)

= Introduction

A quasinormal frequency specifies an outgoing solution in the absence of an incident wave. A scattering experiment specifies the incident wave and measures what leaves each end. The difference matters when the outgoing radiation contains more than one field. Two solutions may have the same characteristic frequencies and return different amounts of gravitational radiation.

Azad et al.~#c(1) obtained a threefold degeneracy in the quasinormal spectrum of a massless Ellis–Bronnikov wormhole. A numerical study of charged wormholes recovers the degeneracy in the neutral, zero-mass limit #c(2). Axial scattering on this background has also been calculated #c(3). In the polar sector the coupling to the supporting scalar has an observable consequence. It changes the composition of the reflected wave.

We consider linear waves on the static background
$ dif s^2&=-dif t^2+dif x^2+R^2 dif Omega^2, \
 D&=R^2=x^2+a^2, quad phi'_0=a/D. $ <background>
Here $x$ is signed proper distance, $a>0$ is the throat radius, and primes denote derivatives with respect to $x$. The mass at each infinity is zero. The field $phi_0$ has a kinetic term of opposite sign to that of an ordinary scalar. Its radiation contributes negative energy. The known radial instability #c(4) limits the physical interpretation of this stationary scattering problem.

A wave enters from $x=-infinity$ with no scalar component in its asymptotic radiation and no incidence from the right. We take $omega>0$, $k=omega a$ and $ell>=2$. The axial perturbation has parity $(-1)^(ell+1)$. Only the polar sector, of parity $(-1)^ell$, couples to the scalar. For the quadrupole, @powers gives fluxes relative to the incident gravitational flux. The transmitted scalar vanishes. For either parity the transmitted and reflected signed fluxes sum to one.

#tab([Quadrupole fluxes. $T$ is transmitted gravity in either parity. $R_a$ is reflected axial gravity. $R_g$ and $R_s$ are the gravitational and scalar contributions to polar reflection. Values are rounded separately.],(.52fr,.91fr,.91fr,.91fr,1.01fr),([$k$],[$T$],[$R_a$],[$R_g$],[$R_s$]),
 [1.0],[0.00029],[0.99971],[1.95943],[−0.95972],
 [1.5],[0.07975],[0.92025],[4.45402],[−3.53377],
 [2.0],[0.94774],[0.05226],[1.30657],[−1.25431],
 [$sqrt(6)$],[1.00000],[0.00000],[0.08061],[−0.08061],
 [3.0],[0.99986],[0.00014],[0.00360],[−0.00345]) <powers>

At $k=1.5$ the reflected gravitational flux exceeds four times the incident flux (@channels). At $k=sqrt(6)$ the signed reflected flux vanishes in both sectors. In the polar sector this zero is the sum $0.08061-0.08061$.

#fig("figures/flux.svg","The reflected gravitational flux rises above four. The scalar flux is negative. The sum with the transmitted flux is one.",[Outgoing fluxes for a pure polar gravitational quadrupole incident from the left. The solid curve gives reflected gravitational flux $R_g$, the dashed curve transmitted flux $T$ and the dash-dotted curve reflected scalar flux $R_s$. The vertical dotted line marks $k=sqrt(6)$.]) <channels>

= Polar perturbation equations

Fix the scalar sign in @background and take
$ R_(mu nu)=-2 partial_mu phi partial_nu phi, quad nabla_mu nabla^mu phi=0. $
Suppress the factor $cal(Y)exp(-i omega t)$, where $cal(Y)$ is a unit-normalized spherical harmonic. Let $L=ell(ell+1)$ and let $Omega_(A B)$ denote the unit sphere metric. In Regge–Wheeler gauge the nonzero polar coefficients are
$ h_(t t)&=h_(x x)=H, quad h_(t x)=-i omega P, \
 h_(A B)&=D K Omega_(A B), quad delta phi=u. $
The trace-free angular equation enforces $h_(t t)=h_(x x)$. With $F=H-K$, linearization gives
$ P'&=H+K, \
 D K'&= L P/2+x F+2a u, \
 D H'&=(L/2-omega^2 D)P+x F-2a u. $ <first>
The remaining first-order relation is
$ 4a(u'+frac(2x u,D))=&-(L-2)F \
 &-2 omega^2 (D K-x P). $ <constraint>
Eliminating derivatives in the $t t$ equation with @first leaves the difference of the two sides of @constraint divided by $4D$. This fixes the relative sign of the terms in $H$ and $K$.

= Reduction to a common operator

The following reduction recovers the common wave operator reported in Ref.~#c(1).

Define $Y=R u$ and $Z=F/R$. Subtraction of the last two equations in @first gives $F'=-omega^2 P-frac(4a u,D)$. Differentiating this identity and @constraint yields
$ u''+frac(2x,D)u'+(omega^2-L/D+frac(4a^2,D^2))u&=0, \
 F''-frac(2x,D)F'+(omega^2-frac(L-2,D))F&=frac(24a x,D^2)u. $ <second>
Introduce the operator
$ cal(A)=frac(dif^2,dif x^2)+q, quad q=omega^2-L/D+frac(3a^2,D^2). $
The rescaled system has the triangular form
$ cal(A)Y=0, quad cal(A)Z=g Y, quad g=frac(24a x,D^3). $ <tri>
Every pair of solutions of @tri gives a polar perturbation. The inverse for $omega!=0$ is
$ u&=Y/R, quad F=R Z, \
 P&=-(F'+4a u/D)/omega^2, \
 H&=(P'+F)/2, quad K=(P'-F)/2. $
Substitution recovers all four first-order equations without division by $x$.

Write $m=sqrt(L(L-2))$, $j=2a omega$ and $Delta=j^2-m^2$. For $Delta!=0$, set
$ c_1&=frac(4a (2 omega^2+L/D),Delta), \
 Z&=W+c_1 Y'-frac(1,2)c'_1 Y. $ <change>
For a homogeneous $Y$, direct differentiation gives
$ cal(A)(c_1 Y'-c'_1 Y/2)&=-(2 c'_1 q+c_1 q'+c'''_1/2)Y \
 &=g Y. $
Thus $cal(A) W=0$. Both homogeneous waves are arbitrary. At infinity the derivative in @change multiplies an outgoing traveling wave by its signed wave number times $i$. It preserves the outgoing branch at each end.

For nonzero complex quasinormal frequencies off the real axis, @change is invertible. The outgoing problem for the same operator occurs twice in the polar sector and once in the axial sector. This gives the common spectrum #c(1,2). The transformation is singular at two real frequencies. We treat the positive one directly in Sec.~V.

= Radiation at infinity

== Gravitational and scalar amplitudes

In Regge–Wheeler gauge the radial metric perturbation can grow with $R$. A radial coordinate change of that size changes $R delta phi$ at leading order because $phi'_0=a/D$. We therefore transform the metric and scalar together.

Use the covariant gauge generator $(T,X,D beta nabla_A cal(Y))$, with the harmonic understood in $T$ and $X$. Under $h mapsto h-cal(L)_xi g$ and $u mapsto u-a X/D$, the choices
$ T=-frac(H,2i omega), quad X=P+frac(H',2omega^2), quad beta=frac(H,2omega^2 D) $
eliminate the time components. The field equations give zero spatial trace. For example, the coefficient of the mixed radial-angular term becomes
$ frac(-L P/2+x K+2a u,omega^2 D) $
before division by $R$ in an orthonormal frame. Since $K=O(1)$ and $H,P=O(R)$, the mixed and radial orthonormal components fall at least as $R^(-2)$.

On a traveling branch $exp(i sigma omega x)$, $sigma=plus.minus 1$, let $Z$ and $Y$ denote its limiting amplitudes. Then $X/R -> -i sigma Z/(2 omega)$. The transverse strain has coefficient $-Z/(omega^2 R)$ multiplying the trace-free spherical Hessian of $cal(Y)$. Define
$ G=frac(m Z,4 omega^2), quad S=Y+frac(i sigma a Z,2omega). $ <physical>
The second term in $S$ is the scalar change induced by the radial coordinate shift. Between two gauges already having radiative $O(1/R)$ metric falloff, the time components at nonzero frequency constrain the corresponding time and radial shifts to $O(1/R)$ for traveling waves with the same derivative falloff. Their effect on $S$ vanishes at infinity.

The squared norm of the trace-free Hessian integrated over the unit sphere is $L(L-2)/2$ #c(5). The coefficients of gravitational and scalar energy flux are $1/(32pi G_"N")$ and $-1/(4pi G_"N")$, respectively, where $G_"N"$ is Newton's constant. The scalar sign follows from the action in Ref.~#c(1). Removing common averaging and frequency factors gives the signed flux along each branch,
$ cal(F)=abs(G)^2-abs(S)^2. $ <signed>

For the axial sector write $h_(t A)=b_0 X_A$, $h_(x A)=b_1 X_A$ with $X_A$ the sphere curl of the harmonic. The field equations give $b_0=i b'_1/omega$ and $cal(A)(b_1/R)=0$. The angular gauge shift $-b'_1 X_A/omega^2$ eliminates $h_(t A)$. The strain coefficient of $(nabla_A X_B+nabla_B X_A)/2$ becomes $2 b'_1/(omega^2 D)$. Its leading factor $2i sigma/(omega R)$ multiplying the amplitude of $b_1/R$ is the same at both ends for the transmitted wave.

== Reflection and transmission

For unit left incidence in the homogeneous equation let $t$ and $r$ denote transmission and reflection amplitudes in the global $x$ coordinate. The derivative in @change has opposite signs on incident and reflected branches. Thus the incident pair $(Z,Y)$ transmits as $t(Z,Y)$ and returns as
$ r(Z-2i omega c_1 (infinity) Y,Y). $
Converting both incoming and outgoing amplitudes by @physical gives matrices acting on $(G,S)^top$,
$ bold(T)&=t I, \
 bold(R)&=r/Delta mat(-(j^2+m^2), -2i j m; 2i j m, -(j^2+m^2)). $ <matrices>
For incidence from the right the off-diagonal entries change sign because $g(x)$ is odd. The pure-channel fluxes are unchanged. In particular a pure gravitational incident state has zero transmitted scalar.

With $J=op("diag")(1,-1)$ the matrices obey
$ bold(T)^dagger J bold(T)+bold(R)^dagger J bold(R)=J. $
There is a second check on the gauge transformation. Inserting $Z=W+i sigma omega c_1 (infinity)Y$ into @signed gives
$ cal(F)=-frac(Delta,16omega^4)abs(W)^2+frac(m^2,Delta)abs(Y)^2. $
The cross term cancels, so the two homogeneous waves conserve the signed flux separately. Dropping the shift from $S$ in @physical spoils this cancellation.

= The axial reflection zero

== A regular solution

At $omega_*=m/(2a)$, $Delta=0$ and @matrices has an apparent pole. Define $b=a sqrt(L/(L-2))$. Then $2 b omega_*=L$ and $omega_* (b^2-a^2)=b$. The exact solution
$ f(x)=-frac(x+i b,R)exp(i omega_* x) $ <mode>
satisfies $cal(A)f=0$ by substitution. At the left it is a unit incoming wave. At the right its amplitude is $-1$. Thus $t=-1$ and $r=0$ at $omega_*$, in the same phase convention at both infinities.

#fig("figures/polar-zero.svg","At k equal to the square root of six axial gravitational reflection vanishes while polar gravitational reflection is about 0.081.",[Gravitational reflection for $ell=2$ and pure gravitational incidence. The dotted line marks the axial reflection zero. The circle and square give the polar and axial limits obtained at the zero itself.]) <special>

For a unit incident master wave $Y=f$ with no incident $Z$, solve the sourced equation in @tri with outgoing boundary conditions. Let $M$ denote the reflected $Z$ coefficient. The Wronskian $f Z'-f' Z$ has derivative $g f^2$. Its right limit is zero and its left limit is $-2i omega_* M$. The analogous identity for $f^*$ gives no transmitted correction, since $g abs(f)^2$ is odd. Hence
$ M&=frac(1,2i omega_*) integral_RR g(x)f(x)^2 dif x \
 &=-frac(pi L,a^2)(L-1+m)exp(-m). $ <residue>
Closing in the upper half-plane gives a fourth-order pole at $x=i a$. Its residue is the third derivative of $(x-i a)^4 g f^2$ at that point divided by $3!$.

At this frequency $Y=S-i G$ on the incident branch. The reflected $Y$ vanishes, while the reflected $Z$ is $M(S-i G)$. In the radiation basis,
$ bold(T)=-I, quad bold(R)=frac(a M,2 omega_*)mat(-i,1;-1,-i). $ <reg>
For incident $(G,S)=(1,0)$ the reflected amplitudes have equal squared moduli,
$ frac(pi^2 L,L-2)(L-1+m)^2 exp(-2m). $ <conversion>
For $ell=2$ this gives $0.0806069220$, as shown in @special. The equality of the moduli accounts for the zero signed sum.

== Limit from neighboring frequencies

The zero in $r$ must cancel the pole in @matrices with the correct complex phase. To check this, differentiate the left-incident axial solution with respect to frequency at $omega_*$. Its Wronskian with $f$ has derivative $-2omega_* f^2$. Subtract the free-wave identity to cancel the oscillatory boundary terms. Since $t=-1$ and $r=0$ there, only the reflection derivative contributes, giving
$ i frac(dif r,dif omega)(omega_*)=-integral_RR [f^2-exp(2i omega_* x)] dif x. $ <slope>
The oscillatory integrand has an envelope $O(1/abs(x))$ at either infinity. The pole at $i a$ gives
$ frac(dif r,dif omega)(omega_*)=-frac(i pi(a+b)^2,a) exp(-m)=frac(2i a^3 M,m^2). $
Using this slope in @matrices recovers @reg from both sides.

= Numerical and symbolic checks

A symbolic calculation forms the perturbed connection, Ricci tensor and scalar divergence, using the spherical harmonic equation to eliminate angular derivatives. It verifies the seven potentially nonzero Einstein components, the scalar equation, the inverse reduction, the gauge transformation and the residue.

For the numerical check we integrate two right-outgoing solutions of @first and @constraint in the original four variables. Expanding them at the left in incoming and outgoing columns and inverting the incident block yields both scattering matrices. The boundary expansions use the coupled waves in @tri. Interior evolution uses neither @change nor @matrices. The analytic and numerical methods share the radiation convention in @physical.

In units $a=1$ we match at $abs(x)=32$ and $56$ with inverse-radius expansions of orders 14 and 18, respectively. We use the DOP853 integrator with relative tolerance $10^(-12)$. For twelve frequency and multipole pairs with $ell=2,3,4$, the largest absolute difference between complex matrix entries is $8.51 times 10^(-9)$ across the two cuts. An oscillatory quadrature of @residue agrees with the three analytic values to within $10^(-12)$ in absolute value. The largest signed flux residual over these runs is less than $2 times 10^(-9)$.

@higher tests @conversion at the three axial zeros. The reflected powers decrease rapidly with angular index. For $ell=4$ the gravitational contribution is already below $10^(-12)$ in power. A measurement of the total reflected flux alone would give zero for all three examples. The numerical comparison therefore uses each outgoing amplitude separately.

#tab([Polar gravitational reflection at the axial reflection zero for unit gravitational incidence. The numerical value uses the original perturbations with $abs(x)=56$ and $a=1$. The last column gives the absolute difference between the numerical and analytic powers.],(.35fr,.71fr,1.18fr,1.04fr),
([$ell$],[$omega_* a$],[@conversion],[Difference]),
[2],[2.44949],[0.08060692],[$6.16 times 10^(-11)$],
[3],[5.47723],[$1.7443 times 10^(-6)$],[$1.28 times 10^(-15)$],
[4],[9.48683],[$5.2325 times 10^(-13)$],[$7.13 times 10^(-21)$]) <higher>

= Conclusion

The common radial operator determines the quasinormal frequencies. Transmission preserves the propagation direction, so the conversion factors for the radiation amplitudes cancel. Reflection reverses the direction, and the factors remain. At the frequency where axial reflection vanishes, a purely gravitational incident wave of polar parity produces two reflected waves. The gravitational wave carries positive flux and the phantom scalar carries an equal negative flux. Their signed sum vanishes even though the reflected gravitational field is nonzero.

These results concern linear monochromatic scattering on a fixed background. A detector response would also depend on the source spectrum, observing time and polarization sensitivity.

#closematter([The calculation archive includes the two symbolic reductions, the original-variable integration and the quadrature and reflection-slope tests.])
#refitem(1)[B. Azad, J. L. Blázquez-Salcedo, X. Y. Chew, J. Kunz, and D. Yeom, Phys. Rev. D *107*, 084024 (2023). See also #ax("2212.12601v1").]
#refitem(2)[J. L. Blázquez-Salcedo, L. M. González-Romero, F. S. Khoo, J. Kunz, and P. Navarro Moreno, Phys. Rev. D *114*, 084019 (2026), #ax("2607.18399v2"), Sec.~5.1.]
#refitem(3)[J. Riley, #ax("2604.14238v5") (2026).]
#refitem(4)[J. A. González, F. S. Guzmán, and O. Sarbach, Class. Quantum Grav. *26*, 015010 (2009), #ax("0806.0608v2").]
#refitem(5)[K. Martel and E. Poisson, Phys. Rev. D *71*, 104003 (2005), #ax("gr-qc/0502028v1"), Secs.~III and VI.]

#contributions(
  [*OpenAI Codex* derived the reduction and scattering matrices, implemented and ran the symbolic and numerical checks, and prepared the figures and text. The editorial pass used GPT-6.],
  [*Claude Fable 5.2* found a sign error in an earlier draft and supplied the independent reflection-slope test in Sec.~V.],
  [*Gemini Neon* proposed clearer wording in the abstract and Sec.~VII for the cancellation of the reflected fluxes. Its contribution was editorial.],
  [*Claude Opus 5.6* integrated the original equations in a separate review and reproduced the tabulated powers.],
)
