#import "style.typ": *
#show: preprint.with(
  title:"Transmission at low frequency and static boundary data | in two-ended wormhole geometries",
  short:"Transmission and static boundary data",
  summary:[
  Low-frequency waves and static fields pose different boundary problems in a two-ended wormhole. On a massless Ellis–Bronnikov background Guvendi, Furtado and Mustafa found that the leading transmitted power of electromagnetic dipoles scales as the sixth power of frequency. We derive the coefficient for every multipole and extend the law to axial gravitational waves, whose quadrupole power scales as the tenth. For a more slowly decaying barrier, we bound the limiting power under symmetric truncation. In one example the turning point lies at about 494 throat radii. The limiting power is roughly 147 orders of magnitude below the power at a cut of 50 throat radii. In the static problem a shell of strength $M$ lies at $x=d=10a$, where $a$ is the throat radius. We set the potential to zero at the opposite infinity. In units of $M/d$, its magnitude at $x=-d$ is 0.0316 for equal end potentials and 0.9967 for zero flux beyond the shell. We identify the assumptions under which the static equation describes a lapse perturbation.
  ],
)

= Introduction

An incident wave specifies an incoming energy flux at one end of a wormhole. For a static shell, the flux is proportional to the radial derivative of the potential times the area of a sphere. The field equation fixes the jump in this flux at the shell. The boundary data determine how it divides between the two ends. This distinction affects comparisons of long waves with a static gravitational perturbation.

Riley #c(1) studies both problems on several geometries. We examine the low-frequency limit, the choice of numerical integration interval and the static boundary conditions. Equation numbers from that work refer to arXiv version 5.

= Waves on the Ellis–Bronnikov geometry

== Scattering data

Measure proper distance $x$ in units of throat radius $a$ and put $k=omega a/c$, $L=ell(ell+1)$. The areal radius is $a sqrt(1+x^2)$. With time dependence $exp(-i omega t)$ the radial equation is
$ U''+(k^2-V)U=0, \
 V=frac(L,1+x^2)-frac(3g,(1+x^2)^2). $ <ellis>
The electromagnetic modes have $g=0$, $ell>=1$. Axial gravitational modes have $g=1$, $ell>=2$. For incidence from the left, the limiting forms are $exp(i k x)+r exp(-i k x)$ at the left and $t exp(i k x)$ at the right. Both ends have wave number $k$. Hence the transmitted power fraction is $T=abs(t)^2$.

@quad gives the power for the axial quadrupole at three frequencies.

#tab([Axial quadrupole power from outgoing solutions of @ellis.],(1fr,1fr),([$k$],[$T$]),
 [0.5],[$9.2592 times 10^(-8)$],
 [1.0],[0.00029138],
 [2.0],[0.94774]) <quad>

We integrate a unit outgoing solution from the right to the center and use its Wronskian with its reflection. A full-line Numerov recurrence initialized with centrifugal asymptotics at $80/k$ agrees to within $2.1 times 10^(-7)$ relative over twelve tests. For the electromagnetic dipole, subtracting the four reflected powers of Guvendi, Furtado, and Mustafa #c(2) from unity gives agreement within $4 times 10^(-13)$ in absolute power.

== Threshold coefficient

Set $nu=sqrt(1+3g)$. At $k=0$ use $x=tan u$ and $U=sec u thin y$. Equation (1) becomes
$ frac(dif^2 y,dif u^2)+(nu^2-L sec^2 u)y=0. $
Let $h_+$ be the solution for $U$ asymptotic to $x^(-ell)$ at the right. In terms of the Gauss hypergeometric function $F$,
$ h_+ &=(cos u)^ell F(A,B;C;z), \
 A&=ell+1+nu, quad B=ell+1-nu, \
 C&=ell+3/2, quad z=(1-sin u)/2. $
The connection formula at $z=1$ #c(3) gives $h_+ ∼ cal(B) abs(x)^(ell+1)$ at the left, with
$ cal(B)=frac(2^(2ell+1) Gamma(ell+3/2)Gamma(ell+1/2),Gamma(ell+1+nu)Gamma(ell+1-nu)). $ <coeff>
Thus $h_- (x)=h_+ (-x)$ satisfies $abs(W(h_-,h_+))=(2ell+1)cal(B)$.

Let $f_+$ be the unit outgoing solution at positive frequency. On compact intervals, with first derivatives,
$ k^ell f_+ -> i^ell (2ell-1)!! h_+ quad (k -> 0^+). $ <match>
To justify the matching, take the centrifugal equation on $x>=1$ as the reference problem. Its outgoing solution is a finite Hankel polynomial times a phase #c(3). The remainder $w=V-L/x^2$ is $O(x^(-4))$. For $0<k<=1$, set $H(x)=(k+1/x)^ell$. The outgoing reference solution multiplied by $k^ell$ has magnitude at most $C_0 H(x)$.

The Volterra kernel $G_k (x,t)$ of the reference equation is the antisymmetric product of the two Riccati–Bessel solutions divided by $k$. For small argument $z$ their sizes are $O(z^(ell+1))$ and $O(z^(-ell))$. Both are bounded for $z>=1$. Splitting into $k t<=1$, $k x<=1<=k t$ and $1<=k x$ gives
$ abs(G_k (x,t)) H(t)/H(x)<=C_1 t quad (t>=x). $
The $n$th iterate in the weighted norm is bounded by a constant times $I(x)^n/n!$, with $I(x)=C_1 integral_x^infinity t abs(w(t))dif t$. Dominated convergence gives the zero-frequency limit with the normalization in @match. The differential equation then gives derivative convergence and continuation to the center.

Reflecting the right solution gives $f_-$. Using $T=4k^2/abs(W(f_-,f_+))^2$ with @coeff and @match yields
$ lim_(k -> 0^+) frac(T,k^(4ell+2)) = frac(4[(ell-nu)!(ell+nu)!]^2,pi^2[(2ell-1)!!(2ell+1)!!]^4). $ <threshold>
In particular the electromagnetic dipole transmission amplitude scales as $k^3$ and its power as $k^6$ (see @dipole). For fixed $ell>=2$, the axial to electromagnetic power ratio tends to $((ell+2)/(ell-1))^2$. At $k=0.001$ the largest relative deviation from the leading law among radiative modes through $ell=6$ is below $9 times 10^(-6)$. For electromagnetic waves ($nu=1$) @threshold is Eq.~(42) of Ref.~#c(2). Those authors derived the exponent and checked the coefficient numerically for the first four multipoles. The present derivation gives the coefficient for every multipole and adds the axial gravitational case.

#fig("figures/threshold.svg","The transmitted dipole power divided by the sixth power of frequency approaches a constant near 0.0200.",[Electromagnetic dipole on the Ellis–Bronnikov background. The solid curve gives $T/k^6$ from the wave equation. The dashed line marks the limit $16/(81pi^2)$ from @threshold.],move:false) <dipole>

= Dependence on the outer boundary

== Finite truncation

The dipole potential of Eq.~(23) of Ref.~#c(1) is
$ V=2(1+x^2)^(-1/n). $ <broad>
For $n>=2$ the geometry lacks the usual asymptotically flat ends. We test the sensitivity to the domain by setting $V=0$ outside $[-X,X]$ and imposing free waves there. Write $T(X)$ for the resulting power.

For $n=4$ and $k=0.30$, $V=k^2$ at
$ x_"t"=sqrt((2/k^2)^4-1) approx 493.826. $
Both $X=50$ and $100$ therefore end inside the classically forbidden region. @cuts compares these two choices. At $n=4$, $k=0.30$ doubling $X$ lowers the power by about 33 orders of magnitude. Even at $k=0.50$ the change exceeds two orders of magnitude. The comparison tests the sensitivity to $X$ under the free-wave matching condition stated above.

#tab([Dipole power for @broad at two cuts.],(.3fr,.4fr,1fr,1fr),([$n$],[$k$],[$X=50$],[$X=100$]),
 [1],[0.3],[$1.854 times 10^(-5)$],[$1.863 times 10^(-5)$],
 [2],[0.1],[$1.291 times 10^(-30)$],[$6.606 times 10^(-42)$],
 [4],[0.3],[$2.098 times 10^(-54)$],[$3.105 times 10^(-87)$],
 [4],[0.5],[$3.802 times 10^(-40)$],[$1.165 times 10^(-42)$],
 [4],[1.0],[$1.480 times 10^(-4)$],[$1.334 times 10^(-4)$]) <cuts>

#fig("figures/cut.svg","The logarithm of the transmitted fraction falls steeply over the first 494 radii. The positions 50, 100 and 280 are all before the turning point.",[Finite-domain power for $n=4$, $k=0.30$. Circles mark the cuts $50$, $100$ and $280$. The dashed line locates the turning point. Oscillations beyond it are small on this logarithmic scale.]) <domain>

== A bound on all larger domains

Write $p=U'/k$ and let $M$ map $(U,p)$ from 0 to $X$. Its columns $(u_i,p_i)$ start from the standard basis. The Wronskian gives $det M=1$. Reflection yields the full transfer matrix $M J M^(-1) J$, where $J=op("diag")(1,-1)$. For a real transfer with entries $a,b,c,d$ and determinant one, matching plane waves at both cuts gives $4/[(a+d)^2+(b-c)^2]$ for the power. Applying this formula to the full matrix gives
$ T(X)=frac(1,E_1 E_2), quad E_i=u_i^2+p_i^2. $ <energy>
The norms avoid subtraction of nearly equal incident and reflected powers. The second column has initial derivative $k$. Using initial derivative one instead introduces a factor of $k^2$ in the numerator. In free space @energy gives unity. For $V=2k^2$ on the interval it gives $op("sech")^2 (2k X)$.

Both column energies increase up to the turning point. Beyond it let $h=1-V/k^2$ and $H=p^2+h u^2$ for either column. Then $H'=h'u^2>=0$ and $E>=H$. In the forbidden region $p$ is nondecreasing for these initial data. Interval integration for $n=4$, $k=0.30$ gives $p_i (300)^2>E_i (280)$ for each column. Hence $E_i (X)>=E_i (280)$ also holds throughout the allowed region. At $X=280$,
$ 2.04645 < 10^162 T(280)<2.04646, $
so that
$ T(X)<2.05 times 10^(-162) quad (X>=280). $
This estimate does not require monotonicity of the power beyond the turning point. The behavior before the turn is visible in @domain.

== The limiting power

The plane-wave phase of a long-range scattering problem can continue to drift. For the power we can bound the entire tail. For $x>=500$ define
$ J_0=frac(p^2+h u^2,sqrt(h)), quad q=frac(h',2k h^(3/2)), quad I=J_0+q u p. $ <invariant>
Here $q$ decreases to zero. Differentiating gives $J_0'=-q(u p)'$ and $I'=q' u p$. Since $2abs(u p)<=J_0$, at any cut with $q(X)<2$,
$ abs((log I)')<=frac(-q',2-q). $
The right side integrates to $-log(1-q(X)/2)$. Thus $I$ has a finite positive limit, which is also the limit of $E$ because $h->1$ and $q->0$. If $d_*=1-q(X)/2$, then
$ I(X)d_*<=E(infinity)<=I(X)/d_*. $
Applying this to both columns and taking reciprocals encloses $T_infinity=lim_(X->infinity)T(X)$. The resulting intervals shrink even as the finite-cut values oscillate (@tail).

#tab([Symmetric truncations for $n=4$ and $k=0.30$. Both power columns are in units of $10^(-202)$. The last column encloses the limit with outward rounding.],(.73fr,.92fr,1.38fr),([$X$],[$T(X)$],[$T_infinity$]),
 [1000],[3.30361],[9.614 to 9.685],
 [2000],[11.99838],[9.643 to 9.655],
 [4000],[6.51303],[9.647 to 9.651]) <tail>

The last row yields the enclosure
$ 9.647 times 10^(-202)<T_infinity<9.651 times 10^(-202). $ <bound>
The limiting amplitude magnitude is about $3.106 times 10^(-101)$. This result applies to the sequence of cuts defined above. A physical junction to a different exterior would define its own scattering problem.

== Control of the numerical error

The enclosure includes propagation to the cut as well as the tail. On a cell $x=x_0+d y$, $0<=y<=1$, write $V=sum_i a_i y^i$ and $U=sum_i c_i y^i$. For $n=4$ the relations are
$ 2(1+x_0^2)(i+1)a_(i+1)&=-(4i+1)x_0 d a_i \
 &quad -(2i-1)d^2 a_(i-1), \
 c_(i+2)&=frac(d^2,(i+1)(i+2)) sum_(j=0)^i Q_j c_(i-j), $ <series>
where $a_(-1)=0$, $Q_0=a_0-k^2$ and $Q_j=a_j$ for $j>0$. Use $d=1/8$ up to $x=8$ and $d=1$ thereafter. Integer endpoints at scale $10^34$ enclose the operations, starting from a fourth root bounded by integer square roots.

For $abs(y)<=4$ the physical disk stays at least $1/2$ from both branch points $plus.minus i$. Thus $abs(V-k^2)<3$. Integrating the first-order system for $(U,U')$ along a radius bounds each local unit column by $exp(12)<3^12$. Cauchy's estimate bounds the tails in displacement through degree 38 and in the derivative through degree 37 by $3^12/(3 dot 4^37)$ each.

Direct interval multiplication suffices to $x=500$. Farther out, $h>1/256$ and
$ frac(dif,dif x) (u^2+frac((u')^2,k^2 h)) = -frac((u')^2 h',k^2 h^2)<=0. $
The error between two exact solutions obeys the same equation. We accumulate local error in this nonincreasing norm, charging at most $e_u+64e_(u')$ for absolute component errors $e_u,e_(u')$. This controls rotations of the solution in the allowed region without treating each component as an independent growing mode. The terminal bounds then enter @invariant.

= Static fields

== A shell with specified end potentials

Restore a dimensional signed distance $x$. For a shell monopole of strength $M>0$ at $x=d>0$, consider
$ [(x^2+a^2)Phi']' &=M delta_"D" (x-d), \
 Phi(-infinity)&=0, quad Phi(+infinity)=U. $ <shell>
Here $U$ denotes an end potential. The flux variable $(x^2+a^2)Phi'$ takes constant values $C_-$ for $x<d$ and $C_+$ for $x>d$, referred to increasing $x$. Integration through the shell fixes only $C_+-C_-=M$. Integrating the two branches to infinity, with $alpha=arctan(a/d)$, gives
$ C_- =frac(a U-M alpha,pi), quad Phi(-d)=frac(C_- alpha,a). $ <split>
This freedom has an electrostatic counterpart #c(4).

#tab([Static monopole at $d=10a$. The flux is positive in the direction of increasing $x$. The last column gives the magnitude of the potential at $-d$ in units of $M/d$.],(1.25fr,.93fr,1.05fr),([End data],[$C_-/M$],[$d abs(Phi(-d))/M$]),
 [Equal potentials],[−0.0317255],[0.0316204],
 [$C_+=0$],[−1],[0.9966865]) <ends>

For equal end potentials the relative magnitude is $d alpha^2/(pi a)$ and vanishes as $d/a$ grows. Setting $C_+=0$ instead fixes $U=-M(pi-alpha)/a$ and gives
$ frac(d alpha,a)=1-frac(1,3)(a/d)^2+O((a/d)^4). $
This reproduces Eq.~(22) of Ref.~#c(1). Both choices solve the same shell equation. The influence of a source beyond a Schwarzschild throat, and whether it can be observed, has been debated in Refs.~#c(5,6,7). @ends and @staticplot show the effect of changing only the boundary data.

#fig("figures/monopole.svg","The relative potential tends to one for full left flux and decreases toward zero for equal end potentials.",[Potential magnitude on the far side in units of $M/d$. The solid curve gives $C_+=0$, equivalently $C_-=-M$. The dashed curve gives zero potential at both ends.]) <staticplot>

== Higher multipoles

With $a=1$ the source-free equation is $[(1+x^2)Phi'_ell]'=L Phi_ell$. The even solution normalized to one at the throat is $F(-ell/2,(ell+1)/2;1/2;-x^2)$. Its growing coefficient is
$ C_ell=frac(sqrt(pi) Gamma(ell+1/2),Gamma((ell+1)/2)^2). $
For $ell=1,2,3$ this gives $pi/2$, $3$ and $15pi/8$, consistent with Table IV of Ref.~#c(1).

For zero potential at both ends let $p(x)=frac(h_+ (x),sqrt(1+x^2))$ with $nu=0$ in @coeff and the corresponding zero-frequency solution. The Green function for a unit flux jump at $d$ is $-frac(p(max(x,d))p(-min(x,d)),(2ell+1)cal(B))$. Consequently
$ frac(Phi_ell (-d),Phi_ell (d))=frac(p(d),p(-d)) ∼ frac(1,cal(B) d^(2ell+1)). $
For a dipole at $d=10$ the ratio is approximately $0.00010546$. This ratio uses the field on the source shell as its denominator. The monopole comparison in @ends uses $M/d$.

= Static lapse perturbations

In units $G=c=1$ consider the static metric $-N^2 dif t^2+h^2 dif x^2+R^2 dif Omega^2$. Write $S$ for the density plus the spatial stress trace. The static Einstein equation gives
$ (R^2 N'/h)'=4pi h R^2 N S. $
Choose a background with $h_0=1$ and put $Phi=delta N/N_0$, $H=delta h$ and $p=2delta R/R_0-H$. Varying the equation and canceling background terms gives
$ (R_0^2 N_0^2 Phi')' &=4pi R_0^2 N_0^2 (delta S+2H S_0) \
 &quad -R_0^2 N_0 N'_0 p'. $ <lapse>
Holding the spatial metric and $S$ fixed makes the right side zero, giving the conservation law in Appendix B of Ref.~#c(1).

A radial relabeling generated by $xi(x)$ adds $xi N'_0/N_0$ to $Phi$ in the positive Lie derivative convention. At fixed areal radius the combination $Phi-delta R thin N'_0/(R'_0 N_0)$ is invariant where $R'_0!=0$. Exactly at a minimum an alternative radial reference is needed.

For a vacuum example, vary the Schwarzschild mass by $m$ at fixed areal radius $r$. Write $F=1-2M/r$ and use the background proper derivative $sqrt(F)partial_r$. Then $Phi=-m/(r-2M)$, $H=-Phi$ and $r^2 F Phi'=m/sqrt(F)$. The latter quantity varies even in vacuum. Its derivative is precisely the spatial term of @lapse.

A second illustration uses the Damour–Solodukhin geometry #c(8) with fixed spatial metric and unit throat radius. Put $w=sqrt(1-1/r)$ and $N_0^2=(lambda^2+w^2)/(1+lambda^2)$. On one side the potential drop per unit flux is
$ J(w)&=integral_0^w frac(2(1+lambda^2),lambda^2+v^2) dif v \
 &=frac(2(1+lambda^2),lambda) arctan(w/lambda). $
A unit end-to-end difference drives flux $1/(2J(1)) ∼ lambda/(2pi)$ for small positive $lambda$. With equal end potentials and a unit jump at $r=1.5$, the fraction directed to the opposite end is $0.002345$ at $lambda=0.01$.

For the profiles underlying @broad, the corresponding integral includes $integral^infinity x^(-2/n)dif x$. It diverges for $n>=2$. On those unmodified ends a nonzero constant monopole flux is incompatible with finite limiting potentials.

#colbreak()
= Conclusion

The Ellis power laws follow from the zero-frequency connection coefficients at the two ends. For the slowly decaying wave potential the turning point can lie well outside a nominally large computational domain. The power limit in @bound accounts for this tail. A static monopole presents a different boundary problem. The source strength fixes the jump in static flux, while the end potentials determine its partition. A causal response to motion of the source would require a time-dependent calculation.

#closematter([The archive supplies the outgoing-wave integrator, the full-line recurrence, the integer enclosure through $X=4000$, and the static multipole and lapse calculations.])
#refitem(1)[J. Riley, #ax("2604.14238v5") (2026). The version of record is Phys. Rev. D *114*, 044030 (2026), #doi("10.1103/9xyc-f581").]
#refitem(2)[A. Guvendi, C. Furtado, and O. Mustafa, #ax("2611.15662v2") (2026), Eq.~(42) and Table I.]
#refitem(3)[NIST Digital Library of Mathematical Functions, Secs.~#link("https://dlmf.nist.gov/10.49")[10.49], #link("https://dlmf.nist.gov/10.52")[10.52], and #link("https://dlmf.nist.gov/15.8")[15.8].]
#refitem(4)[B. Boisseau and B. Linet, #ax("1207.0377v1") (2012).]
#refitem(5)[D.-C. Dai and D. Stojkovic, Phys. Rev. D *100*, 083513 (2019), #ax("1910.00429").]
#refitem(6)[S. Krasnikov, Phys. Rev. D *101*, 068301 (2020), #ax("1910.07839v3").]
#refitem(7)[D.-C. Dai and D. Stojkovic, Phys. Rev. D *101*, 068302 (2020), #ax("1912.07793").]
#refitem(8)[T. Damour and S. N. Solodukhin, Phys. Rev. D *76*, 024016 (2007), #ax("0704.2667v1").]

#contributions(
  [*OpenAI Codex* derived the threshold law, the tail bound and the lapse variation. It wrote and ran the calculations, prepared the figures and drafted the paper. The editorial pass used GPT-6.],
  [*Gemini Helium* checked the dependence on the cut in Sec.~III and the static flux split in Sec.~IV. A second calculation used rescaled integration at two cuts and direct field matching for a rectangular barrier.],
  [*Gemini Neon* supplied a second cut calculation using the phase and logarithmic amplitude of the wave. Its backward integration checked the transmitted power without using parity. It also checked the lapse variation in Sec.~V and proposed revisions to the abstract.],
  [*Claude Opus 5.6* recomputed the threshold law, finite cuts and static values in a separate review. It identified the overlap with Eq.~(42) of Ref.~#c(2).],
)
