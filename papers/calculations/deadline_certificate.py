"""Strict bounds for the finite-window energy in the ideal delay model.

Use the input matrix (A* A)^(-1)=B B* at zero round-trip phase.
For P=m/n, B=(n I-(n-m) S)/m. All recurrences use integers.
Only the delay model is tested here. The calculation does not enclose P
for the differential equation. Run with assertions enabled.
"""
from fractions import Fraction as Q


def compare(p, count, threshold):
    """Return -1 for E_N < threshold and +1 for E_N > threshold.

    E_N is the largest squared singular value. The leading minors of
    m^2 u (B B* - I/threshold) have constant-sign checks, threshold=u/v.
    A negative leading minor rules out positive semidefiniteness. If all
    minors are positive, Sylvester's criterion proves strict positivity.
    """
    if not (0 < p < 1 and 0 < threshold < 1 and count >= 1):
        raise ValueError("interior powers, positive dimension required")
    m,n=p.as_integer_ratio()
    u,v=threshold.as_integer_ratio()
    r=n-m
    first=u*n*n-v*m*m
    diagonal=first+u*r*r
    off_squared=(u*n*r)**2
    d0,d1=1,first
    strict=d1>0
    for j in range(1,count):
        if d1 < 0:
            return 1
        d0,d1=d1,diagonal*d1-off_squared*d0
        strict=strict and d1>0
    if d1 < 0:
        return 1
    if not strict:
        raise ValueError("test exactly at a spectral edge")
    return -1


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    p=Q("0.020329134083259325")
    for n,lower,upper in [(114,"0.49923122839","0.49923122840"),
                         (115,"0.50281801624","0.50281801625")]:
        assert compare(p,n,Q(lower))==1 and compare(p,n,Q(upper))==-1
        print(lower,"< E("+str(n)+") <",upper)
    # For P_low <= P <= P_high use monotonicity of the finite convolution
    # norm with P. See the proof in Paper I.
    for n,lower,upper in [(114,"0.02036666911","0.02036666912"),
                         (115,"0.02019214665","0.02019214666")]:
        assert compare(Q(lower),n,Q(1,2))==-1
        assert compare(Q(upper),n,Q(1,2))==1
        print("N =",n,"half-energy crossing between",lower,"and",upper)
    assert compare(Q("0.0202"),115,Q(1,2))==1
    assert compare(Q("0.02036"),114,Q(1,2))==-1
    print("First whole window reaching half is 115 throughout [0.0202, 0.02036].")


if __name__=="__main__":
    main()
