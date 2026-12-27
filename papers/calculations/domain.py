"""Build the independent C++17 wave solver in a temporary directory."""
from pathlib import Path
import os
import re
import shutil
import subprocess
import tempfile


def run():
    compiler=os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise RuntimeError("Install a C++17 compiler (g++ or clang++) or set CXX")
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/("domain.exe" if os.name=="nt" else "domain")
        subprocess.run([compiler,"-std=c++17","-O3","-ffp-contract=off",
                        str(Path(__file__).with_name("time_domain.cpp")),"-o",str(exe)],check=True)
        def check(lam,nt,span,correction,rise=1):
            line=subprocess.check_output([str(exe),str(lam),"115",str(nt),str(span),
                                          str(correction),str(rise)],text=True).strip()
            print(line,flush=True)
            return float(re.search(r"time_fraction ([\d.]+)",line).group(1))

        check(.00629988895756,240,0,0)
        for lam,nt,ref in [(.00629988895756,120,.498646371),
                           (2.4488111063e-6,260,.500375530)]:
            for correction in [0,1]:
                vals=[check(lam,nt*m,150,correction) for m in [1,2,4]]
                print("change between two finest grids",vals[2]-vals[1],flush=True)
            far=check(lam,4*nt,300,1)
            check(lam,8*nt,150,0)
            fine=check(lam,8*nt,300,1)
            outer=check(lam,8*nt,600,1)
            print("spectral answer, differences at 4 and 8 times initial resolution",ref,
                  far-ref,fine-ref,outer-ref,flush=True)
            assert max(abs(fine-ref),abs(outer-ref))<.00002
            assert abs(far-ref)<.00006
            assert (far>.5)==(ref>.5)
            train=check(lam,4*nt,300,1,-1)
            print("time domain repeated train, transmitted by 115",train,flush=True)
            assert abs(train-(.37751 if lam>.001 else .40834))<.00015
        print("Time-domain controls passed.")


if __name__=="__main__":
    run()
