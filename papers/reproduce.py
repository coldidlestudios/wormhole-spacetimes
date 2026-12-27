"""Recompute the papers from code in an empty directory. See README.md."""
import argparse
from importlib import metadata
from pathlib import Path
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from time import perf_counter

HERE=Path(__file__).resolve().parent
ARTICLES={"I":"01-Signals-and-tides","II":"02-Polar-scattering",
          "III":"03-Transmission-and-static-fields","IV":"04-Stability-curvature-and-tides"}
CHECKS={
    "I":("verify_waves","cavity","exterior","packet","deadline","deadline_certificate","finite_train",
         "finite_smooth","feedback","precision","precision_certificate",
         "tidal_symbolic","tides","elastic","review_controls"),
    "II":("axial","polar_symbolic","polar_scattering"),
    "III":("verify_waves","broad","broad_certificate","multipoles","lapse","review_controls"),
    "IV":("checks","curvature","mouth","peak")
}
PURE={"deadline_certificate","broad_certificate","precision_certificate"}


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--article",nargs="+",choices=list(ARTICLES),help="Default all four")
    arg.add_argument("--out",type=Path,default=Path("replay"))
    arg.add_argument("--time-domain",action="store_true",help="Include independent C++17 check for I")
    arg.add_argument("--papers",action="store_true",help="Also build figures and papers")
    arg.add_argument("--typeset-only",action="store_true",help="Regenerate figures and papers only")
    arg.add_argument("--stdlib",action="store_true",help="Only standard-library checks")
    opts=arg.parse_args()
    if not __debug__ or os.getenv("PYTHONOPTIMIZE"):
        arg.error("Assertions must be enabled.")
    if opts.stdlib and (opts.papers or opts.typeset_only or opts.time_domain):
        arg.error("--stdlib is a separate mode.")
    selection=list(dict.fromkeys(opts.article or ARTICLES))
    if opts.time_domain and "I" not in selection:
        arg.error("--time-domain requires I.")
    if opts.typeset_only and opts.time_domain:
        arg.error("Calculation options are incompatible with --typeset-only.")
    scripts=list(dict.fromkeys(f for a in selection for f in CHECKS[a]))
    if opts.stdlib:
        scripts=[s for s in scripts if s in PURE]
        if not scripts:
            arg.error("No standard-library checks in the selection.")
    if opts.time_domain:
        scripts.append("domain")
    out=opts.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        arg.error("Choose an empty or new output directory.")
    workenv=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",
                 PYTHONUTF8="1",PYTHONDONTWRITEBYTECODE="1")
    with tempfile.TemporaryDirectory(prefix="physics-paper-") as tmp:
        temp=Path(tmp)
        workenv["MPLCONFIGDIR"]=str(temp/"mpl")
        src=temp/"calculations"
        src.mkdir()
        for pattern in ("*.py","*.cpp"):
            for p in (HERE/"calculations").glob(pattern):
                shutil.copyfile(p,src/p.name)
        def run(name,*args,log=True):
            print("Running",name,*args,flush=True)
            start=perf_counter()
            cmd=[sys.executable,"-B","-X","utf8"]
            if name in PURE:
                cmd.append("-S")
            res=subprocess.run([*cmd,name+".py",*args],cwd=src,env=workenv,stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT,text=True,encoding="utf-8")
            if log:
                (out/"results"/(name+".txt")).write_text(res.stdout,encoding="utf-8")
            if res.returncode:
                print(res.stdout,flush=True)
                res.check_returncode()
            if not log and res.stdout:
                print(res.stdout,flush=True)
            print("  %.1f s"%(perf_counter()-start),flush=True)
        if not opts.typeset_only:
            (out/"results").mkdir()
            manifest=[platform.python_implementation()+" "+platform.python_version(),
                      platform.system()+" "+platform.machine()]
            deps=(HERE/"requirements.txt").read_text(encoding="utf-8-sig").splitlines()
            for dep in deps:
                package=dep.split("==")[0]
                try:
                    manifest.append(package+" "+metadata.version(package))
                except metadata.PackageNotFoundError:
                    manifest.append(package+" unavailable")
            (out/"results"/"versions.txt").write_text("\n".join(manifest)+"\n",encoding="utf-8")
            for name in scripts:
                run(name)
            print("Completed",len(scripts),"calculation scripts.",flush=True)
        if opts.papers or opts.typeset_only:
            import typst
            run("plots",*selection,log=False)
            shutil.copytree(temp/"figures",out/"figures")
            shutil.copyfile(HERE/"style.typ",temp/"style.typ")
            for a in selection:
                base=ARTICLES[a]
                shutil.copyfile(HERE/(base+".typ"),temp/(base+".typ"))
                data,warnings=typst.compile_with_warnings(str(temp/(base+".typ")),root=str(temp))
                if warnings:
                    raise ValueError([getattr(w,"diagnostic",str(w)) for w in warnings])
                (out/(base+".pdf")).write_bytes(data)
                print("Compiled",base,flush=True)
    print("Completed",*selection,"in",out)

if __name__=="__main__":
    main()
