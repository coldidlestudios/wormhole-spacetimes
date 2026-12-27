"""Verify an extracted copy or compare a local rebuild with the included files."""
from pathlib import Path
import argparse
import hashlib
import re
import sys
from reproduce import HERE, ARTICLES, CHECKS, PURE


def files():
    for line in (HERE/"SHA256SUMS.txt").read_text(encoding="utf-8-sig").splitlines():
        digest, name = line.split("  ", 1)
        path = (HERE/name).resolve()
        if not path.is_relative_to(HERE):
            raise ValueError(name)
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Missing or changed file "+name)
        yield path


def check_links(items):
    count = 0
    known = set(items) | {HERE / 'SHA256SUMS.txt'}
    for item in known:
        if item.suffix != ".md":
            continue
        for target in re.findall(r"\]\(([^)\n]+)\)",item.read_text(encoding="utf-8-sig")):
            if target.startswith(("https://", "#")):
                continue
            dest = (item.parent/target.split("#")[0]).resolve()
            if dest not in known and not (dest.is_dir() and dest.is_relative_to(HERE)):
                raise ValueError(f"Broken local link in {item.name} to {target}")
            count += 1
    return count


def controls():
    results = {p.stem:p.read_text(encoding="utf-8-sig") for p in (HERE/"results").glob("*.txt")}
    names = set().union(*CHECKS.values()) | {"domain","versions"}
    assert results.keys() == names
    assert "throughout [0.0202, 0.02036]" in results["deadline_certificate"]
    assert "Verified 2.91298e-6" in results["precision_certificate"]
    rows = re.findall(r"At axial zero, analytic RG and absolute power discrepancy (\S+) (\S+)",
                      results["polar_scattering"])
    assert len(rows) == 3 and round(float(rows[0][0]), 5) == .08061
    assert all(float(r[1]) < 1e-10 for r in rows)
    assert "9.647e-202 < T_infinity < 9.651e-202" in results["broad_certificate"]
    assert "Gradient 8/15 extra potential at 5 percent -2/75" in results["mouth"]
    assert "Time-domain controls passed" in results["domain"]
    assert len(list((HERE/"figures").glob("*.svg"))) == 15
    sources = (HERE/"SOURCES.md").read_text(encoding="utf-8-sig")
    linked, figures, tables = 0, set(), 0
    for stem in ARTICLES.values():
        body = (HERE/(stem+".typ")).read_text(encoding="utf-8-sig")
        refs = list(map(int, re.findall(r"^#refitem\((\d+)\)", body,flags=re.M)))
        calls = {int(v) for ids in re.findall(r"#c\(([\d, ]+)\)",body) for v in ids.split(",")}
        assert set(refs) == calls and refs == list(range(1,len(refs)+1)), (stem,set(refs)^calls)
        linked += len(refs)
        for code in re.findall(r'#(?:ax|doi)\("([^"]+)"\)', body):
            assert code in sources, code
        figures.update(re.findall(r'#fig\("(figures/[^"]+)"', body))
        tables += body.count("#tab(")
    assert figures == {p.relative_to(HERE).as_posix() for p in (HERE/"figures").glob("*.svg")}
    print("Included records:", len(results)-1, "calculations,", len(PURE), "standard-library scripts,",
          len(figures), "figures,", tables, "tables,", linked, "bibliography entries.")


def compare(root):
    # Exact text here is a repeatability check on the reference environment.
    # Floating-point libraries, font versions and platforms can change the last digits or layout.
    reports = [p for p in (root/"results").glob("*.txt") if p.name != "versions.txt"]
    figures = list((root/"figures").glob("*.svg"))
    pages, differences = 0, []
    for p in reports:
        q = HERE/"results"/p.name
        if p.read_text(encoding="utf-8-sig") != q.read_text(encoding="utf-8-sig"):
            differences.append(p.name)
    for p in figures:
        if p.read_bytes() != (HERE/"figures"/p.name).read_bytes():
            differences.append(p.name)
    for stem in ARTICLES.values():
        path = root/(stem+".pdf")
        if not path.is_file():
            continue
        import pymupdf as pdf
        with pdf.open(path) as a, pdf.open(HERE/path.name) as b:
            if len(a) != len(b):
                differences.append(path.name+" page count")
                continue
            for i, page in enumerate(a):
                if page.get_pixmap().digest != b[i].get_pixmap().digest:
                    differences.append(f"{path.name} page {i+1}")
                pages += 1
    if not (reports or figures or pages):
        raise ValueError("No recognized rebuild outputs")
    print("Compared",len(reports),"logs,",len(figures),"SVG files and",pages,"rendered pages.")
    if differences:
        raise ValueError("Inspect differences: "+", ".join(differences))
    print("The compared outputs agree with the reference copy.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--against",type=Path,help="Compare files present in a reproduce.py output directory")
    args = cli.parse_args()
    if sys.flags.optimize or not __debug__:
        cli.error("Assertions must be enabled.")
    entries = list(files())
    print("Verified", len(entries), "file hashes and", check_links(entries), "local Markdown links.")
    controls()
    if args.against:
        compare(args.against.resolve())


if __name__ == "__main__":
    main()
