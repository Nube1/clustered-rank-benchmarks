"""Command-line entry point for the versioned, aggregate-only research companion."""
from pathlib import Path
import argparse
import importlib.metadata as meta
import json
import os
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
CODE=ROOT/"reviewer_code"
RESULTS=CODE/"results"
PAPER=ROOT/"paper"
BUILD=ROOT/"build"
TOOLS=["numpy","scipy","pandas","scikit-learn","matplotlib"]
ENV=os.environ.copy()
ENV.setdefault("MPLBACKEND","Agg")
ENV.setdefault("SOURCE_DATE_EPOCH","1798041600")
ENV.setdefault("PYTHONDONTWRITEBYTECODE","1")
ENV.setdefault("OPENBLAS_NUM_THREADS","1")
ENV.setdefault("OMP_NUM_THREADS","1")

def run(*args,cwd=ROOT):
    print("+", " ".join(map(str,args)),flush=True)
    subprocess.run(list(map(str,args)),cwd=cwd,env=ENV,check=True)

def script(name,*args):
    run(sys.executable,CODE/name,*args)

def verify(_):
    script("test_analysis.py")
    script("test_mapped_outputs.py")
    script("test_repository.py")
    script("test_extensions.py")
    script("test_exact_distribution.py")

def doctor(_):
    print("Python:",sys.version.split()[0])
    for pkg in TOOLS:
        print(pkg,meta.version(pkg))
    print("pdflatex:",shutil.which("pdflatex") or "not installed (only needed to compile)")
    print("Git:",shutil.which("git") or "not installed (bundle cloning requires Git)")

def require_results(out,names):
    missing=[name for name in names if not (out/name).is_file()]
    if missing: raise RuntimeError(f"Expected results absent: {missing}")

def simulate(args):
    out=args.output_dir.resolve()
    if out==RESULTS.resolve(): raise ValueError("Write new results outside the committed aggregate directory.")
    out.mkdir(parents=True,exist_ok=True)
    script("analysis.py","--output-dir",out)
    require_results(out,["cohorts.json","lda.json","coverage.json","cv.json","leakage.json"])
    if args.compare:
        script("compare_results.py",out,"--reference",RESULTS)

def mapped(args):
    # The archive is not available to anonymous CI. This command is opt-in and
    # verifies the exact input hash before any analyses.
    from .source_contract import read_archive
    read_archive(args.mapped_csv)
    out=args.output_dir.resolve()
    if out==RESULTS.resolve(): raise ValueError("Write new results outside the committed aggregate directory.")
    out.mkdir(parents=True,exist_ok=True)
    script("mapped_audit.py",args.mapped_csv.resolve(),out/"actual_cohort_audit.json")
    script("mapped_model.py",args.mapped_csv.resolve(),out/"actual_model_audit.json")
    script("decomposition.py",args.mapped_csv.resolve(),out/"fitted_decomposition.json")
    require_results(out,["actual_cohort_audit.json","actual_model_audit.json","fitted_decomposition.json"])
    if args.compare:
        script("compare_results.py",out,"--reference",RESULTS)

def extend(args):
    out=args.output_dir.resolve()
    if out==RESULTS.resolve(): raise ValueError("Write new results outside tracked results.")
    out.mkdir(parents=True,exist_ok=True)
    source=RESULTS/"extensions.json"
    if args.mapped_csv:
        script("extensions.py",args.mapped_csv.resolve(),out/"extensions.json")
        source=out/"extensions.json"
    script("extended_simulations.py",out/"extended_designs.json","--design-only")
    script("extended_simulations.py",out/"extended_coverage.json","--extended",source)
    require_results(out,["extended_designs.json","extended_coverage.json"]+(["extensions.json"] if args.mapped_csv else []))
    if args.compare:
        script("compare_results.py",out,"--reference",RESULTS)

def provenance(args):
    out=args.output.resolve()
    if out==RESULTS/"provenance.json": raise ValueError("Write fresh audit outside tracked results.")
    out.parent.mkdir(parents=True,exist_ok=True)
    script("provenance.py",args.archive.resolve(),out)
    if args.compare:
        from .compare_results import compare
        compare(json.loads(out.read_text()),json.loads((RESULTS/"provenance.json").read_text()))
        print("Provenance audit matches.")

def render(args):
    out=args.output_dir.resolve()
    if out==PAPER.resolve(): raise ValueError("Render to a build folder, not the committed paper directory.")
    out.mkdir(parents=True,exist_ok=True)
    # Copy every committed .tex source; build_smmr.py then overwrites the generated
    # tables and number macros in place, so --check-tables still compares regenerated
    # output against the committed copy.
    for src in sorted(PAPER.glob("*.tex")):
        shutil.copy2(src,out/src.name)
    script("build_smmr.py","--results-dir",args.results_dir.resolve(),"--output-dir",out)
    if args.check_tables:
        generated=sorted(out.glob("*_table.tex"))+[out/"numbers.tex"]
        if not generated: raise RuntimeError("Missing outputs")
        for p in generated:
            if p.read_bytes()!=(PAPER/p.name).read_bytes():
                raise RuntimeError(f"Committed numerical table differs: {p.name}")
        print("All generated numerical tables and number macros match the committed sources.")
    if args.pdf:
        if not shutil.which("pdflatex"): raise RuntimeError("Install a LaTeX distribution and pdflatex.")
        for name in ["maths_methods","Mathematical_Supplement"]:
            for _ in range(3):
                run("pdflatex","-interaction=nonstopmode","-halt-on-error",name+".tex",cwd=out)
            log=(out/(name+".log")).read_text(errors="replace")
            if "undefined references" in log or "Citation" in log and "undefined" in log:
                raise RuntimeError(f"Undefined citations/references in {name}")
            print("Built",out/(name+".pdf"))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(required=True)
    d=sub.add_parser("doctor",help="Show executable/dependency versions");d.set_defaults(func=doctor)
    v=sub.add_parser("verify",help="Run tests and citation/aggregate checks without any private data");v.set_defaults(func=verify)
    s=sub.add_parser("simulate",help="Re-run full public simulations into a build folder");s.add_argument("--output-dir",type=Path,default=BUILD/"simulations")
    s.add_argument("--compare",action="store_true",help="Compare regenerated numbers with stored aggregates");s.set_defaults(func=simulate)
    m=sub.add_parser("mapped",help="Re-run mapped-cohort analyses with authorised original CSV (full settings)")
    m.add_argument("mapped_csv",type=Path);m.add_argument("--output-dir",type=Path,default=BUILD/"mapped")
    m.add_argument("--compare",action="store_true");m.set_defaults(func=mapped)
    e=sub.add_parser("extend",help="Run extended design and coverage experiments; optionally audit the authorised mapped cohort")
    e.add_argument("--mapped-csv",type=Path);e.add_argument("--output-dir",type=Path,default=BUILD/"extended");e.add_argument("--compare",action="store_true");e.set_defaults(func=extend)
    a=sub.add_parser("provenance",help="Audit frozen normalized rows and score joins in the authorised original archive")
    a.add_argument("archive",type=Path);a.add_argument("--output",type=Path,default=BUILD/"provenance.json");a.add_argument("--compare",action="store_true");a.set_defaults(func=provenance)
    r=sub.add_parser("render",help="Regenerate LaTeX tables and vector figures and optionally compile PDFs")
    r.add_argument("--results-dir",type=Path,default=RESULTS);r.add_argument("--output-dir",type=Path,default=BUILD/"paper");r.add_argument("--check-tables",action="store_true");r.add_argument("--pdf",action="store_true");r.set_defaults(func=render)
    args=p.parse_args()
    args.func(args)
if __name__=="__main__": main()
