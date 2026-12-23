"""Compare regenerated aggregate JSON files with the committed values."""
import argparse,json,math
from pathlib import Path

def compare(a,b,path=""):
    if isinstance(a,bool) or isinstance(b,bool):
        if a is not b: raise AssertionError(f"Boolean mismatch at {path}")
    elif isinstance(a,(int,float)) and isinstance(b,(int,float)):
        # Permutation counts and integer sample sizes must match exactly.
        if isinstance(a,int) and isinstance(b,int):
            if a!=b: raise AssertionError(f"Integer mismatch at {path}: {a} != {b}")
        elif not math.isclose(a,b,rel_tol=1e-7,abs_tol=1e-9):
            raise AssertionError(f"Numeric mismatch at {path}: {a} != {b}")
    elif isinstance(a,dict) and isinstance(b,dict):
        if set(a)!=set(b):raise AssertionError(f"Key mismatch at {path}")
        for k in a:compare(a[k],b[k],path+"/"+k)
    elif isinstance(a,list) and isinstance(b,list):
        if len(a)!=len(b): raise AssertionError(f"Length mismatch at {path}")
        for i,(x,y) in enumerate(zip(a,b)):compare(x,y,f"{path}/{i}")
    elif a!=b:raise AssertionError(f"Value mismatch at {path}")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("new",type=Path);p.add_argument("--reference",type=Path,required=True)
    args=p.parse_args()
    files=sorted(args.new.glob("*.json"))
    if not files:raise ValueError("No JSON outputs")
    for f in files:
        original=args.reference/f.name
        if not original.exists():raise ValueError(f"No reference result for {f.name}")
        compare(json.loads(f.read_text()),json.loads(original.read_text()),f.name)
        print(f"{f.name}: matches")
if __name__=="__main__":main()
