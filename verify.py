"""Run exact certificates and numerical cross-checks."""
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use normal Python with assertions enabled.")
root = Path(__file__).resolve().parent
results = {}
for name in ("quick_check", "mean_check", "spin_check", "certify", "certify_fierz", "global_check", "pairs", "sturm_audit", "extended", "direct", "singlet"):
    out = subprocess.check_output([sys.executable, "-I", str(root/"submission"/(name+".py"))],
                                  text=True)
    print("==", name, "==")
    for line in out.splitlines():
        if line.startswith("spectrum "):
            results[name] = line
        else:
            print(line)
if results["certify"] != results["certify_fierz"]:
    raise ValueError("Factor or multiplicity mismatch")
print("Monic factors of 3S as (descending coefficients, multiplicity)")
print(results["certify"])
print("PASS: full factor lists agree. All local, pair, projection and resource checks passed.")
