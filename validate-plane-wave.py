"""Independent reciprocal-space diagonalization against transfer matrices.
Requires Python 3 + numpy and Node. No external measurement data."""
import json
import subprocess
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
script = """
const M=require('./model'), cases=[['default',{...M.defaults}],['weak',{...M.defaults,V:.3}],['strong',{...M.defaults,V:12,f:.55}],['free',{...M.defaults,V:0}]];
console.log(JSON.stringify(cases.map(([name,p])=>{const edges=M.edgeRoots(p);return {name,p,q:[0,.41,1.37,2.63,Math.PI].map(q=>({q,energies:edges.map((v,b)=>M.energy(p,b,q,edges))}))}})));
"""
cases = json.loads(subprocess.check_output(["node", "-e", script], cwd=HERE, text=True))
B = 0.0380998212
def eigenvalues(p, q, cutoff):
    """Centering the potential in the cell changes phase only, not eigenvalues."""
    j = np.arange(-cutoff, cutoff + 1)
    Gdiff = j[:, None] - j[None, :]
    H = p["V"] * p["f"] * np.sinc(p["f"] * Gdiff)
    H[np.diag_indices_from(H)] += B / (p["mu"] * p["a"]**2) * (q + 2*np.pi*j)**2
    return np.linalg.eigvalsh(H)[:p["n"]]
output = []
for case in cases:
    p = case["p"]
    row = {"case":case["name"],"max_abs_error_cutoff_30_eV":0.,"max_abs_error_cutoff_100_eV":0.}
    for state in case["q"]:
        exact = np.asarray(state["energies"])
        for c in (30,100):
            err = float(np.max(np.abs(eigenvalues(p,state["q"],c)-exact)))
            key = f"max_abs_error_cutoff_{c}_eV"
            row[key] = max(row[key],err)
    assert row["max_abs_error_cutoff_100_eV"] < 0.001, row
    if case["name"]!="free":
        assert row["max_abs_error_cutoff_100_eV"] < row["max_abs_error_cutoff_30_eV"],row
    output.append(row)
print(json.dumps({"numpy":np.__version__,"states_compared":sum(len(c["q"])*c["p"]["n"] for c in cases),"comparison":output},indent=2))
