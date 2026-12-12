import sys, os, numpy as np, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dimer_ti import analyze, report
from params import load_params
# repo root = folder holding WignerMolecule.jl and WignerMoleculeData (default: relative to this file)
D = (sys.argv[1] if len(sys.argv) > 1 and os.path.isdir(sys.argv[1]) else
     os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')) + '/'
P = load_params(D + 'WignerMolecule.jl/dimer-jobs/all_params.jld2')
KB = 8.617333262e-2
jobs = {'fm-anneal': (D + 'WignerMolecule.jl/dimer-jobs/fm-anneal.results.json', (45, 5, 20, 9)),
        'vbs': (D + 'WignerMolecule.jl/dimer-jobs/vbs.results.json', (45, 10, 20, 7)),
        'stripe-anneal': (D + 'WignerMolecule.jl/dimer-jobs/stripe-anneal.results.json', (45, 5, 20, 6)),
        'afm-fe-zigzag': (D + 'WignerMolecule.jl/dimer-jobs/afm-fe-zigzag.results.json', (45, 11, 20, 10)),
        'afm-fe-nem': (D + 'WignerMoleculeData/dimer-jobs/afm-fe-nem.results.json', (45, 11, 20, 10))}
out = {}
names = [a for a in sys.argv[1:] if a in jobs] or list(jobs)
for name in names:
    path, key = jobs[name]
    TK = np.linalg.norm(P[key]) / KB
    R = analyze(path); R['TK'] = TK
    report(name, R, TK); out[name] = R
pickle.dump({k: {kk: vv for kk, vv in v.items() if kk not in ('M', 'D')} for k, v in out.items()},
            open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ti_all.pkl'), 'wb'))
