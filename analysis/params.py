import h5py, numpy as np
def load_params(path):
    f=h5py.File(path,'r')
    kv=f[f['all_params'][()]['kvvec']][()]
    out={}
    for r in kv:
        p=f[r][()]
        k=tuple(int(x) for x in f[p['first']][()].tolist())
        v=f[p['second']][()]
        vals=[]
        for x in v.tolist():
            vals.append(complex(*x) if isinstance(x,tuple) else float(x))
        out[k]=np.array(vals)
    return out
