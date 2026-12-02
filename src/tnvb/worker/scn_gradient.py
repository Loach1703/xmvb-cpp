"""Stationary-network orbital objective and same-point analytic RDM handoff."""
import hashlib
import os
from pathlib import Path

import numpy as np

import pair_core as core
from rdm_full import reduce_full_3pdm
from scn_solve import initial, paths_from_request, scan
from scn_spin import SpinActions, available


def tensor_key(k,h,b):
    return f"k{k}_h{h}_b{b}"


def save(path,C,key,stats):
    path.parent.mkdir(exist_ok=True)
    tmp=path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp,key=key,stats=stats,**{tensor_key(k,h,b):v for k,A in enumerate(C)
                                       for (h,b),v in A.items()})
    os.replace(tmp,path)


def load(path,key,K,rank):
    C,_=initial(K,rank)
    with np.load(path,allow_pickle=False) as z:
        if z["key"].item()!=key:
            raise ValueError("TNVBSCN coefficient checkpoint key mismatch")
        for k,A in enumerate(C):
            for h,b in A:
                v=z[tensor_key(k,h,b)]
                if v.shape!=A[h,b].shape or not np.isfinite(v).all():
                    raise ValueError("invalid TNVBSCN coefficient tensor")
                A[h,b]=v
        E,sw,de,res=z["stats"]
    if not (np.isfinite(E) and 2<=sw<=150 and int(sw)==sw and abs(de)<1e-10 and 0<=res<1e-10):
        raise ValueError("unconverged TNVBSCN coefficient checkpoint")
    return C,(float(E),int(sw),float(de),float(res))


def evaluate_point(request,frame,request_file,operation,directory):
    _,K,ne,_,rank,table,s,h,eri=request
    if not available(K) or ne!=K:
        raise ValueError("TNVBSCN gradients require PySCF and a positive even half-filled active space")
    paths_from_request(table,K)
    R,h,g=core.accept_orthogonal_integrals(s,h,eri,frame)
    # Guess: compatible formal structure coordinates, regardless of orbitals.
    # Retained state: exact original request and tensors, never a guess.
    layout=hashlib.sha256(table.tobytes()+f":{K}:{rank}".encode()).hexdigest()
    seed=Path(os.environ["XMVB_BLOCK2_WARM_CACHE"])/("scn-"+layout+".npz")
    retained=Path(directory)/"theta.npz" if directory else None
    key=hashlib.sha256(Path(request_file).read_bytes()).hexdigest() if retained else None
    resume=operation=="--resume"
    op=SpinActions(R,h,g,observables_only=resume)
    try:
        if resume:
            C,stats=load(retained,key,K,rank)
        else:
            guess=load(seed,layout,K,rank)[0] if seed.is_file() else None
            E,sw,de,res,C=scan(op,K,rank,seed=guess)
            stats=(E,sw,de,res)
        if operation=="--retain":
            save(retained,C,key,stats)
            return (*stats,None)
        if operation not in ("gradient","--resume"):
            raise ValueError("invalid TNVBSCN gradient operation")
        norm,d1,d2,d3=op.state_observables(C)
        co,particle,_=reduce_full_3pdm(d3,g,1.)
        E=stats[0]
        e_rdm=np.einsum("ij,ij",h,d1)+.5*np.einsum("ijkl,iklj",g,d2)
        err=max(abs(norm-1),abs(np.trace(d1)-K),abs(e_rdm-E),
                np.max(abs(np.einsum("ijja->ia",d2)-(K-1)*d1)),
                np.max(abs(particle-(K-2)*d2)))
        reduced=core.orthogonal_reduced_data(d1,d2,co)
        if (not np.isfinite(norm) or not np.isfinite(e_rdm) or not np.isfinite(particle).all()
                or not all(np.isfinite(x).all() for x in reduced) or err>1e-10):
            raise ArithmeticError(f"TNVBSCN stationary RDM check failed: {err}")
        save(seed,C,layout,stats)
        print(f"[TNVBSCN-GRAD] E_active={E:.13f} sweeps={stats[1]} residual={stats[3]:.3e} "
              f"RDM_error={err:.3e} same_point={int(resume)}",flush=True)
        return (*stats,reduced)
    finally:
        op.close()
