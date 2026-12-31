"""Efficient information for the first parameter (generalised Schur complement), used by run_routes.py."""
import numpy as np

def eff(J,W,keep=None):
    """Efficient information for column 0 of J with precision matrix W (generalised Schur complement, Eq. 25/28)."""
    I=J.T@W@J
    s=np.sqrt(np.maximum(np.diag(I),1e-300)); s[s<1e-140]=1.0
    I=I/np.outer(s,s)
    if I.shape[0]==1: return I[0,0]*s[0]**2
    e=I[0,0]-I[0,1:]@np.linalg.pinv(I[1:,1:],rcond=1e-13,hermitian=True)@I[1:,0]
    return max(e,0)*s[0]**2 if e>1e-11 else 0.0
