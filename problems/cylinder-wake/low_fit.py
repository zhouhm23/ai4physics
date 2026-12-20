"""Local periodic regression of the public PINNs cylinder wake samples."""
import hashlib
from pathlib import Path
import tempfile
from urllib.request import urlopen
import numpy as np
from scipy.io import loadmat
from scipy.optimize import minimize_scalar

URL = 'https://raw.githubusercontent.com/maziarraissi/PINNs/master/main/Data/cylinder_nektar_wake.mat'
SHA = '99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
SCALE = 10**6

def samples():
    p = Path(tempfile.gettempdir())/'low-wake-raissi.mat'
    if not p.exists():
        with urlopen(URL,timeout=45) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest()!=SHA:
            raise ValueError('Unexpected data hash')
        with p.open('xb') as f:
            f.write(data)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA:
        raise ValueError('Unexpected cache file')
    d = loadmat(p)
    grid = np.stack(np.meshgrid(np.linspace(1,8,100),np.linspace(-2,2,50)),axis=-1)
    np.testing.assert_allclose(grid,d['X_star'].reshape(grid.shape),atol=1e-12)
    return d['t'].ravel(), d['U_star'].reshape(-1,200).T

def design(t,f,m):
    tau = 2*np.pi*f*t[:,None]*np.arange(1,m+1)
    return np.column_stack((np.ones_like(t),np.cos(tau),np.sin(tau)))

def fit(t,U,m,frequency=None):
    if frequency is None:
        G = U.reshape(len(t),-1,2)[:,::31,:].reshape(len(t),-1)
        def err(f):
            T = design(t,f,m)
            return np.linalg.norm(G-T@np.linalg.lstsq(T,G,rcond=None)[0])
        frequency = minimize_scalar(err,bounds=(.15,.18),method='bounded',
                                   options={'xatol':1e-14}).x
    T = design(t,frequency,m)
    c = np.linalg.lstsq(T,U,rcond=None)[0]
    residual = np.linalg.norm(T@c-U)/np.linalg.norm(U)
    h = np.concatenate((c[:1],(c[1:1+m]-1j*c[1+m:])/2)).reshape(m+1,50,100,2)
    amp = np.linalg.norm(h,axis=-1)
    weights = 2*np.exp(np.arange(m+1)/4096)
    weights[0] = 1
    print('order %d St %.10f relative_residual %.8f window_sum %.8f'%(
        m,frequency,residual,weights@amp.max(axis=(1,2))))
    return h

def nodes():
    h = fit(*samples(),12,.16947017)
    return np.rint(SCALE*np.stack((h.real,h.imag),axis=-1)).astype('<i8')

if __name__ == '__main__':
    t,U = samples()
    for m in (1,3,6,12,18,24):
        fit(t,U,m)
    print('rounded nodes SHA256',hashlib.sha256(nodes().tobytes()).hexdigest())
