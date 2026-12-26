# Compares the HDF5 output of two QPAD runs (needs h5py and numpy):
#   python3 compare.py cpu_run gpu_run
# For every output quantity it prints step:difference. Fields: largest difference
# relative to the largest value. Raw: sums over the particles, because their order is
# different (set psample to 1, or different particles are written).
import h5py,sys,glob,os,numpy as np
a,b=sys.argv[1:3]; worst={}
def load(p):
    f=h5py.File(p,'r'); return {k:np.array(f[k]) for k in f if isinstance(f[k],h5py.Dataset)}
fa=sorted(p[len(a)+1:] for p in glob.glob(a+'/**/*.h5',recursive=True))
fb=set(p[len(b)+1:] for p in glob.glob(b+'/**/*.h5',recursive=True))
print('files',len(fa),len(fb),'missing',len(set(fa)^fb))
for p in fa:
    if p not in fb or 'RST' in p: continue
    A,B=load(a+'/'+p),load(b+'/'+p)
    key=os.path.dirname(p); step=int(p[-11:-3])
    if 'Raw' in p:
        n=[len(next(iter(x.values()))) for x in (A,B)]
        r=0 if n[0]==n[1] else 9.99
        if n[0]==n[1]:
            for k in A:   # order-independent moments
                if A[k].size<2: continue
                for q in (1,2):
                    s=np.sum(np.abs(A[k])**q); r=max(r,abs(np.sum(np.abs(B[k])**q)-s)/(s+1e-300))
    else:
        r=0
        for k in A:
            if A[k].ndim<2: continue
            m=np.abs(A[k]).max(); e=np.abs(A[k]-B[k]).max()
            r=max(r,e/m if m>1e-12 else e)
    worst.setdefault(key,{})[step]=r
for k in sorted(worst): print('%-42s'%k,' '.join('%d:%.1e'%(s,v) for s,v in sorted(worst[k].items())))
