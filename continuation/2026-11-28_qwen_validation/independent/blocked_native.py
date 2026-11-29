"""Bounded-tile Cholesky/solve using native LP64 BLAS with explicit lda.

Only the lower triangle is modified. No inverse and no whole trailing-matrix
copy are formed. All calls except panel/RHS updates have dimensions <= block.
"""
import ctypes as ct
import numpy as np
from threadpoolctl import threadpool_info

COL_MAJOR=102
NO_TRANS=111
TRANS=112
LOWER=122
NON_UNIT=131
LEFT=141
RIGHT=142

class NativeBLAS:
    def __init__(self):
        paths=[r['filepath'] for r in threadpool_info() if '/scipy.libs/' in r['filepath']]
        if len(paths)!=1:raise RuntimeError(('Expected one Linux SciPy LP64 OpenBLAS',paths))
        self.path=paths[0]
        self.lib=ct.CDLL(self.path)
        self.potrf=self.lib.scipy_dpotrf_
        self.potrf.argtypes=[ct.c_char_p,ct.POINTER(ct.c_int),ct.c_void_p,
                            ct.POINTER(ct.c_int),ct.POINTER(ct.c_int),ct.c_size_t]
        self.potrf.restype=None
        self.trsm=self.lib.scipy_cblas_dtrsm
        self.trsm.argtypes=[ct.c_int]*7+[ct.c_double,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int]
        self.trsm.restype=None
        self.syrk=self.lib.scipy_cblas_dsyrk
        self.syrk.argtypes=[ct.c_int]*5+[ct.c_double,ct.c_void_p,ct.c_int,ct.c_double,ct.c_void_p,ct.c_int]
        self.syrk.restype=None
        self.gemm=self.lib.scipy_cblas_dgemm
        self.gemm.argtypes=[ct.c_int]*6+[ct.c_double,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,
                                       ct.c_double,ct.c_void_p,ct.c_int]
        self.gemm.restype=None

    @staticmethod
    def check(A):
        assert A.dtype==np.float64 and A.flags.f_contiguous and A.ndim==2

    def cholesky(self,A,block=512,progress=None):
        self.check(A)
        n=A.shape[0];assert A.shape[1]==n and 0<block<=2048
        start=A.ctypes.data
        def at(i,j):return start+8*(i+n*j)
        lda=ct.c_int(n)
        for k in range(0,n,block):
            b=min(block,n-k);m=n-k-b
            nb=ct.c_int(b);info=ct.c_int(0)
            self.potrf(b'L',ct.byref(nb),at(k,k),ct.byref(lda),ct.byref(info),ct.c_size_t(1))
            if info.value:raise RuntimeError(('native diagonal POTRF failed',k,info.value))
            if m:
                self.trsm(COL_MAJOR,RIGHT,LOWER,TRANS,NON_UNIT,m,b,1.0,at(k,k),n,at(k+b,k),n)
                for j in range(k+b,n,block):
                    bj=min(block,n-j)
                    self.syrk(COL_MAJOR,LOWER,NO_TRANS,bj,b,-1.0,at(j,k),n,1.0,at(j,j),n)
                    for i in range(j+bj,n,block):
                        bi=min(block,n-i)
                        self.gemm(COL_MAJOR,NO_TRANS,TRANS,bi,bj,b,-1.0,at(i,k),n,at(j,k),n,
                                  1.0,at(i,j),n)
            if progress and ((k//block)%4==0 or k+b==n):progress(k+b,n)
        assert A.ctypes.data==start
        return A

    def solve(self,L,rhs,block=512):
        self.check(L)
        n=L.shape[0]
        B=np.array(rhs,dtype=np.float64,order='F',copy=True)
        assert B.ndim==2 and B.shape[0]==n
        nrhs=B.shape[1];lp=L.ctypes.data;bp=B.ctypes.data
        def a(i,j):return lp+8*(i+n*j)
        def b(i,j=0):return bp+8*(i+n*j)
        for k in range(0,n,block):
            size=min(block,n-k);m=n-k-size
            self.trsm(COL_MAJOR,LEFT,LOWER,NO_TRANS,NON_UNIT,size,nrhs,1.0,a(k,k),n,b(k),n)
            if m:
                self.gemm(COL_MAJOR,NO_TRANS,NO_TRANS,m,nrhs,size,-1.0,a(k+size,k),n,b(k),n,
                          1.0,b(k+size),n)
        for k in reversed(range(0,n,block)):
            size=min(block,n-k);m=n-k-size
            if m:
                self.gemm(COL_MAJOR,TRANS,NO_TRANS,size,nrhs,m,-1.0,a(k+size,k),n,b(k+size),n,
                          1.0,b(k),n)
            self.trsm(COL_MAJOR,LEFT,LOWER,TRANS,NON_UNIT,size,nrhs,1.0,a(k,k),n,b(k),n)
        return B
