#include <cmath>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <omp.h>

extern "C" void modular_powers(int64_t modulus,int64_t generator,int64_t count,int64_t* out){
    int64_t v=1;
    for(int64_t i=0;i<count;++i){out[i]=v;v=(v*generator)%modulus;}
}

static inline int chi4(int64_t n){return !(n&1)?0:((n&3)==1?1:-1);}
static inline int chi12(int64_t n){int r=n%12;return (r==1||r==11)?1:((r==5||r==7)?-1:0);}
static inline int twice_s4(int64_t num,int64_t den){
    int64_t r=num%(4*den); if(r==den||r==3*den)return 1;
    return (r>den&&r<3*den)?2:0;
}
static inline int twice_s12(int64_t num,int64_t den){
    static const int s[12]={0,1,1,1,1,0,0,-1,-1,-1,-1,0};
    int64_t q=num/den;return 2*s[q%12]-(num%den==0?chi12(q):0);
}
static inline long double digamma_ld(long double x){
    // Recurrence to >=24 and Bernoulli asymptotic expansion through x^-16.
    // Evaluation is extended precision, not a certified interval.
    long double a=0;
    while(x<24){a-=1/x;x+=1;}
    long double z=1/x,z2=z*z;
    const long double coef[8]={1.L/12,-1.L/120,1.L/252,-1.L/240,
        1.L/132,-691.L/32760,1.L/12,-3617.L/8160};
    long double tail=coef[7];
    for(int i=6;i>=0;--i)tail=coef[i]+z2*tail;
    return a+logl(x)-z/2-z2*tail;
}
extern "C" void chi12_jump_vector(int64_t n,long double* out,int threads){
    const int64_t T=4*n;
    std::vector<long double> psi(T);
    for(int64_t j=1;j<T;++j)if(chi12(j))psi[j]=digamma_ld((long double)j/T);
    #pragma omp parallel for num_threads(threads) schedule(dynamic,8)
    for(int64_t k=1;k<=n;++k){
        long double sum=0;
        for(int64_t m=1;m<4*k;m+=2){
            int w=chi4(m)*twice_s12(n*m,k);
            if(w)sum+=w*digamma_ld((long double)m/(4*k));
        }
        for(int64_t j=1;j<T;++j){
            int c=chi12(j);if(!c)continue;
            int w=c*twice_s4(k*j,n);if(w)sum+=w*psi[j];
        }
        out[k-1]=-sum/(2*T);
    }
}

extern "C" void symmetric_matvec_original_upper(int64_t n,const double* mixed,
        const double* original_diag,const long double* x,long double* y,int nrhs,int threads){
    // mixed is column-major: original A above diagonal, Cholesky L below.
    // Row blocks retain long-double accumulators in L1 while traversing columns.
    const int64_t block=32;
    #pragma omp parallel for num_threads(threads) schedule(static)
    for(int64_t ib=0;ib<n;ib+=block){
        int64_t ie=std::min(n,ib+block);
        long double sums[32][2]={};
        for(int64_t j=0;j<n;++j){
            for(int64_t i=ib;i<ie;++i){
                double v=(i==j)?original_diag[i]:(i<j?mixed[i+n*j]:mixed[j+n*i]);
                for(int r=0;r<nrhs;++r)sums[i-ib][r]+=(long double)v*x[j*nrhs+r];
            }
        }
        for(int64_t i=ib;i<ie;++i)for(int r=0;r<nrhs;++r)y[i*nrhs+r]=sums[i-ib][r];
    }
}
