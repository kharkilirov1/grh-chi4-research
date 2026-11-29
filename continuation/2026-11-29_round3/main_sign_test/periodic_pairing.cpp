#include <cmath>
#include <cstdint>
#include <algorithm>
#include <numeric>
#include <omp.h>

// Complete-integral diagnostics in long double; not interval arithmetic.
static inline long double psi(long double x) {
  long double a=0;
  while(x<32) { a-=1/x; x+=1; }
  long double z=1/x, z2=z*z;
  const long double b[]={1.L/12,-1.L/120,1.L/252,-1.L/240,1.L/132,
     -691.L/32760,1.L/12,-3617.L/8160,43867.L/14364,-174611.L/6600};
  long double t=b[9];
  for(int j=8;j>=0;--j) t=b[j]+z2*t;
  return a+logl(x)-z/2-z2*t;
}

static long double cot_part(int64_t a,int64_t b) {
  const long double pi=acosl(-1.L);
  long double sum=0;
  for(int64_t m=1;m<2*b;m+=2) {
    int64_t r=(a*m)%(4*b);
    int twice=(r==b||r==3*b)?1:((r>b&&r<3*b)?2:0);
    if(twice)sum+=((m%4==1)?1:-1)*twice/(2*tanl(pi*m/(4*b)));
  }
  return sum;
}

extern "C" void direct_cot_pairings(int64_t n,int64_t count,const int64_t* ds,
                  const long double* c,long double* out,int threads) {
  const long double pi=acosl(-1.L);
  #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
  for(int64_t v=0;v<count;++v) {
    int64_t d=ds[v];long double sum=0;
    for(int64_t i=1;i<=n;++i) {
      int64_t g=std::gcd(i*d,n),p=i*d/g,q=n/g;
      long double gram=pi*(cot_part(p,q)+cot_part(q,p))/(4*(long double)(n*d/g));
      sum+=c[i-1]*gram;
    }
    out[v]=sum;
  }
}

extern "C" void primitive_grid(int64_t n,int64_t last,const long double* c,
                                long double* out,int threads) {
  // out[l] = integral_0^(1/l) sum_i c_i G_(i/n)(x) dx.
  #pragma omp parallel for num_threads(threads) schedule(static)
  for(int64_t l=1;l<=last;++l) {
    long double sum=0,cor=0;
    for(int64_t i=1;i<=n;++i) {
      int64_t q=(i*l)/n, first=(q&1)?q+2:q+1;
      int sign=(first%4==1)?1:-1;
      int s=(q%4==1||q%4==2)?1:0;
      long double a=(long double)i/n, t=(long double)(i*l)/n;
      long double v=a*(s/t+sign*(psi((long double)first/4+.5L)-psi((long double)first/4))/4);
      long double y=c[i-1]*v-cor, u=sum+y;
      cor=(u-sum)-y;sum=u;
    }
    out[l]=sum;
  }
}

extern "C" void periodic_coefficients(int64_t n,int order,const long double* c,
                       const long double* bernoulli_periods,long double* out,int threads) {
  int64_t L=4*n;
  #pragma omp parallel for num_threads(threads) schedule(static)
  for(int64_t r=0;r<L;++r) {
    long double sums[32]={};
    for(int64_t i=1;i<=n;++i) {
      int64_t v=(i*r)%L;
      long double coef=c[i-1];
      for(int j=1;j<=order;++j) {
        coef/=i;
        sums[j-1]+=coef*bernoulli_periods[(j-1)*L+v];
      }
    }
    for(int j=0;j<order;++j)out[j*L+r]=sums[j];
  }
}
