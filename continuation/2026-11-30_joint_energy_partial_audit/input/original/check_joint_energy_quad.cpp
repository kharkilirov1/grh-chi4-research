#include <algorithm>
#include <quadmath.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct Event { uint32_t k, n; };
static int chi(unsigned n) { return n%2 ? (n%4==1 ? 1 : -1) : 0; }

int main(int argc,char **argv) {
  for(int arg=1;arg<argc;++arg) {
    const unsigned D=std::strtoul(argv[arg],nullptr,10), E=2*D;
    const __float128 T=logq(D), L=logq(E);
    const __float128 lo=((__float128)1)/E, mid=((__float128)1)/D;
    const __float128 c=sqrtq(logq(L))/(L*L), hi=sqrtq(logq(T))/(T*T);
    std::vector<int> mu(E+1,1), prime(E+1,1);
    prime[0]=prime[1]=0;
    for(unsigned p=2;p<=E;++p) if(prime[p]) {
      for(unsigned n=p;n<=E;n+=p) { mu[n]=-mu[n]; if(n>p)prime[n]=0; }
      if((uint64_t)p*p<=E)for(unsigned n=p*p;n<=E;n+=p*p)mu[n]=0;
    }
    std::vector<__float128> wu(E+1,0),wv(E+1,0);
    std::vector<Event> events;
    events.reserve((size_t)(hi*E*E/8));
    for(unsigned n=1;n<=E;n+=2)if(mu[n]) {
      const int a=mu[n]*chi(n);
      if(n<=D)wu[n]=-2.L*a*logq((__float128)D/n)/n;
      wv[n]=-2.L*a*logq((__float128)E/n)/n;
      const unsigned maxk=(unsigned)floorq(hi*n);
      for(unsigned k=1;k<=maxk;k+=2)events.push_back({k,n});
    }
    std::sort(events.begin(),events.end(),[](const Event &a,const Event &b){
      return (uint64_t)a.k*b.n<(uint64_t)b.k*a.n;
    });
    __float128 u=0,v=0,prev=lo,Y0=0,Y1=0,N=0,M=0,O=0,Di=0,Cr=0,OldDelta=0;
    const auto add=[&](__float128 a,__float128 b) {
      if(!(b>a))return;
      __float128 cuts[5]={a,b,mid,c,hi};
      std::sort(cuts,cuts+5);
      for(int z=0;z<4;++z){
        const __float128 x=std::max(a,cuts[z]),y=std::min(b,cuts[z+1]);
        if(!(y>x))continue;
        const __float128 wt=(1/x-1/y)/4, center=(x+y)/2, delta=v-u;
        if(center>=mid&&center<=hi)Y0+=u*u*wt;
        if(center>=lo&&center<=c){Y1+=v*v*wt;Di+=delta*delta*wt;}
        if(center>=lo&&center<mid)N+=v*v*wt;
        if(center>=mid&&center<=c){M+=(2*u*delta+delta*delta)*wt;Cr+=2*u*delta*wt;OldDelta+=delta*delta*wt;}
        if(center>=c&&center<=hi)O+=u*u*wt;
      }
    };
    for(size_t i=0;i<events.size();) {
      const auto ev=events[i];
      const __float128 t=(__float128)ev.k/ev.n;
      add(prev,t);
      size_t j=i;
      while(j<events.size()&&(uint64_t)ev.k*events[j].n==(uint64_t)events[j].k*ev.n){
        const auto e=events[j];
        const int sg=chi(e.k);
        u+=sg*wu[e.n];v+=sg*wv[e.n];++j;
      }
      prev=t;i=j;
    }
    add(prev,hi);
    __float128 W=0,N2=0;
    for(unsigned j=E;j>D;--j){
      const int a=mu[j]*chi(j);
      W+=(__float128)a/j*logq((__float128)E/j);
      N2+=W*W;
    }
    std::printf("D=%u events=%zu T=%.16Lf I_D=%.16Le I_2D=%.16Le N=%.16Le M=%.16Le O=%.16Le MminusO=%.16Le Dinc=%.16Le cross=%.16Le old_delta=%.16Le balance_error=%.3Le N_independent_error=%.3Le\n",D,events.size(),(long double)T,(long double)(Y0/(T*T)),(long double)(Y1/(L*L)),(long double)N,(long double)M,(long double)O,(long double)(M-O),(long double)Di,(long double)Cr,(long double)OldDelta,(long double)(Y1-Y0-N-M+O),(long double)(N-N2));
    std::fflush(stdout);
  }
}
