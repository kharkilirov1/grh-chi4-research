#include <algorithm>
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
    const long double T=logl(D), L=logl(E);
    const long double lo=1.L/E, mid=1.L/D;
    const long double c=sqrtl(logl(L))/(L*L), hi=sqrtl(logl(T))/(T*T);
    std::vector<int> mu(E+1,1), prime(E+1,1);
    prime[0]=prime[1]=0;
    for(unsigned p=2;p<=E;++p) if(prime[p]) {
      for(unsigned n=p;n<=E;n+=p) { mu[n]=-mu[n]; if(n>p)prime[n]=0; }
      if((uint64_t)p*p<=E)for(unsigned n=p*p;n<=E;n+=p*p)mu[n]=0;
    }
    std::vector<long double> wu(E+1,0),wv(E+1,0);
    std::vector<Event> events;
    events.reserve((size_t)(hi*E*E/8));
    for(unsigned n=1;n<=E;n+=2)if(mu[n]) {
      const int a=mu[n]*chi(n);
      if(n<=D)wu[n]=-2.L*a*logl((long double)D/n)/n;
      wv[n]=-2.L*a*logl((long double)E/n)/n;
      const unsigned maxk=(unsigned)floorl(hi*n);
      for(unsigned k=1;k<=maxk;k+=2)events.push_back({k,n});
    }
    std::sort(events.begin(),events.end(),[](const Event &a,const Event &b){
      return (uint64_t)a.k*b.n<(uint64_t)b.k*a.n;
    });
    long double u=0,v=0,prev=lo,Y0=0,Y1=0,N=0,M=0,O=0,Di=0,Cr=0,OldDelta=0;
    const auto add=[&](long double a,long double b) {
      if(!(b>a))return;
      long double cuts[5]={a,b,mid,c,hi};
      std::sort(cuts,cuts+5);
      for(int z=0;z<4;++z){
        const long double x=std::max(a,cuts[z]),y=std::min(b,cuts[z+1]);
        if(!(y>x))continue;
        const long double wt=(1/x-1/y)/4, center=(x+y)/2, delta=v-u;
        if(center>=mid&&center<=hi)Y0+=u*u*wt;
        if(center>=lo&&center<=c){Y1+=v*v*wt;Di+=delta*delta*wt;}
        if(center>=lo&&center<mid)N+=v*v*wt;
        if(center>=mid&&center<=c){M+=(2*u*delta+delta*delta)*wt;Cr+=2*u*delta*wt;OldDelta+=delta*delta*wt;}
        if(center>=c&&center<=hi)O+=u*u*wt;
      }
    };
    for(size_t i=0;i<events.size();) {
      const auto ev=events[i];
      const long double t=(long double)ev.k/ev.n;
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
    long double W=0,N2=0;
    for(unsigned j=E;j>D;--j){
      const int a=mu[j]*chi(j);
      W+=(long double)a/j*logl((long double)E/j);
      N2+=W*W;
    }
    std::printf("D=%u events=%zu T=%.16Lf I_D=%.16Le I_2D=%.16Le N=%.16Le M=%.16Le O=%.16Le MminusO=%.16Le Dinc=%.16Le cross=%.16Le old_delta=%.16Le balance_error=%.3Le N_independent_error=%.3Le\n",D,events.size(),T,Y0/(T*T),Y1/(L*L),N,M,O,M-O,Di,Cr,OldDelta,Y1-Y0-N-M+O,N-N2);
    std::fflush(stdout);
  }
}
