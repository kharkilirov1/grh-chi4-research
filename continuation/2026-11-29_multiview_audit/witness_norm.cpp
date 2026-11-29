// Complete finite Gram calculation for the reciprocal, odd squarefree family.
// No integration cutoff; no Euler--Maclaurin approximation.
// All values are floating diagnostics; independent Arb checks accompany them.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
#include <omp.h>

struct CotTable { double base; std::vector<double> diff; };
static int chi4(int n) { return (n&1)?((n&3)==1?1:-1):0; }

// Complete LZ h(p,q), valid for coprime odd p,q.
// Pair m with 2q-m, so S(p(2q-m)/q)=1-S(pm/q).
static inline double h(int p,int q,const std::vector<CotTable>& table) {
    const CotTable& tab=table[q];
    double result=tab.base;
    const int modulus=4*q, step=(2*p)%modulus;
    int residue=p%modulus;
    for (size_t k=0;k<tab.diff.size();++k) {
        result += tab.diff[k]*double((residue>q)&(residue<3*q));
        residue+=step;
        if(residue>=modulus)residue-=modulus;
    }
    return result;
}

int main(int argc,char**argv) {
    const int D=argc>1?atoi(argv[1]):1000;
    const char* output=argc>2?argv[2]:"witness_norms.csv";
    const int threads=argc>3?atoi(argv[3]):8;
    omp_set_num_threads(threads);
    const double start=omp_get_wtime();
    const long double pi=acosl(-1.L);
    std::vector<int> mu(D+1,0), primes;
    std::vector<char> composite(D+1,0);
    mu[1]=1;
    for(int i=2;i<=D;++i) {
        if(!composite[i]){primes.push_back(i);mu[i]=-1;}
        for(int p:primes) {
            if(int64_t(i)*p>D)break;
            composite[i*p]=1;
            if(i%p==0){mu[i*p]=0;break;}
            mu[i*p]=-mu[i];
        }
    }
    std::vector<int> b(D+1,0), ns;
    std::vector<long double> logs(D+1,0);
    for(int n=1;n<=D;++n) {
        b[n]=mu[n]*chi4(n);logs[n]=logl((long double)n);
        if(b[n])ns.push_back(n);
    }
    std::vector<CotTable> table(D+1);
    #pragma omp parallel for schedule(dynamic,8)
    for(int qi=0;qi<(int)ns.size();++qi) {
        const int q=ns[qi];
        long double base=chi4(q)*0.5L;
        table[q].diff.resize((q-1)/2);
        for(int m=1;m<q;m+=2) {
            const long double tangent=tanl(pi*m/(4.L*q));
            const int sign=chi4(m);
            base+=sign*tangent;
            table[q].diff[(m-1)/2]=double(sign*(1.L/tangent-tangent));
        }
        table[q].base=double(base);
    }
    fprintf(stderr,"Prepared %zu squarefree odd denominators, %.3f seconds\n",ns.size(),omp_get_wtime()-start);
    std::vector<long double> r0(D+1), r1(D+1), r2(D+1);
    #pragma omp parallel for schedule(dynamic,1)
    for(int im=0;im<(int)ns.size();++im) {
        const int m=ns[im];
        const long double lm=logs[m];
        const long double diag=pi/(4.L*m);
        long double a0=diag,a1=2*lm*diag,a2=lm*lm*diag;
        for(int in=0;in<im;++in) {
            const int n=ns[in],g=std::gcd(m,n),p=m/g,q=n/g;
            const long double gram=pi*g*(h(p,q,table)+h(q,p,table))/(4.L*m*n);
            const long double term=2.L*b[m]*b[n]*gram;
            a0+=term;a1+=term*(lm+logs[n]);a2+=term*lm*logs[n];
        }
        r0[m]=a0;r1[m]=a1;r2[m]=a2;
    }
    // Exact prime-power support for the first-window identity.
    std::vector<long double> lambda_chi(D+1,0);
    for(int p:primes) {
        const long double lp=logl((long double)p);
        for(int64_t power=p;power<=D;) {
            lambda_chi[power]=lp*chi4((int)power);
            if(power>D/p)break;
            power*=p;
        }
    }
    FILE* out=fopen(output,"w");if(!out)return 2;
    fprintf(out,"D,A,J,Q,Q_core,Q_tail,Q_times_logD,J_minus_1_times_logD,sharp_Q,mean_coeff,ray_opt_Q,linear_opt_Q,linear_a,linear_b\n");
    long double T0=0,T1=0,T2=0,B0=0,B1=0,psi=0,core=0,coef0=0,coef1=0;
    for(int d=1;d<=D;++d) {
        // core at D includes m=1,...,D-1.
        if(d>1) core+=psi*psi/((long double)(d-1)*d);
        psi+=lambda_chi[d];
        T0+=r0[d];T1+=r1[d];T2+=r2[d];
        B0+=(long double)b[d]/d; B1+=(long double)b[d]*logs[d]/d;
        coef0+=b[d];coef1+=b[d]*logs[d];
        if(d<2)continue;
        const long double L=logs[d],A=pi/4*(B0-B1/L),J=T0-T1/L+T2/(L*L);
        const long double Q=1-2*A+J,QC=core/(L*L),sharp=1-pi/2*B0+T0;
        const long double mean=0.5L*(coef0-coef1/L);
        const long double ray=1-A*A/J, ell0=pi*B0/4,ell1=pi*B1/4;
        const long double det=T0*T2-T1*T1/4;
        long double linear=NAN,wa=NAN,wb=NAN;
        if(det>1e-24L) {
            wa=(T2*ell0-T1*ell1/2)/det;
            wb=(T0*ell1-T1*ell0/2)/det;
            linear=1-wa*ell0-wb*ell1;
        }
        fprintf(out,"%d,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg\n",
          d,A,J,Q,QC,Q-QC,Q*L,(J-1)*L,sharp,mean,ray,linear,wa,wb);
    }
    fclose(out);
    fprintf(stderr,"Finished D=%d with %d threads, %.3f seconds\n",D,threads,omp_get_wtime()-start);
    return 0;
}
