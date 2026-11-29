/* Outward fixed-point structured reverse LDL^T. Input header and S,D as in
 * residual_iv. raw mode verifies Q on [first,N] or [first,N+K].
 * comparison mode verifies Q_[first,M]- (Bfar Bfar^T+U U^T+rho I)/(mu-tau).
 * This is a sufficient comparison for full infinite Q-tau I, conditional
 * on independently verified tail and far Gram bounds. X is not required.
 * No float arithmetic in the acceptance step. */
#define RESIDUAL_EMBEDDED
#include "residual_iv.c"
#undef main
#include <sys/resource.h>
#include <time.h>
#include "rank4_conv.h"
#include "rank4_far.h"
static iv_t *G,*H,*diag;
static int npair, first_idx, forward_order, dim, tight_rows, rowwise;
static unsigned long node(int i){return (unsigned long)(first_idx+(forward_order?dim-1-i:i));}
#define GR(i,r) G[(size_t)(i)*npair+(r)]
#define HR(i,r) H[(size_t)(i)*npair+(r)]
static void genentry(iv_t *v,int i,int j,iv_t *t){
 if(i==j){iv_set(v,diag+i);return;}
 if(i>j){int k=i;i=j;j=k;}
 acc0();
 for(int r=0;r<npair;r++){
   iv_fma_unscaled(sc.acc_lo,sc.acc_hi,&GR(i,r),&HR(j,r),&sc);
   iv_neg(t,&HR(i,r),&sc);
   iv_fma_unscaled(sc.acc_lo,sc.acc_hi,t,&GR(j,r),&sc);
 }
 accend(v); unsigned long a=node(i),b=node(j);
 if(b>a){idiv(v,b*b-a*a);iv_neg(v,v,&sc);}else idiv(v,a*a-b*b);
}
static void basegen(int m,iv_t *g,iv_t *h,iv_t *tmp){
 if(sec==0){iv_mul(g,S+m,&pi2,prec,&sc);iv_set_one(h,prec);imul(h,h,m);}
 else {imul(tmp,S+m,m);iv_mul(g,tmp,&pi2,prec,&sc);iv_set_one(h,prec);if(m==0){iv_set_zero(g); /* h=-1/sqrt(2) = -(sqrt(2)/pi)/(2/pi) */
 if(iv_div_pos_b(h,&sqrt2pi,&pi2,prec,&sc))exit(2);
 iv_neg(h,h,&sc);}}
 if(m&1){iv_neg(g,g,&sc);iv_neg(h,h,&sc);}
}
/* Replace interval generators by exact dyadic midpoints. Correct the
 * diagonal by an exact row-sum Loewner bound for the offdiagonal errors.
 * sign=-1 gives a lower comparison, sign=+1 gives an upper comparison.
 * Each step bounds the exact Schur complement of the previous comparison.
 * This avoids dependency blowup, rather than ignoring interval radii. */
/* Row-specific bounds: rho_i <= 2 for every subset of nonnegative
 * integer nodes. For each wedge, local numerator error is bounded by
 * |g_i| e_h+|h_i| e_g+r_gi M_h+r_hi M_g+r_gi e_h+r_hi e_g.
 * All terms are exact integers in units 2^(-2*prec).
 * Log sum of maximum row shifts per elimination, not sum over rows. */
static void loewner_rowwise(int d,int sign,mpz_t total,mpz_t maxcorr){
 mpz_t *row=malloc((size_t)d*sizeof(mpz_t));if(!row)exit(2);
 for(int i=0;i<d;i++)mpz_init(row[i]);
 mpz_t ag,ah,eg,eh,mg,mh,rg,rh,t,mid,ar,cor,step;
 mpz_inits(ag,ah,eg,eh,mg,mh,rg,rh,t,mid,ar,cor,step,NULL);
 for(int r=0;r<npair;r++){
  mpz_set_ui(ag,0);mpz_set_ui(ah,0);mpz_set_ui(eg,0);mpz_set_ui(eh,0);
  for(int i=0;i<d;i++){
   iv_t *arr[]={&GR(i,r),&HR(i,r)};mpz_ptr am[]={ag,ah},em[]={eg,eh};
   for(int j=0;j<2;j++){
    iv_t *z=arr[j];mpz_add(mid,z->lo,z->hi);mpz_fdiv_q_2exp(mid,mid,1);
    mpz_sub(ar,z->hi,mid);mpz_sub(t,mid,z->lo);if(mpz_cmp(t,ar)>0)mpz_set(ar,t);
    mpz_abs(t,mid);if(mpz_cmp(t,am[j])>0)mpz_set(am[j],t);if(mpz_cmp(ar,em[j])>0)mpz_set(em[j],ar);
   }
  }
  for(int i=0;i<d;i++){
   iv_t *arr[]={&GR(i,r),&HR(i,r)};mpz_ptr am[]={mg,mh},em[]={rg,rh};
   for(int j=0;j<2;j++){
    iv_t *z=arr[j];mpz_add(mid,z->lo,z->hi);mpz_fdiv_q_2exp(mid,mid,1);
    mpz_sub(em[j],z->hi,mid);mpz_sub(t,mid,z->lo);if(mpz_cmp(t,em[j])>0)mpz_set(em[j],t);
    mpz_abs(am[j],mid);mpz_set(z->lo,mid);mpz_set(z->hi,mid);
   }
   mpz_addmul(row[i],mg,eh);mpz_addmul(row[i],mh,eg);mpz_addmul(row[i],rg,ah);mpz_addmul(row[i],rh,ag);
   mpz_addmul(row[i],rg,eh);mpz_addmul(row[i],rh,eg);
  }
 }
 for(int i=0;i<d;i++){
  mpz_mul_ui(row[i],row[i],d>1?2:0);mpz_cdiv_q_2exp(cor,row[i],prec);
  if(sign<0){mpz_sub(diag[i].lo,diag[i].lo,cor);mpz_set(diag[i].hi,diag[i].lo);}
  else{mpz_add(diag[i].hi,diag[i].hi,cor);mpz_set(diag[i].lo,diag[i].hi);}
  if(mpz_cmp(cor,step)>0)mpz_set(step,cor);
  mpz_clear(row[i]);
 }
 mpz_add(total,total,step);if(mpz_cmp(step,maxcorr)>0)mpz_set(maxcorr,step);
 free(row);mpz_clears(ag,ah,eg,eh,mg,mh,rg,rh,t,mid,ar,cor,step,NULL);
}
static void loewner_round(int d,int sign,mpz_t total,mpz_t maxcorr){
 if(rowwise){loewner_rowwise(d,sign,total,maxcorr);return;}
 mpz_t ag,ah,eg,eh,a,e,tmp,acc,corr,mid;mpz_inits(ag,ah,eg,eh,a,e,tmp,acc,corr,mid,NULL);
 for(int r=0;r<npair;r++){
  mpz_set_ui(ag,0);mpz_set_ui(ah,0);mpz_set_ui(eg,0);mpz_set_ui(eh,0);
  for(int i=0;i<d;i++){
   iv_t *arr[]={&GR(i,r),&HR(i,r)};mpz_ptr am[]={ag,ah},em[]={eg,eh};
   for(int j=0;j<2;j++){
    iv_t *z=arr[j];mpz_add(mid,z->lo,z->hi);mpz_fdiv_q_2exp(mid,mid,1);
    mpz_sub(e,z->hi,mid);mpz_sub(tmp,mid,z->lo);if(mpz_cmp(tmp,e)>0)mpz_set(e,tmp);
    mpz_abs(a,mid);if(mpz_cmp(a,am[j])>0)mpz_set(am[j],a);if(mpz_cmp(e,em[j])>0)mpz_set(em[j],e);
    mpz_set(z->lo,mid);mpz_set(z->hi,mid);
   }
  }
  mpz_addmul(acc,ag,eh);mpz_addmul(acc,ah,eg);mpz_addmul(acc,eg,eh);
 }
 /* |d_i-d_j|>=1. Sum at most d-1 offdiagonal entries. */
 mpz_mul_ui(acc,acc,2UL*(tight_rows?(d>1?2:0):(d?d-1:0)));mpz_cdiv_q_2exp(corr,acc,prec);
 for(int i=0;i<d;i++){
  if(sign<0){mpz_sub(diag[i].lo,diag[i].lo,corr);mpz_set(diag[i].hi,diag[i].lo);}
  else {mpz_add(diag[i].hi,diag[i].hi,corr);mpz_set(diag[i].lo,diag[i].hi);}
 }
 mpz_add(total,total,corr);if(mpz_cmp(corr,maxcorr)>0)mpz_set(maxcorr,corr);
 mpz_clears(ag,ah,eg,eh,a,e,tmp,acc,corr,mid,NULL);
}
static void printusage(void){struct rusage u;getrusage(RUSAGE_SELF,&u);printf("rss_kib %ld\n",u.ru_maxrss);}
int main(int argc,char **argv){
 if(argc<3)return 2;
 int exact=!strcmp(argv[2],"rank4"),compare=!strcmp(argv[2],"comparison"),dense=argc>3&&!strcmp(argv[3],"dense"),extended=!strcmp(argv[2],"extended");
 int sign=argc>3&&!strcmp(argv[3],"lower")?-1:argc>3&&!strcmp(argv[3],"upper")?1:0;
 mpz_t totalcorr,maxcorr;mpz_inits(totalcorr,maxcorr,NULL);
 if(!exact&&!compare&&!extended&&strcmp(argv[2],"raw"))return 2;
 FILE *fp=fopen(argv[1],"r");if(!fp)return 2;int N,K,Z,R;
 if(fscanf(fp,"%d %d %d %d %lu %d",&N,&K,&Z,&R,&prec,&sec)!=6||N<1||K<0||Z<N+K||R<0||prec<64||sec<0||sec>2)return 2;
 int M=N+K;first_idx=sec==2?0:1;int d=(exact||compare||extended?M:N)-first_idx+1;
 iv_scratch_init(&sc);iv_init(&pi2);iv_init(&sqrt2pi);iv_init(&shift);
 iv_t mu,rho,inv,one,tmp,t1,t2,t3,t4,piv,minp,maxw,err,neg,zero,xx,yy;
 iv_t *vars[]={&mu,&rho,&inv,&one,&tmp,&t1,&t2,&t3,&t4,&piv,&minp,&maxw,&err,&neg,&zero,&xx,&yy};for(size_t i=0;i<sizeof(vars)/sizeof(vars[0]);i++)iv_init(vars[i]);iv_set_one(&one,prec);
 rd(fp,&pi2,1);rd(fp,&sqrt2pi,1);rd(fp,&shift,1);rd(fp,&mu,1);rd(fp,&rho,1);iv_sub(&tmp,&mu,&shift);if(iv_div_pos_b(&inv,&one,&tmp,prec,&sc))return 2;
 S=alloc_iv(Z+1);D=alloc_iv(M+1);rd(fp,S,Z+1);rd(fp,D,M+1);
 npair=exact?2:compare?2+R:1;G=alloc_iv((size_t)d*npair);H=alloc_iv((size_t)d*npair);diag=alloc_iv(d);
 for(int i=0;i<d;i++){int m=i+first_idx;basegen(m,&GR(i,0),&HR(i,0),&tmp);qentry(diag+i,m,m,&t1,&t2);}
 if(exact){
   /* input: row-wise intervals for the FAR (n>Z) A,F,Gdiag.
      Stable, absolutely convergent regularized sums for M<n<=Z. */
   iv_t *at=alloc_iv(Z-M),*bt=alloc_iv(Z-M);
   for(int n=M+1;n<=Z;n++){
     basegen(n,at+n-M-1,bt+n-M-1,&tmp);
     if(sec!=0){iv_set(&tmp,at+n-M-1);iv_set(at+n-M-1,bt+n-M-1);iv_neg(bt+n-M-1,&tmp,&sc);}
   }
   iv_t A,F,J,am,bm,aa,bb,ab,den,u,v,w,da,df,dj;
   iv_t *vv[]={&A,&F,&J,&am,&bm,&aa,&bb,&ab,&den,&u,&v,&w,&da,&df,&dj};
   for(size_t i=0;i<sizeof(vv)/sizeof(vv[0]);i++)iv_init(vv[i]);
   /* precompute tail a^2, b^2/n^2, a*b/n^2; no divergent sums. */
   iv_t *at2=alloc_iv(Z-M),*bt2=alloc_iv(Z-M),*abt=alloc_iv(Z-M);
   for(int n=M+1;n<=Z;n++){
     int j=n-M-1;unsigned long nn=(unsigned long)n*n;
     iv_mul(at2+j,at+j,at+j,prec,&sc);iv_mul(bt2+j,bt+j,bt+j,prec,&sc);idiv(bt2+j,nn);
     iv_mul(abt+j,at+j,bt+j,prec,&sc);idiv(abt+j,nn);
   }
   iv_t *mom=NULL,us,vs;iv_init(&us);iv_init(&vs);
   if(R){mom=alloc_iv(4*(size_t)R);rd(fp,&us,1);rd(fp,&vs,1);rd(fp,mom,4*(size_t)R);}
   int fast=getenv("WEIL_FAST_CONV")!=NULL;
   iv_t *HU=NULL,*HV=NULL,*HW=NULL,*JU=NULL,*JV=NULL,*JW=NULL;
   if(fast){
     HU=alloc_iv(M+1);HV=alloc_iv(M+1);HW=alloc_iv(M+1);JU=alloc_iv(M+1);JV=alloc_iv(M+1);JW=alloc_iv(M+1);
     packed_hj(HU,JU,at2,M,Z);packed_hj(HV,JV,abt,M,Z);packed_hj(HW,JW,bt2,M,Z);
     fprintf(stderr,"packed exact finite Cauchy transforms ready M=%d Z=%d\n",M,Z);
   }
   for(int i=0;i<d;i++){
     unsigned long m=i+first_idx,mm=m*m;
     if(!R){rd(fp,&A,1);rd(fp,&F,1);rd(fp,&J,1);}
     if(sec==0){iv_set(&am,&GR(i,0));iv_set(&bm,&HR(i,0));}
     else {iv_set(&am,&HR(i,0));iv_neg(&bm,&GR(i,0),&sc);}
     if(R)moment_row(&A,&F,&J,&am,&bm,m,Z,R,mom,&us,&vs);
     if(m==0){iv_set_zero(&A);iv_set_zero(&F);}
     if(fast){
       if(m){
         iv_mul(&u,&bm,HU+m,prec,&sc);iv_mul(&v,&am,HV+m,prec,&sc);imul(&v,&v,mm);iv_sub(&u,&u,&v);iv_add(&A,&A,&u);
         iv_mul(&u,&bm,HV+m,prec,&sc);iv_mul(&v,&am,HW+m,prec,&sc);iv_sub(&u,&u,&v);imul(&u,&u,mm);iv_add(&F,&F,&u);
         iv_mul(&u,&bm,&bm,prec,&sc);iv_mul(&u,&u,JU+m,prec,&sc);iv_add(&J,&J,&u);
         imul(&u,JV+m,mm);iv_add(&u,&u,HV+m);iv_mul(&v,&am,&bm,prec,&sc);iv_mul(&u,&u,&v,prec,&sc);imul(&u,&u,2);iv_sub(&J,&J,&u);
       }
       imul(&u,JW+m,mm);iv_add(&u,&u,HW+m);iv_mul(&v,&am,&am,prec,&sc);iv_mul(&u,&u,&v,prec,&sc);iv_add(&J,&J,&u);
     } else for(int n=M+1;n<=Z;n++){
       int j=n-M-1;unsigned long dd=(unsigned long)n*n-mm;
       /* A=(b_m a_n^2-a_m m² a_n b_n/n²)/(n²-m²) */
       iv_mul(&u,&bm,at2+j,prec,&sc);iv_mul(&v,&am,abt+j,prec,&sc);imul(&v,&v,mm);iv_sub(&u,&u,&v);idiv(&u,dd);iv_add(&A,&A,&u);
       /* F=m²(-a_m b_n²/n²+b_m a_n b_n/n²)/(n²-m²) */
       iv_mul(&u,&bm,abt+j,prec,&sc);iv_mul(&v,&am,bt2+j,prec,&sc);iv_sub(&u,&u,&v);imul(&u,&u,mm);idiv(&u,dd);iv_add(&F,&F,&u);
       qentry(&u,m,n,&t1,&t2);iv_mul(&v,&u,&u,prec,&sc);iv_add(&J,&J,&v);
     }
     iv_set(&GR(i,0),&am);iv_set(&GR(i,1),&bm);
     iv_mul(&u,&F,&inv,prec,&sc);iv_sub(&HR(i,0),&bm,&u);
     iv_mul(&HR(i,1),&A,&inv,prec,&sc);
     iv_mul(&u,&J,&inv,prec,&sc);iv_sub(diag+i,diag+i,&u);
     if(i%100==0)fprintf(stderr,"rank4 generators %d/%d\n",i,d);
   }
   if(R)free_iv(mom,4*(size_t)R);
   iv_clear(&us);iv_clear(&vs);
   if(fast){free_iv(HU,M+1);free_iv(HV,M+1);free_iv(HW,M+1);free_iv(JU,M+1);free_iv(JV,M+1);free_iv(JW,M+1);}
   free_iv(at,Z-M);free_iv(bt,Z-M);free_iv(at2,Z-M);free_iv(bt2,Z-M);free_iv(abt,Z-M);
   for(size_t i=0;i<sizeof(vv)/sizeof(vv[0]);i++)iv_clear(vv[i]);
 }
 if(compare){
   /* H_1=h-B h_tail/gap, pair 2=(h,B g_tail/gap). */
   iv_t *gt=alloc_iv(Z-M),*ht=alloc_iv(Z-M);
   for(int n=M+1;n<=Z;n++)basegen(n,gt+n-M-1,ht+n-M-1,&tmp);
   iv_t *U=alloc_iv((size_t)d*R); /* skip X exactly; do not allocate it */
   for(size_t k=0;k<(size_t)K*(N-first_idx+1);k++)rd(fp,&tmp,1);
   rd(fp,U,(size_t)d*R);
   iv_t *brow=alloc_iv(Z-M);
   for(int i=0;i<d;i++){
     int m=i+first_idx;
     iv_set(&GR(i,1),&HR(i,0));
     for(int n=M+1;n<=Z;n++)qentry(brow+n-M-1,m,n,&t1,&t2);
     acc0();for(int n=0;n<Z-M;n++)iv_fma_unscaled(sc.acc_lo,sc.acc_hi,brow+n,ht+n,&sc);accend(&tmp);iv_mul(&t1,&tmp,&inv,prec,&sc);iv_sub(&HR(i,0),&HR(i,0),&t1);
     acc0();for(int n=0;n<Z-M;n++)iv_fma_unscaled(sc.acc_lo,sc.acc_hi,brow+n,gt+n,&sc);accend(&tmp);iv_mul(&HR(i,1),&tmp,&inv,prec,&sc);
     acc0();for(int n=0;n<Z-M;n++)iv_fsq_unscaled(sc.acc_lo,sc.acc_hi,brow+n,&sc);for(int r=0;r<R;r++)iv_fsq_unscaled(sc.acc_lo,sc.acc_hi,U+(size_t)i*R+r,&sc);accend(&tmp);iv_add(&tmp,&tmp,&rho);iv_mul(&t1,&tmp,&inv,prec,&sc);iv_sub(diag+i,diag+i,&t1);
     for(int r=0;r<R;r++){iv_set(&HR(i,r+2),U+(size_t)i*R+r);iv_mul(&tmp,U+(size_t)i*R+r,&inv,prec,&sc);imul(&GR(i,r+2),&tmp,-(long)m*m);}
     if(i%100==0)fprintf(stderr,"generators %d/%d\n",i,d);
   }
   free_iv(gt,Z-M);free_iv(ht,Z-M);free_iv(brow,Z-M);free_iv(U,(size_t)d*R);
 }
 fclose(fp);dim=d;forward_order=getenv("WEIL_FORWARD")!=NULL;tight_rows=getenv("WEIL_TIGHT_ROWS")!=NULL;rowwise=getenv("WEIL_ROWWISE")!=NULL;
 if(forward_order)for(int i=0;i<d/2;i++){int j=d-1-i;mpz_swap(diag[i].lo,diag[j].lo);mpz_swap(diag[i].hi,diag[j].hi);for(int r=0;r<npair;r++){mpz_swap(GR(i,r).lo,GR(j,r).lo);mpz_swap(GR(i,r).hi,GR(j,r).hi);mpz_swap(HR(i,r).lo,HR(j,r).lo);mpz_swap(HR(i,r).hi,HR(j,r).hi);}}
 fprintf(stderr,"initialized d=%d pairs=%d forward=%d tight_rows=%d\n",d,npair,forward_order,tight_rows);
 if(getenv("WEIL_DUMP_MATRIX")){if(d>256)return 2;for(int i=0;i<d;i++)for(int j=0;j<=i;j++){genentry(&tmp,i,j,&t1);gmp_printf("ENTRY %lu %lu %Zd %Zd\n",node(i),node(j),tmp.lo,tmp.hi);}return 0;}
 mpz_t diagwidth;mpz_init(diagwidth);
 for(int i=0;i<d;i++){mpz_sub(tmp.hi,diag[i].hi,diag[i].lo);if(mpz_cmp(tmp.hi,diagwidth)>0)mpz_set(diagwidth,tmp.hi);}
 gmp_printf("initial_diagonal_width_num %Zd\n",diagwidth);mpz_clear(diagwidth);
 if(sign)loewner_round(d,sign,totalcorr,maxcorr);
 gmp_printf("initial_rounding_diag_num %Zd\n",totalcorr);fflush(stdout);
 if(getenv("WEIL_INIT_ONLY")){printf("STATUS PREPARED_ONLY\n");printusage();return 0;}
 iv_t *A=NULL;if(dense){A=alloc_iv((size_t)d*d);for(int i=0;i<d;i++)for(int j=0;j<=i;j++){if(compare||exact)genentry(A+(size_t)i*d+j,i,j,&tmp);else qentry(A+(size_t)i*d+j,node(i),node(j),&t1,&t2);if(i!=j)iv_set(A+(size_t)j*d+i,A+(size_t)i*d+j);}}
 iv_t *col=alloc_iv(d),*l=alloc_iv(d);
 for(int p=d-1;p>=0;p--){
   if(dense)iv_set(&piv,A+(size_t)p*d+p);else iv_set(&piv,diag+p);
   if(p==d-1||mpz_cmp(piv.lo,minp.lo)<0)mpz_set(minp.lo,piv.lo);
   if(p==d-1||mpz_cmp(piv.hi,minp.hi)<0)mpz_set(minp.hi,piv.hi);
   if(mpz_sgn(piv.lo)<=0){printf("STATUS %s\nrow %d\n",sign?"COMPARISON_NONPOSITIVE":mpz_sgn(piv.hi)<0?"FAIL_NEGATIVE":"INCONCLUSIVE_INTERVAL",d-1-p);printf("failed_mode %lu\n",node(p));out("pivot",&piv);out("min_pivot",&minp);gmp_printf("total_rounding_diag_num %Zd\nmax_rounding_diag_num %Zd\n",totalcorr,maxcorr);printusage();return 1;}
   if(argc>4&&!strcmp(argv[4],"pivots")) {printf("PIVOT %lu ",node(p));gmp_printf("%Zd %Zd\n",piv.lo,piv.hi);}
   for(int i=0;i<p;i++){
     if(dense)iv_set(col+i,A+(size_t)i*d+p);else genentry(col+i,i,p,&tmp);
     if(iv_div_pos_b(l+i,col+i,&piv,prec,&sc))return 2;
   }
   if(dense){for(int i=0;i<p;i++)for(int j=0;j<=i;j++){iv_mul(&tmp,col+i,l+j,prec,&sc);iv_sub(A+(size_t)i*d+j,A+(size_t)i*d+j,&tmp);if(i!=j)iv_set(A+(size_t)j*d+i,A+(size_t)i*d+j);}}
   else for(int i=0;i<p;i++){
     /* q^2 / pivot, use square to avoid spurious negative lower bound. */
     acc0();iv_fsq_unscaled(sc.acc_lo,sc.acc_hi,col+i,&sc);accend(&tmp);if(iv_div_pos_b(&t1,&tmp,&piv,prec,&sc))return 2;iv_sub(diag+i,diag+i,&t1);
     for(int r=0;r<npair;r++){iv_mul(&tmp,l+i,&GR(p,r),prec,&sc);iv_sub(&GR(i,r),&GR(i,r),&tmp);iv_mul(&tmp,l+i,&HR(p,r),prec,&sc);iv_sub(&HR(i,r),&HR(i,r),&tmp);}
   }
   if(sign&&p)loewner_round(p,sign,totalcorr,maxcorr);
   if((d-1-p)%100==0){mpz_sub(maxw.hi,piv.hi,piv.lo);fprintf(stderr,"ldl %d/%d pivot_width_bits=%zu\n",d-p,d,mpz_sizeinbase(maxw.hi,2));gmp_fprintf(stderr,"progress_min_pivot %Zd %Zd\n",minp.lo,minp.hi);gmp_fprintf(stderr,"progress_rounding_diag_num %Zd\n",totalcorr);fflush(stderr);}
 }
 printf("STATUS PASS\n");out("min_pivot",&minp);gmp_printf("total_rounding_diag_num %Zd\nmax_rounding_diag_num %Zd\n",totalcorr,maxcorr);printusage();return 0;
}
