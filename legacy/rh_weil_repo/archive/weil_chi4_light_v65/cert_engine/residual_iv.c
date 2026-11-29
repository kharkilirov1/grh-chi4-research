/* Residual Schur verifier. All matrix arithmetic is outward fixed-point GMP.
   X is a dyadic point witness. Input format documented in residual_schur.py.
   The analytic tail is supplied as U U^T + rho I for the full finite support.
   No zero ordinates or floating-point acceptance criterion. */
#define main original_iv_main
#include "iv.c"
#undef main
#include <limits.h>
static unsigned long prec;
static iv_scratch_t sc;
static iv_t pi2, sqrt2pi, shift;
static iv_t *S,*D;
static int sec;
static iv_t *alloc_iv(size_t n){iv_t *a=calloc(n?n:1,sizeof(*a)); if(!a){fprintf(stderr,"oom\n");exit(2);}for(size_t i=0;i<n;i++)iv_init(a+i);return a;}
static void free_iv(iv_t *a,size_t n){for(size_t i=0;i<n;i++)iv_clear(a+i);free(a);}
static void rd(FILE *fp,iv_t *a,size_t n){for(size_t i=0;i<n;i++)if(gmp_fscanf(fp,"%Zd %Zd",a[i].lo,a[i].hi)!=2||mpz_cmp(a[i].lo,a[i].hi)>0){fprintf(stderr,"invalid input\n");exit(2);}}
static void out(const char *s,iv_t *a){gmp_printf("%s %Zd %Zd\n",s,a->lo,a->hi);}
static void acc0(void){mpz_set_ui(sc.acc_lo,0);mpz_set_ui(sc.acc_hi,0);}
static void accend(iv_t *a){mpz_fdiv_q_2exp(a->lo,sc.acc_lo,prec);mpz_cdiv_q_2exp(a->hi,sc.acc_hi,prec);}
static void accpoint(const iv_t *a,const iv_t *x){ /* exact point product accumulation */
 if(mpz_sgn(x->lo)>=0){mpz_addmul(sc.acc_lo,a->lo,x->lo);mpz_addmul(sc.acc_hi,a->hi,x->lo);}else{mpz_addmul(sc.acc_lo,a->hi,x->lo);mpz_addmul(sc.acc_hi,a->lo,x->lo);}}
static void imul(iv_t *v,const iv_t *a,long k){if(k>=0){mpz_mul_si(v->lo,a->lo,k);mpz_mul_si(v->hi,a->hi,k);}else{mpz_mul_si(sc.t1,a->hi,k);mpz_mul_si(sc.t2,a->lo,k);mpz_set(v->lo,sc.t1);mpz_set(v->hi,sc.t2);}}
static void idiv(iv_t *v,unsigned long k){mpz_fdiv_q_ui(v->lo,v->lo,k);mpz_cdiv_q_ui(v->hi,v->hi,k);}
static void qentry(iv_t *v,int m,int n,iv_t *a,iv_t *b){
 if(m>n){int t=m;m=n;n=t;}
 if(m==n){iv_set(v,D+m);if(m){iv_mul(a,S+m,&pi2,prec,&sc);idiv(a,2UL*m);if(sec==0)iv_sub(v,v,a);else iv_add(v,v,a);}iv_sub(v,v,&shift);return;}
 if(m==0){iv_mul(v,S+n,&sqrt2pi,prec,&sc);idiv(v,n);if(!(n&1))iv_neg(v,v,&sc);return;}
 if(sec==0){imul(a,S+m,n);imul(b,S+n,m);}else{imul(a,S+m,m);imul(b,S+n,n);}
 iv_sub(a,a,b);iv_mul(v,a,&pi2,prec,&sc);idiv(v,(unsigned long)n*n-(unsigned long)m*m);if(!((n-m)&1))iv_neg(v,v,&sc);
}
#ifdef RESIDUAL_EMBEDDED
static int residual_original_main(int argc,char **argv){
#else
int main(int argc,char **argv){
#endif
 if(argc!=2)return 2;
 FILE *fp=fopen(argv[1],"r");if(!fp)return 2;
 int N,K,Z,R; if(fscanf(fp,"%d %d %d %d %lu %d",&N,&K,&Z,&R,&prec,&sec)!=6||N<1||K<0||Z<N+K||R<1||prec<64||sec<0||sec>2)return 2;
 int M=N+K,F=Z-N,first=sec==2?0:1,d=N-first+1,md=d+K;
 iv_scratch_init(&sc);iv_init(&pi2);iv_init(&sqrt2pi);iv_init(&shift);
 iv_t mu, inv, rho,tmp,t1,t2,one,rem,efrob,xnorm,mini,pivot;iv_init(&mu);iv_init(&inv);iv_init(&rho);iv_init(&tmp);iv_init(&t1);iv_init(&t2);iv_init(&one);iv_init(&rem);iv_init(&efrob);iv_init(&xnorm);iv_init(&mini);iv_init(&pivot);iv_set_one(&one,prec);
 rd(fp,&pi2,1);rd(fp,&sqrt2pi,1);rd(fp,&shift,1);rd(fp,&mu,1);rd(fp,&rho,1);iv_sub(&tmp,&mu,&shift);if(iv_div_pos_b(&inv,&one,&tmp,prec,&sc))return 2;
 S=alloc_iv(Z+1);D=alloc_iv(M+1);rd(fp,S,Z+1);rd(fp,D,M+1);
 iv_t *X=alloc_iv((size_t)K*d),*U=alloc_iv((size_t)md*R);rd(fp,X,(size_t)K*d);rd(fp,U,(size_t)md*R);fclose(fp);
 for(size_t i=0;i<(size_t)K*d;i++)if(mpz_cmp(X[i].lo,X[i].hi))return 2;
 acc0();for(size_t i=0;i<(size_t)K*d;i++)iv_fsq_unscaled(sc.acc_lo,sc.acc_hi,X+i,&sc);accend(&xnorm);iv_add(&xnorm,&xnorm,&one);iv_mul(&rem,&rho,&xnorm,prec,&sc); /* rho ||W||^2 <= rho(1+||X||_F^2) */
 iv_t *E=alloc_iv((size_t)d*F),*B=alloc_iv((size_t)d*K),*row=alloc_iv(K),*V=alloc_iv((size_t)d*R);
 for(int i=0;i<d;i++)for(int k=0;k<K;k++)qentry(B+(size_t)i*K+k,first+i,N+1+k,&t1,&t2);
 mpz_t *xl1=malloc((size_t)d*sizeof(mpz_t));mpz_t qr,qq;mpz_init(qr);mpz_init(qq);
 for(int i=0;i<d;i++){mpz_init(xl1[i]);for(int k=0;k<K;k++){mpz_abs(qq,X[(size_t)k*d+i].lo);mpz_add(xl1[i],xl1[i],qq);}}
 for(int n=N+1;n<=Z;n++){
  mpz_set_ui(qr,0);for(int k=0;k<K;k++){qentry(row+k,N+1+k,n,&t1,&t2);mpz_sub(qq,row[k].hi,row[k].lo);if(mpz_cmp(qq,qr)>0)mpz_set(qr,qq);}
  for(int i=0;i<d;i++){qentry(&tmp,first+i,n,&t1,&t2);acc0();for(int k=0;k<K;k++)mpz_addmul(sc.acc_lo,row[k].lo,X[(size_t)k*d+i].lo);mpz_mul(qq,qr,xl1[i]);mpz_add(sc.acc_hi,sc.acc_lo,qq);mpz_sub(sc.acc_lo,sc.acc_lo,qq);accend(&t1);iv_sub(E+(size_t)i*F+n-N-1,&tmp,&t1);}
 }
 for(int i=0;i<d;i++){mpz_clear(xl1[i]);}
 free(xl1);mpz_clear(qr);mpz_clear(qq);
 for(int i=0;i<d;i++)for(int r=0;r<R;r++){acc0();for(int k=0;k<K;k++)accpoint(U+(size_t)(d+k)*R+r,X+(size_t)k*d+i);accend(&tmp);iv_sub(V+(size_t)i*R+r,U+(size_t)i*R+r,&tmp);}
 acc0();for(size_t i=0;i<(size_t)d*F;i++)iv_fsq_unscaled(sc.acc_lo,sc.acc_hi,E+i,&sc);for(size_t i=0;i<(size_t)d*R;i++)iv_fsq_unscaled(sc.acc_lo,sc.acc_hi,V+i,&sc);accend(&tmp);iv_mul(&t1,&rem,&one,prec,&sc);imul(&t2,&t1,d);iv_add(&tmp,&tmp,&t2);iv_sqrt(&efrob,&tmp,prec,&sc);out("residual_frob_bound",&efrob);out("tail_remainder_diag",&rem);fflush(stdout);
 /* Exact dyadic dot products of interval lower endpoints, with a
    uniform-per-row radius error bound.  This reduces expensive interval
    products without any floating-point acceptance step. */
 mpz_t *rad=malloc((size_t)d*sizeof(mpz_t)),*l1=malloc((size_t)d*sizeof(mpz_t));
 mpz_t delta,gramerr;mpz_init(delta);mpz_init(gramerr);
 for(int i=0;i<d;i++){
  mpz_init(rad[i]);mpz_init(l1[i]);
  for(int k=0;k<F+R;k++){
   iv_t *q=k<F?E+(size_t)i*F+k:V+(size_t)i*R+k-F;
   mpz_sub(delta,q->hi,q->lo);if(mpz_cmp(delta,rad[i])>0)mpz_set(rad[i],delta);
   mpz_abs(delta,q->lo);mpz_add(l1[i],l1[i],delta);
  }
 }
 iv_t *A=alloc_iv((size_t)d*d);
 for(int i=0;i<d;i++){
  for(int j=0;j<=i;j++){
   iv_t *v=A+(size_t)i*d+j;qentry(v,first+i,first+j,&t1,&t2);
   /* W^T Q W = A0 - B X - X^T E_near */
   acc0();for(int k=0;k<K;k++){accpoint(B+(size_t)i*K+k,X+(size_t)k*d+j);accpoint(E+(size_t)j*F+k,X+(size_t)k*d+i);}accend(&tmp);iv_sub(v,v,&tmp);
   acc0();
   for(int k=0;k<F;k++)mpz_addmul(sc.acc_lo,E[(size_t)i*F+k].lo,E[(size_t)j*F+k].lo);
   for(int k=0;k<R;k++)mpz_addmul(sc.acc_lo,V[(size_t)i*R+k].lo,V[(size_t)j*R+k].lo);
   mpz_mul(gramerr,rad[i],rad[j]);mpz_mul_ui(gramerr,gramerr,(unsigned long)(F+R));
   mpz_addmul(gramerr,rad[i],l1[j]);mpz_addmul(gramerr,rad[j],l1[i]);
   mpz_add(sc.acc_hi,sc.acc_lo,gramerr);mpz_sub(sc.acc_lo,sc.acc_lo,gramerr);accend(&tmp);if(i==j)iv_add(&tmp,&tmp,&rem);iv_mul(&t1,&inv,&tmp,prec,&sc);iv_sub(v,v,&t1);if(i!=j)iv_set(A+(size_t)j*d+i,v);
  }
  if(i%100==0)fprintf(stderr,"assembly %d/%d\n",i,d);
 }
 for(int i=0;i<d;i++){mpz_clear(rad[i]);mpz_clear(l1[i]);}free(rad);free(l1);mpz_clear(delta);mpz_clear(gramerr);
 free_iv(E,(size_t)d*F);free_iv(B,(size_t)d*K);free_iv(V,(size_t)d*R);free_iv(U,(size_t)md*R);free_iv(X,(size_t)K*d);free_iv(row,K);
 /* Reverse Cholesky, in-place lower triangle in reversed coordinates. */
 iv_t *L=alloc_iv((size_t)d*(d+1)/2);
 #define LC(i,j) L[(size_t)(i)*((i)+1)/2+(j)]
 for(int i=0;i<d;i++){
  for(int j=0;j<i;j++){acc0();for(int k=0;k<j;k++)iv_fma_unscaled(sc.acc_lo,sc.acc_hi,&LC(i,k),&LC(j,k),&sc);accend(&tmp);iv_sub(&t1,A+(size_t)(d-1-i)*d+d-1-j,&tmp);if(iv_div_pos_b(&LC(i,j),&t1,&LC(j,j),prec,&sc))return 2;}
  acc0();for(int k=0;k<i;k++)iv_fsq_unscaled(sc.acc_lo,sc.acc_hi,&LC(i,k),&sc);accend(&tmp);iv_sub(&pivot,A+(size_t)(d-1-i)*d+d-1-i,&tmp);
  if(i==0||mpz_cmp(pivot.lo,mini.lo)<0)iv_set(&mini,&pivot);
  if(mpz_sgn(pivot.lo)<=0){printf("STATUS FAIL\nrow %d\n",i);out("pivot",&pivot);out("min_pivot",&mini);return 1;}
  if(getenv("WEIL_PIVOTS")){printf("PIVOT %d ",N-i);gmp_printf("%Zd %Zd\n",pivot.lo,pivot.hi);}
  if(iv_sqrt(&LC(i,i),&pivot,prec,&sc))return 2;
  if(i%100==0)fprintf(stderr,"cholesky %d/%d\n",i,d);
 }
 printf("STATUS PASS\n");out("min_pivot",&mini);return 0;
}
