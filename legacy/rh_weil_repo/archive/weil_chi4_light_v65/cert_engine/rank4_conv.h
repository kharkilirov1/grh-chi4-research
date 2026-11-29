/* Exact integer convolution for finite rational Cauchy transforms.
 * No floating point/FFT error: GMP multiplies packed nonnegative integer
 * coefficients with a stride large enough to exclude inter-digit carries.
 * Signed midpoint coefficients are split into positive and negative parts.
 */
static void packdigit(unsigned char *dst,size_t stride,const mpz_t v){
 size_t cnt=0; if(mpz_sgn(v)<0||mpz_sizeinbase(v,2)>8*stride)exit(2);
 mpz_export(dst,&cnt,-1,1,0,0,v);if(cnt>stride)exit(2);
}
static void unpackdigit(mpz_t v,const unsigned char *src,size_t stride){mpz_import(v,stride,-1,1,0,0,src);}
static void conv_recip(iv_t *minus,iv_t *plus,const iv_t *f,int M,int Z,int power){
 size_t N=Z-M, nk=(size_t)Z+M+1, np=N+nk-1;
 mpz_t mid,rad,t,err,rs,ms,scale,fp,fn,kp,prod,cv,sub;
 mpz_inits(mid,rad,t,err,rs,ms,scale,fp,fn,kp,prod,cv,sub,NULL);mpz_set_ui(scale,1);mpz_mul_2exp(scale,scale,prec);
 size_t mb=1;for(size_t i=0;i<N;i++){
  mpz_add(mid,f[i].lo,f[i].hi);mpz_fdiv_q_2exp(mid,mid,1);
  mpz_sub(rad,f[i].hi,mid);mpz_sub(t,mid,f[i].lo);if(mpz_cmp(t,rad)>0)mpz_set(rad,t);
  mpz_add(rs,rs,rad);mpz_abs(t,mid);mpz_add(ms,ms,t);size_t b=mpz_sizeinbase(t,2);if(b>mb)mb=b;
 }
 /* error in scale^2 units <= sum |mid| + scale*sum radii;
    0<=1/k^power-floor(scale/k^power)/scale<1/scale. */
 mpz_mul(err,rs,scale);mpz_add(err,err,ms);
 size_t stride=(mb+prec+1+8*sizeof(size_t)+8)/8;
 unsigned char *pos=calloc(N,stride),*neg=calloc(N,stride),*ker=calloc(nk,stride),*outp=calloc(np,stride),*outn=calloc(np,stride);
 if(!pos||!neg||!ker||!outp||!outn)exit(2);
 for(size_t i=0;i<N;i++){
  mpz_add(mid,f[i].lo,f[i].hi);mpz_fdiv_q_2exp(mid,mid,1);
  int sg=mpz_sgn(mid);mpz_abs(mid,mid);packdigit((sg<0?neg:pos)+(N-1-i)*stride,stride,mid);
 }
 for(size_t i=1;i<nk;i++){
  unsigned long den=(unsigned long)i;if(power==2)den*=den;
  mpz_fdiv_q_ui(t,scale,den);packdigit(ker+i*stride,stride,t);
 }
 mpz_import(fp,N,-1,stride,-1,0,pos);mpz_import(fn,N,-1,stride,-1,0,neg);mpz_import(kp,nk,-1,stride,-1,0,ker);
 mpz_mul(prod,fp,kp);size_t count=0;mpz_export(outp,&count,-1,1,0,0,prod);if(count>np*stride)exit(2);
 mpz_mul(prod,fn,kp);mpz_export(outn,&count,-1,1,0,0,prod);if(count>np*stride)exit(2);
 for(int m=0;m<=M;m++)for(int side=0;side<2;side++){
  size_t idx=side?Z+m:Z-m;iv_t *v=(side?plus:minus)+m;
  unpackdigit(cv,outp+idx*stride,stride);unpackdigit(sub,outn+idx*stride,stride);mpz_sub(cv,cv,sub);
  mpz_sub(t,cv,err);mpz_fdiv_q_2exp(v->lo,t,prec);mpz_add(t,cv,err);mpz_cdiv_q_2exp(v->hi,t,prec);
 }
 free(pos);free(neg);free(ker);free(outp);free(outn);
 mpz_clears(mid,rad,t,err,rs,ms,scale,fp,fn,kp,prod,cv,sub,NULL);
}
static void packed_hj(iv_t *Hf,iv_t *Jf,const iv_t *f,int M,int Z){
 iv_t *u=alloc_iv(M+1),*v=alloc_iv(M+1);iv_t t;iv_init(&t);
 conv_recip(u,v,f,M,Z,1);
 for(int m=1;m<=M;m++){iv_sub(Hf+m,u+m,v+m);idiv(Hf+m,2UL*m);}
 conv_recip(u,v,f,M,Z,2);iv_set(Hf,u);iv_set_zero(Jf);
 for(int m=1;m<=M;m++){
  unsigned long mm=(unsigned long)m*m;iv_add(Jf+m,u+m,v+m);idiv(Jf+m,4UL*mm);
  iv_set(&t,Hf+m);idiv(&t,2UL*mm);iv_sub(Jf+m,Jf+m,&t);
 }
 iv_clear(&t);free_iv(u,M+1);free_iv(v,M+1);
}
