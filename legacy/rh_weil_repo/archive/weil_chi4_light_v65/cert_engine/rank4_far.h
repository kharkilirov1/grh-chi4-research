/* Far-tail moment evaluation. Input: rigorous normalized moments from
 * rank4_moments.py. All row arithmetic and the geometric Taylor remainder
 * are outward-rounded in GMP. The moments are not assumed exact points. */
static void absupper(iv_t *v,const iv_t *x){
 mpz_abs(sc.t1,x->lo);mpz_abs(sc.t2,x->hi);mpz_set(v->hi,mpz_cmp(sc.t1,sc.t2)>0?sc.t1:sc.t2);mpz_set(v->lo,v->hi);
}
static void add_sym(iv_t *v,const iv_t *bound){if(mpz_sgn(bound->hi)<0)exit(2);mpz_sub(v->lo,v->lo,bound->hi);mpz_add(v->hi,v->hi,bound->hi);}
static void moment_row(iv_t *A,iv_t *F,iv_t *J,const iv_t *a,const iv_t *b,unsigned long m,unsigned long Z,int K,const iv_t *mom,const iv_t *us,const iv_t *vs){
 iv_t r,rpow,one,den,t,u,v,w,aa,bb,ab,ga,gb,fac,ar,fr,gr,poly[6];
 iv_t *vv[]={&r,&rpow,&one,&den,&t,&u,&v,&w,&aa,&bb,&ab,&ga,&gb,&fac,&ar,&fr,&gr};
 for(size_t i=0;i<sizeof(vv)/sizeof(vv[0]);i++)iv_init(vv[i]);
 for(int i=0;i<6;i++)iv_init(poly+i);
 unsigned long mm=m*m,zz=Z*Z;iv_set_one(&one,prec);iv_set_one(&rpow,prec);iv_set_one(&r,prec);imul(&r,&r,mm);idiv(&r,zz);iv_sub(&den,&one,&r);
 if(mpz_sgn(den.lo)<=0)exit(2);
 for(int l=K-1;l>=0;l--){
  for(int j=0;j<6;j++){iv_mul(poly+j,poly+j,&r,prec,&sc);int idx=j<3?j:j==3?3:j==4?1:2;
   if(j<3)iv_set(&t,mom+4*l+idx);else imul(&t,mom+4*l+idx,l+1);
   iv_add(poly+j,poly+j,&t);
  }
  iv_mul(&rpow,&rpow,&r,prec,&sc);
 }
 iv_mul(&aa,a,a,prec,&sc);iv_mul(&bb,b,b,prec,&sc);iv_mul(&ab,a,b,prec,&sc);
 if(m){
  iv_mul(&t,b,poly,prec,&sc);iv_mul(&u,a,poly+1,prec,&sc);imul(&u,&u,mm);idiv(&u,Z);iv_sub(A,&t,&u);idiv(A,zz);
  iv_mul(&t,b,poly+1,prec,&sc);idiv(&t,Z);iv_mul(&u,a,poly+2,prec,&sc);iv_sub(F,&t,&u);imul(F,F,mm);idiv(F,zz);
 }else{iv_set_zero(A);iv_set_zero(F);}
 iv_mul(&t,&bb,poly+3,prec,&sc);idiv(&t,zz);iv_mul(&u,&ab,poly+4,prec,&sc);imul(&u,&u,2);idiv(&u,Z);iv_sub(&t,&t,&u);iv_mul(&u,&aa,poly+5,prec,&sc);iv_add(J,&t,&u);idiv(J,zz);
 if(m){
  if(iv_div_pos_b(&fac,&rpow,&den,prec,&sc))exit(2);
  idiv(&fac,Z);idiv(&fac,2UL*K+1);
  absupper(&ga,a);absupper(&gb,b);
  iv_mul(&t,us,us,prec,&sc);iv_mul(&ar,&t,&gb,prec,&sc);iv_mul(&t,us,vs,prec,&sc);iv_mul(&u,&t,&ga,prec,&sc);imul(&u,&u,mm);idiv(&u,Z);iv_add(&ar,&ar,&u);iv_mul(&ar,&ar,&fac,prec,&sc);
  iv_mul(&u,&t,&gb,prec,&sc);idiv(&u,Z);iv_mul(&t,vs,vs,prec,&sc);iv_mul(&t,&t,&ga,prec,&sc);iv_add(&fr,&t,&u);imul(&fr,&fr,mm);iv_mul(&fr,&fr,&fac,prec,&sc);
  iv_mul(&u,&gb,us,prec,&sc);idiv(&u,Z);iv_mul(&t,&ga,vs,prec,&sc);iv_add(&u,&u,&t);iv_mul(&gr,&u,&u,prec,&sc);
  imul(&t,&one,K+1);imul(&u,&r,K);iv_sub(&t,&t,&u);if(iv_div_pos_b(&u,&t,&den,prec,&sc))exit(2);iv_mul(&t,&fac,&u,prec,&sc);iv_mul(&gr,&gr,&t,prec,&sc);
  add_sym(A,&ar);add_sym(F,&fr);add_sym(J,&gr);
 }
 for(int i=0;i<6;i++)iv_clear(poly+i);
 for(size_t i=0;i<sizeof(vv)/sizeof(vv[0]);i++)iv_clear(vv[i]);
}
