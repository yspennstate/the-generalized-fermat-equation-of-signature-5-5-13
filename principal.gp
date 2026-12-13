\\ Run with gp -fq principal.gp. Only a final success line counts.
default(parisizemax,2000000000);
default(nbthreads,1);
default(realprecision,80);
P=x^26+22*x^13-4;
B=1000000;
M=66000000;
scl=10^8;
bins=4096;
logfloor(z)=floor(2*scl*sum(j=0,11,z^(2*j+1)/(2*j+1)));
ltab=vector(bins+1,i,logfloor((i-1)/(2*bins+i-1)));
{logbox(q)=
  my(k=logint(q,2),i=(q*bins)\(2^k)-bins+1);
  [k*ltab[bins+1]+ltab[i],k*(ltab[bins+1]+2)+ltab[i+1]+2]
}
{checkgenerator(nf,bn,pr,q)=
  my(a=bnfisprincipal(bn,pr,3)[2]);
  if(type(a)!="t_COL" || #a!=26 || !vecprod(apply(u->type(u)=="t_INT",a)),
    error("nonintegral candidate ",pr));
  if(abs(nfeltnorm(nf,a))!=q || nfeltval(nf,a,pr)!=1,error("bad generator ",pr));
}
{runcheck()=
  my(nf=nfinit(P),bn=bnfinit(P,1),ct=0,deg=vector(26),d,q);
  if(nf.disc!=2^24*5^13*13^26 || nf.sign!=[2,12] || nf.zk!=bn.zk,error("field"));
  forprime(p=2,B,
    if(p>1000 && kronecker(5,p)!=1,next);
    d=idealprimedec(nf,p,if(p>1000,1,0));
    for(i=1,#d,
      q=p^d[i].f;
      if(q>B,next);
      checkgenerator(nf,bn,d[i],q);
      deg[d[i].f]++;ct++
    );
    if(p%100000<10,print(p," ",ct," elapsed CPU ms ",gettime()))
  );
  print("verified ",ct," ",deg)
}
runcheck()
