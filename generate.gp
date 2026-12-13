\\ Optional search only. In a scratch directory run gp -fq generate.gp > primes.txt
\\ Verify the resulting file separately with principal.gp and weights.gp.
default(parisizemax,"2G");
default(nbthreads,1);
default(realprecision,80);
setrand(1);
P=x^26+22*x^13-4;
B=1000000;
{emit(nf,bn,pr,p,q)=
  my(a=bnfisprincipal(bn,pr,3)[2],v,c);
  if(type(a)!="t_COL" || #a!=26 || denominator(a)!=1,
    error("nonintegral candidate ",pr));
  if(abs(nfeltnorm(nf,a))!=q || nfeltval(nf,a,pr)!=1,error("bad generator ",pr));
  \\ Write sum (a_i+b_i*theta)t^i, with 10*theta=t^13+6.
  v=Vecrev(lift(nfbasistoalg(nf,10*a)),26);
  c=concat(vector(13,i,[(v[i]-6*v[i+13])/10,v[i+13]]));
  if(#c!=26 || denominator(c)!=1,error("bad coefficients ",pr));
  print([p,pr.f,c])
}
{generate()=
  my(nf=nfinit(P),bn=bnfinit(P,1),ct=0,d,q);
  if(nf.disc!=2^24*5^13*13^26 || nf.sign!=[2,12] || nf.zk!=bn.zk,error("field"));
  forprime(p=2,B,
    if(p>1000 && kronecker(5,p)!=1,next);
    d=idealprimedec(nf,p,if(p>1000,1,0));
    for(i=1,#d,
      q=p^d[i].f;
      if(q>B,next);
      emit(nf,bn,d[i],p,q);
      ct++
    )
  );
  if(ct!=78557,error("count ",ct))
}
generate()
quit
