\\ Run gp -fq principal.gp in the directory containing primes.txt.
\\ Verification uses only integers and polynomials. Require PRINCIPAL OK.
default(parisizemax,"2G");
default(nbthreads,1);
P=x^26+22*x^13-4;
B=1000000;
\\ Product of all distinct factors of residue degree f with p^f <= B.
\\ At 5 the single possible value of theta is 2. At 2 we check t directly.
{eligible(p)=
  my(m=Mod(1,p)*if(p==5,x^13+1,P),a=Mod(x,m),g=1,h);
  for(j=1,logint(B,p),
    a=a^p;
    h=gcd(m,lift(a)-x);
    g=g*(h/gcd(g,h))
  );
  g/pollead(g)
}
{record(fd,p)=
  my(s=filereadstr(fd),chars,z,r);
  if(type(s)!="t_STR",error("missing record at ",p));
  chars=Vecsmall(s);
  for(i=1,#chars,
    z=chars[i];
    if(!(z==32 || z==44 || z==45 || z==91 || z==93 || (z>=48 && z<=57)),
      error("invalid character at ",p))
  );
  r=eval(s);
  if(type(r)!="t_VEC" || #r!=3 || type(r[1])!="t_INT" || r[1]!=p ||
     type(r[2])!="t_INT" || r[2]<1 || r[2]>logint(B,p) ||
     type(r[3])!="t_VEC" || #r[3]!=26 ||
     !vecmin(vector(26,i,type(r[3][i])=="t_INT")),error("invalid data at ",p));
  r
}
{verify()=
  my(fd=fileopen("primes.txt"),r,f,c,U,V,W,g,h,ct=1,deg=vector(26));
  r=record(fd,2);
  if(r[2]!=2 || r[3]!=vector(26,i,i==3),error("dyadic generator"));
  deg[2]=1;
  forprime(p=3,B,
    if(p>1000 && kronecker(5,p)!=1,next);
    g=eligible(p);
    while(poldegree(g)>0,
      r=record(fd,p); f=r[2]; c=r[3];
      U=Polrev(vector(13,i,c[2*i-1]));
      V=Polrev(vector(13,i,c[2*i]));
      W=10*U+(x^13+6)*V;
      if(abs(polresultant(P,W))!=10^26*p^f,error("norm at ",p));
      h=gcd(g,Mod(1,p)*if(p==5,U+2*V,W));
      if(poldegree(h)!=f || !polisirreducible(h),error("factor at ",p));
      g=g/h;
      ct++; deg[f]++
    )
  );
  if(filereadstr(fd)!=0,error("extra records"));
  fileclose(fd);
  if(ct!=78557 || deg!=concat([78393,135,16,9,0,4],vector(20)),error("counts"));
  print("verified ",ct," ",deg);
  print("PRINCIPAL OK")
}
verify()
quit
