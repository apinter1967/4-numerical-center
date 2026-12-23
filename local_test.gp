sqchecked(b,pr,z,n)={
 my(v=nfeltval(b,z,pr), e=pr.e, u=nfbasistoalg(b,pr[2]), a);
 ck(n==2 && nfeltval(b,u,pr)==1);
 if(v%2, return(0));
 a=z/u^v;
 if(pr.p!=2,return(issquare(nfmodpr(b,a,pr))));
 ck(pr.f==1);
 for(i=0,2^e-1,
   my(t=1+sum(j=1,e,bittest(i,j-1)*u^j));
   if(a==t^2 || nfeltval(b,a-t^2,pr)>2*e,return(1))
 );
 return(0);
};
\\ Kummer bounds for D and the norm image, using PARI/GP.
\\ All fields are defined by exact polynomials. Run gp -q -s 180000000 local_test.gp
\\ Local square test only. Use rank.gp for the class group certification.
ck(t)=if(!t,error("rank certificate: assertion failed"));
f=x^6-240*x^4-2160*x^3-6720*x^2-5040*x+14400;
A=[2,3,5,13,1511,541391];
b=bnfinit(f,1);
ck(b.sign==[2,2] && b.no==2);
ck(b.disc==2^4*3^4*5^5*13^2*1511*541391);
ck(poldisc(f)==2^24*3^8*5^7*13^2*1511*541391);
ck(polsturm(f)==2);
S=concat(apply(p->idealprimedec(b,p),A));
ck(#S==16);
U=bnfunits(b,S);
w=apply(a->nfbasistoalg(b,nffactorback(b,a)), U[1]);
ck(#w==20);
\\ Validate S-support even if computed generators were not a basis.
{
for(i=1,#w,
  my(d=idealfactor(b,w[i]));
  for(j=1,matsize(d)[1],ck(setsearch(Set(A),d[j,1].p)))
)
}
valu=matrix(#S,#w,i,j,nfeltval(b,w[j],S[i]));
ck(matrank(Mod(valu,2))==15);
\\ Test independence in K*/K*^2 by valuations and residue characters.
zz=valu;
{
forprime(p=17,149,
  my(L=idealprimedec(b,p));
  for(i=1,#L,if(L[i].f==1,
    my(r=nfmodprinit(b,L[i]));
    zz=matconcat([zz;matrix(1,#w,j,k,!issquare(nfmodpr(b,w[k],r)))])
  ))
)
}
ck(matrank(Mod(zz,2))==20);
norms=apply(a->norm(a),w);
M=matrix(7,#w,i,j,if(i==1,norms[j]<0,valuation(norms[j],A[i-1])));
ck(matrank(Mod(M,2))==5);
\\ Roots theta of f satisfy theta = 2t-4, so use t=2,3/2,-16/7.
C=[-x,-1-x,-60-7*x];
\\ Return a matrix of local square classes of elts in each completion.
coord(pr,elts)={
  my(base=[Mod(1,f)],c=vector(#elts));
  for(j=1,#elts,
    my(t=select(i->sqchecked(b,pr,elts[j]*base[i],2),[1..#base],1));
    if(#t,c[j]=t[1]-1,c[j]=#base;base=concat(base,elts[j]*base))
  );
  return(matrix(10,#elts,i,j,bittest(c[j],i-1)))
};
{
for(k=1,#A,
  my(p=A[k],L=idealprimedec(b,p),e=if(p==2,[-1,2,5],[p,lift(znprimroot(p))]));
  my(facs=vecsort(apply(l->l.e*l.f,L)),need=[2,1,0,1,2,2][k]);
  ck(facs==[[1,5],[2,4],[1,5],[2,4],[1,1,2,2],[1,1,2,2]][k]);
  my(z=concat([e,C,w]),B=matrix(0,#z));
  for(i=1,#L,B=matconcat([B;coord(L[i],z)]));
  B=Mod(B,2);
  my(V=B[,1..#e],Y=B[,1..#e+3],W=B[,#e+4..#z]);
  ck(matrank(Y)-matrank(V)==need);
  my(extra=matker(Y~)~*W);
  M=matconcat([M;lift(extra)]);
  print("p=",p,"  local norm dimension ",need,"  surviving S-unit dimension ",20-matrank(Mod(M,2)))
)
}
ck(matrank(Mod(M,2))==9);
print("Fake dimension <= ",20-9-7);
print("Alternative local checks passed.");
