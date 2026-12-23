\\ Certified descent and Thue equations for the pair (2,1).
\\ Run with gp -q -s 128000000 cubic.gp
ck(t)=if(!t,error("verification failed"));
f=x^3+8*x+3; b=bnfinit(f,1); t=Mod(x,f);
ck(bnfcertify(b)==1 && b.no==1 && b.disc==poldisc(f) && b.disc==-2291);
e=-47*t^2-576*t-206;
ck(abs(bnfisunit(b,e)[1])==1 && norm(e)==1);
z=[103*t^2-38*t+838,-t,2*t^2-2*t-1];
ck(apply(norm,z)==[3,3,3]);
ck(#Set(apply(a->idealhnf(b,a),z))==3);
z=concat(z,[e*z[1],z[2]/e,z[3]/e]);
M(i,l)=matrix(3,3,j,k,polcoef(lift(z[i]*t^(j+k-2)),l));
{
forstep(i=1,3,2,
  Q=M(i,2); W=M(i,1);
  forvec(v=[[0,8],[0,8],[0,8]],ck((v*Q*v~)%9!=0 || (v*W*v~)%9!=8));
  print("i = ",i," excluded modulo 9")
)
}
R=vector(6);
R[2]=[3,16,0;0,0,2;0,2,0];
R[4]=[-17,-570,-195;1,26,9;-2,-70,-24];
R[5]=[4,26,-12;16,72,-27;14,4,15];
R[6]=[2,12,21;4,32,57;-4,-2,0];
results=List();
{
for(i=2,6,if(i!=3,
  Q=M(i,2); W=M(i,1); C=M(i,0); V=R[i]*[x^2,x,1]~;
  ck(abs(matdet(R[i]))==12 && V~*Q*V==0 && matdet(Q)!=0);
  F=-V~*W*V;
  ck(poldegree(F)==4 && polisirreducible(F));
  print("i = ",i,", F = ",F);
  T=thueinit(F,1);
  fordiv(12,h,
    my(A=thue(T,h^2));
    for(j=1,#A,
      my(u=A[j][1],v=A[j][2],U=R[i]*[u^2,u*v,v^2]~/h);
      if(gcd(u,v)!=1 || denominator(U)!=1,next);
      ck(U~*Q*U==0 && U~*W*U==-1);
      my(X=U~*C*U/2);
      listput(results,[i,h,X])
    )
  )
))
}
print("Primitive integral lifts: ",Set(Vec(results)));
ck(Set(Vec(results))==Set([[2,1,36],[2,3,0],[4,2,5],[4,3,1/2],[6,2,1],[6,6,13]]));
pairs=List();
{
for(j=1,#results,
  my(a=results[j][3],v);
  if(a<2 || denominator(a)!=1,next);
  ck(issquare((8*a^3+16*a+3)/3,&v) && v%2==1);
  my(y1=(1+v)/2);
  if(y1>=a+2,listput(pairs,[a,y1]))
)
}
ck(Set(Vec(pairs))==[[5,10],[13,39],[36,177]]);
print("All checks passed. Pairs = ",Set(Vec(pairs)));
