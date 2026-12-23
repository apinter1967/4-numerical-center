\\ Independent Gram certificate. Run gp -s 256M -q check_gram.gp
\\ in the directory containing log_matrix.txt.
ck(x)=if(!x,error("Gram certificate failed"));
integer(s)={
  my(v=Vec(Vecsmall(s)),sg=1);
  if(v[1]==45,sg=-1;v=v[2..#v]);
  v=apply(a->a-48,v);
  ck(#v>0 && vecmin(v)>=0 && vecmax(v)<=9);
  return(sg*fromdigits(v));
};
rows=apply(s->apply(integer,strsplit(s," ")),readstr("log_matrix.txt"));
ck(#rows==8 && vecmin(apply(length,rows))==2 && vecmax(apply(length,rows))==2);
A=matconcat([matid(8),matrix(8,2,i,j,rows[i][j])])~;
U=qflll(A);
ck(abs(matdet(U))==1);
V=A*U;
G=V~*V;
last=1;
{
for(i=1,8,
  d=matdet(G[1..i,1..i]);
  ck(d>10^5200*last);
  print("Gram ",i," OK");
  last=d
)
}
print("All eight squared lengths exceed 10^5200.");
