Module[{y,z,x,u,v,den,w,w1,w2,q,a,b,t,H,A,B,moments,wp,xx,interpolated,k,deg,st,poly,roots},
 w1=(60-Sqrt[1785])/165;w2=(60+Sqrt[1785])/165;
 moments=Table[Integrate[21/64(1-y)(1+y)^5 y^k,{y,-1,1}],{k,0,6}];
 poly=y^4-8y^2/11+1/15;
 roots={Sqrt[w1],-Sqrt[w1],Sqrt[w2],-Sqrt[w2]};
 w[z_]:=Module[{p,c},p=PolynomialQuotient[poly,y-z,y];c=D[poly,y]/.y->z;CoefficientList[p,y].moments[[;;4]]/c];
 wp=w/@roots;
 den[z_]:=(1-z)*(1+z)^5;
 interpolated=Table[RootReduce[wp.(roots^k)-moments[[1+k]]],{k,0,6}];
 H=Table[Cos[m Pi j/6]+I Sin[m Pi j/6],{j,0,5},{m,{-5,-3,-1,1,3,5}}];
 {moments,RootReduce[poly/.y->roots],interpolated,N[wp,14],RootReduce[2/3 Total[MapThread[#1^2/den[#2]&,{wp,roots}]]],(Expand /@ (ConjugateTranspose[H].H))===6 IdentityMatrix[6]}
]