Module[{t,n,p,ks,v,u,c,x,r,a,h,f,k,dw,chi,st,k0,ss,x0,spin,delta,sig,sp,tp,pp,rr,q,mu,j,wp,wr,cross,opt,ans,b,g},
  k[x_]:=2 NIntegrate[Exp[-4u^2]Cos[x u/Sqrt[1+u^2]]/(1+u^2)^(3/2),{u,0,6},WorkingPrecision->62,PrecisionGoal->39];
  rr=k/@{1/2,1,2,4,8};
  ans=Table[
   ks=2^Range[0,n-1];wp=Table[Product[If[j==p,1,ks[[j]]^2/(ks[[j]]^2-ks[[p]]^2)],{j,n}],{p,n}];
   {ks,wp,Table[wp.ks^(2p),{p,1,n}],Together[Total[wp]-1],N[Norm[wp rr[[2]]/(ks^3 rr[[2;;n+1]])],18]},{n,1,4}];
  c=1/2;g=8/3;h=Exp[-4t^2/(1-t^2)];f=32t(3-t^2-15t^4-3t^6)h/(1-t^2)^6;
  chi=Sqrt[56/179];ss=chi^2; q=512Pi ss Coth[2Pi chi/Sqrt[1-ss]]/81;
  st=-16chi(1+3ss)/15;sp=-4096ss(1+3ss)2Pi chi Coth[2Pi chi/Sqrt[1-ss]]/1215;
  b=-2/21+5224ss/315+173776ss^2/10395-256ss^3/45045;
  {ans,FullSimplify[sp/st-q],N[st sp/b^2,18],Factor[D[h,{t,3}]-f],N[rr,15],
   FullSimplify[Det[{{-2,1},{-2,-1}}]],{28+707x,-56+179x}.{{-2,1},{-2,-1}}//Expand}
]