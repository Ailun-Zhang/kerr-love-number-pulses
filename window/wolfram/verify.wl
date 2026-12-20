(* gram *)
Print[Module[{p,poly,v,x,g,mom,idx,gram,c,ev,noise,tau,mu,sg,n},p[0]=1;Do[p[n+1]=Expand[(1-v^2)^2 D[p[n],v]+(4 n v (1-v^2)-8v)p[n]],{n,0,7}];poly=Table[Expand[p[n]],{n,3,8}];mom=Table[2 NIntegrate[Evaluate[(p[n]/.v->x/Sqrt[1+x^2])^2(1+x^2)^(4 n-3/2) Exp[-8x^2]],{x,0,8},WorkingPrecision->60,AccuracyGoal->31,PrecisionGoal->31],{n,3,8}];gram=Table[If[OddQ[i+j],0,(-1)^((i-j)/2)mom[[(i+j)/2+1]]],{i,0,5},{j,0,5}];c=DiagonalMatrix[1/Sqrt[mom]];mu=c.gram.c;ev=Eigenvalues[mu];noise=Sqrt[Inverse[mu][[1,1]]];N[{Sqrt[mom],ev,Max[ev]/Min[ev],noise,mu},17]]];

(* angles *)
Print[Module[{wt,x,y,poly,mu,nodes,weights,checks,v,h,t,theta,ix},
 wt=21/64 (1-y^2)(1+y)^4;poly=165y^4-120y^2+11;
 mu=Table[Integrate[wt y^j,{y,-1,1}],{j,0,6}];
 nodes=Flatten[Table[{-1,1} Sqrt[(120+s Sqrt[120^2-4 165 11])/(2 165)],{s,{-1,1}}]];
 weights=FullSimplify[LinearSolve[Table[nodes[[i]]^j,{j,0,3},{i,4}],Take[mu,4]]];
 checks=FullSimplify[Table[weights.(nodes^j)-mu[[j+1]],{j,0,6}]];
 ix={-5,-3,-1,1,3,5};theta=Table[Exp[I k Pi ix/6],{k,0,5}];
 {mu,FullSimplify[Table[Integrate[wt poly y^j,{y,-1,1}],{j,0,2}]],N[{nodes,weights},16],checks,FullSimplify[ConjugateTranspose[theta].theta/6]==IdentityMatrix[6]}]];

(* angle_noise *)
Print[Module[{wt,x,y,poly,mu,nodes,weights,checks,v,h,t,theta,ix},
 wt=21/64 (1-y^2)(1+y)^4;poly=165y^4-120y^2+11;
 mu=Table[Integrate[wt y^j,{y,-1,1}],{j,0,6}];
 nodes=Flatten[Table[{-1,1} Sqrt[(120+s Sqrt[120^2-4 165 11])/(2 165)],{s,{-1,1}}]];
 weights=FullSimplify[LinearSolve[Table[nodes[[i]]^j,{j,0,3},{i,4}],Take[mu,4]]];
 checks=FullSimplify[Table[weights.(nodes^j)-mu[[j+1]],{j,0,6}]];
 ix={-5,-3,-1,1,3,5};theta=Table[Exp[I k Pi ix/6],{k,0,5}];
 n=FullSimplify[(2/3)*Total[weights^2/((1+nodes)^4(1-nodes^2))]]; {n,N[Sqrt[n],18],N[1.32092830705240188958299`20 Sqrt[n],18]}]];

(* window_edge *)
Print[Module[{u,v,f,k,ks={1,2,4},ww={64,-20,1}/45,ft,edge,pair},v=u/Sqrt[1+u^2];f=Exp[-4u^2]/(1+u^2)^(3/2);ft=Table[2NIntegrate[Evaluate[f Cos[k v]],{u,0,8},WorkingPrecision->65,AccuracyGoal->42],{k,ks}];edge=48NIntegrate[Evaluate[f/(1-v)^5],{u,-8,0,8},WorkingPrecision->65,AccuracyGoal->42];pair=Sin[ks]/(ks^3 ft);N[{ft,edge,pair,ww.pair,edge ww.pair},25]]];
