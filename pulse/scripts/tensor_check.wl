Module[{x={t,r,y,ph},a,r,t,y,ph,ss,dd,si,g,dg,ddg,geo,pairs,iv,test,ex,n=4},
 x={t,r,y,ph}; ss=1-y^2;dd=r^2-2 r+a^2;si=r^2+a^2 y^2;
 g={{1-2r/si,0,0,2r a ss/si},{0,-si/dd,0,0},{0,0,-si/ss,0},{2r a ss/si,0,0,-(r^2+a^2+2r a^2 ss/si)ss}};
 dg=Table[D[g,q],{q,x}];ddg=Table[D[dg,q],{q,x}];
 pairs=Subsets[Range[n],{2}];
 test[ap_,rp_,yp_]:=Module[{rules={a->ap,r->rp,y->yp},iv,d,dd2,cr,rr,rm,sl,eps,tt,z,w,cc,ccs,f,gp,si0=si/.{a->ap,r->rp,y->yp},dd0=dd/.{a->ap,r->rp,y->yp},
 v1,v2,mat0,mat1,mat2,mat3,zz,ww,ff,pa,pb,uc,sa,sp,ff2,hb,bb,pp},
  gp=g/.rules;iv=Inverse[gp];d=dg/.rules;dd2=ddg/.rules;
  cr=Table[(d[[j,i,k]]+d[[k,i,j]]-d[[i,j,k]])/2,{i,n},{j,n},{k,n}];
  rr=Table[(dd2[[j,k,i,l]]+dd2[[i,l,j,k]]-dd2[[i,k,j,l]]-dd2[[j,l,i,k]])/2+
   cr[[All,j,k]].iv.cr[[All,i,l]]-cr[[All,j,l]].iv.cr[[All,i,k]],{i,n},{j,n},{k,n},{l,n}];
  rm=Table[Extract[rr,Join[i,j]],{i,pairs},{j,pairs}];sl=Table[Det[iv[[i,j]]],{i,pairs},{j,pairs}];
  eps=si0 Table[Signature[Join[i,j]],{i,pairs},{j,pairs}];tt=eps.sl;
  z=rp+I ap yp;w=z^-3;cc=rm.sl;
  sa=IdentityMatrix[6]-I tt;
  ccs=Re[z^3 sa.rm];
  pp[mat_,i_,j_,k_,l_]:=If[i==j||k==l,0,Signature[{i,j}]Signature[{k,l}]mat[[First@FirstPosition[pairs,Sort@{i,j}],First@FirstPosition[pairs,Sort@{k,l}]]]];
  v1=iv[[All,2]];v2=iv[[All,3]];
  mat0=iv.Table[pp[ccs,i,2,j,2],{i,n},{j,n}].iv iv[[2,2]]^2;
  mat1=iv.Table[pp[tt.ccs,i,2,j,3],{i,n},{j,n}].iv iv[[2,2]]iv[[3,3]];
  zz={rp^2+ap^2,0,0,ap};ww={ap (1-yp^2),0,0,1};
  mat2=(si0^2 mat0+dd0 si0 iv+si0^2 Outer[Times,v1,v1])/3;mat3=si0^2 mat1;
  hb=((rp^2+ap^2)(mat3-2Transpose@mat3)/3-ap(1-yp^2)mat2)/si0;
  {Tr[sa.cc.cc]/w^2,Tr[sa.cc.cc.cc]/w^3,mat2==Outer[Times,zz,zz],mat3==-2Outer[Times,zz,ww]-Outer[Times,ww,zz],hb==Outer[Times,{0,0,0,1},zz],
  Max[Abs[Flatten[Table[Tr[iv.rr[[All,i,All,j]]],{i,n},{j,n}]]]]}];
 {test[3/5,3,1/4],test[-5/8,11/5,-1/3],test[4/5,7/5,1/2]}]
