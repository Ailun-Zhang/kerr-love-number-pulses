(* Exterior Kerr. Physical signature -+++, R^a_bcd=d_c Gamma^a_db-..., M=1,
   0<|a|<1, r>1+sqrt(1-a^2), -1<y<1, spin +m=ell>=2,
   orientation (v,r,y,phi). L=ell(ell+1), N=L(L-2).
   Signs use psi4=-delta C_{n mbar n mbar}. *)
Module[{r,t,y,phi,a,u,S,x,de,sg,z,w,m,L,Nm,G,j,ep,geo,gi,q,B,CC,A,H,
  nc,qr,wp,rd,W,T,op,F,ag,vv,QQ,base,sy,amt,curv,c,kk,k,om,p,lam,tt,bb,weak,rem,qt,rad,zu,hor,del,ome,reg,U0,U1,U2,U3,U4,U5,test,th,comb,yol,sp,sph,sub,ang,norm,tau,al,hor0,hor1,yh,view,Fr,tor,q0},
 u=I a;S=1-y^2;x=r-1;de=x^2-1+a^2;sg=r^2+a^2 y^2;z=r+u y;w=r-u y;L=m(m+1);Nm=L(L-2);
 geo={{-1+2r/sg,1,0,-2a r S/sg},{1,0,0,-a S},{0,0,sg/S,0},{-2a r S/sg,-a S,0,S (r^2+a^2+2 a^2 r S/sg)}};
 gi=Map[Factor,Inverse[geo],{2}];
 q={-u Sqrt[S],0,-Sqrt[S],-I/Sqrt[S]};
 CC=Table[(D[geo[[k,j]],r]+D[geo[[k,2]],{t,r,y,phi}[[j]]]-D[geo[[2,j]],{t,r,y,phi}[[k]]])/2,{k,4},{j,4}];
 qr=Map[Factor,gi.CC.q-q/z-{0,q[[1]]/z,0,0}];
 nc={1,0,0,-a S};B[ep_]:={-ep u,0,sg/S,I ep(r^2-u^2)};
 A[ep_]:=m(ep-y);G[ep_]:=2(y+ep m)A[ep]-L S;
 H=z^2 W''[r]-2z W'[r];
 curv=Together[(-D[H,{r,2}]/2+D[H,r]/z-H/z^2)+z^2 W''''[r]/2];
 p=I a m;
 T=de W''[r]+(-2x+2p)W'[r]-(L-2)W[r];
 op=de W''''''[r]+(6x+2p)W'''''[r]+(6-L)W''''[r];
 base={{0,1},{(L-2)/de,(2x-2p)/de}};
 vv={1,0};
 Do[vv=Map[Together,D[vv,r]+vv.base],{4}];
 amt=Factor[Det[{vv,D[vv,r]+vv.base}]/Nm^2];
 rad=de F''[r]+(6x+2p+2om(r^2+a^2))F'[r]+(4-lam+10om r)F[r];
 c=2D[de,r]/de+2(p+om(r^2+a^2))/de;
 qt=de(QQ''[r]-2c QQ'[r]+(c^2-D[c,r])QQ[r])+(6x+2p+2om(r^2+a^2))(QQ'[r]-c QQ[r])+(4-lam+10om r)QQ[r];
 rem=Together[qt-de QQ''[r]+(2x+2p+2om(r^2+a^2))QQ'[r]-(6om r-lam)QQ[r]];
 U0=W[r];U1=W'[r];U2=W''[r];U3=W'''[r];U4=W''''[r];U5=W'''''[r];
 test=Map[Together, {U3-(de U5+(4x+2p)U4)/(L-2),U2-(de U4+2(x+p)U3)/L,U1-(de U3+2p U2)/L,U0-(de U2-2(x-p)U1)/(L-2)} /.
      U5->vv.base.{U0,U1}+D[vv,r].{U0,U1}/. U4->vv.{U0,U1}/.U3->(L U1-2p U2)/de/.U2->((L-2)U0+(2x-2p)U1)/de];
 comb=th[r]H;
 Fr=th[r] U4+2 th'[r](U3-U2/z)+th''[r](U2-2U1/z);
 sp=Together[(D[comb,{r,2}]-2D[comb,r]/z+2comb/z^2)/z^2-Fr];
 norm=Integrate[(21/64)(1-y^2)(1+y)^4,{y,-1,1}];
 ang=Table[Integrate[(1-y^2)(1+y)^2 y^k,{y,-1,1}],{k,0,6}];
 q0=-2-2om r+2(1-om a^2-p)/r;
 tt=(r^2+a^2)/de;
 weak=Together[de(F''[r]+4om tt F'[r]+(2om D[tt,r]+4om^2 tt^2) F[r])+
     (6x+2p)(F'[r]+2om tt F[r])-6 F[r]-rad-
     (2om(r^2+a^2) F'[r]+(lam-10-6om r+4om tt (2x+p+om(r^2+a^2)))F[r])];
 {qr,Map[Factor,{nc.q,B[1].q,B[-1].q+2sg/Sqrt[S],G[-1]-m(m-1)(1+y)^2}],curv,Expand[D[T,{r,4}]-op],Factor[amt de^4],rem,test,sp,norm,ang,weak}]
