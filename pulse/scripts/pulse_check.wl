Module[{v,k,a,rr,s,c,kap,b,R,alt,q,A1,A2,pulse,f,F3,F4,qx,u,II,xx,ff},
a=Sqrt[56/179];s=a^2;c=Sqrt[1-s];
kap=-16 a(1+3s)/15;b=-2/21+5224 s/315+173776 s^2/10395-256 s^3/45045;
R=-4096 s(1+3s)2 Pi a Coth[2 Pi a/c]/1215;
A1[t_]:=-128(7+44t)/1485;A2[t_]:=128(14-443t)/4455;
q[t_]:=Together[(-2A1[t]+A2[t])/(-2A1[t]-A2[t])];
pulse=Exp[-4v^2/(1-v^2)];
F3=32v(3-v^2-15v^4-3v^6)pulse/(1-v^2)^6;
F4=32(3+3v^2-106v^4+78v^6+135v^8+15v^10)pulse/(1-v^2)^8;
ff=FullSimplify[(F3^2/.v->xx/Sqrt[1+xx^2])/(1+xx^2)^(3/2),Element[xx,Reals]];II=2 NIntegrate[Evaluate[ff],{xx,0,8},WorkingPrecision->55,AccuracyGoal->32];
rr=Table[2 NIntegrate[Cos[k xx/Sqrt[1+xx^2]] Exp[-4xx^2]/(1+xx^2)^(3/2),{xx,0,8},WorkingPrecision->50,AccuracyGoal->30],{k,{1/2,1,2,4}}];
{N[{a,R/kap,R kap/b^2,15/(4 Sqrt[II]),II},20],N[rr,20],q[u],q[s],Factor[D[pulse,{v,3}]-F3],Factor[D[F3,v]-F4],Together[R/kap-512 Pi s Coth[2 Pi a/c]/81]}]
