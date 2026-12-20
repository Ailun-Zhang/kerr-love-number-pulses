Module[{del,t,p,x,r,m,a,b,l,k,u,om,lam,v,j,h,beta,alpha,ll,aj,tf,df,f,flt,sol,rr,hh,nt,dr,s,dl,D1,D2,y,w,zt,hz,integrand},
 x=r-b;del=r^2-2b r+a^2;t=r^2+a^2;p=I a m;k=I om t-a m;
 D1=(4x+om t+p)/del;D2=D[D1,r]+D1^2;
 tf=del (u''[r]+2D1 u'[r]+D2 u[r])-2x (u'[r]+D1 u[r])+((k^2+4I x k)/del+8om r-lam)u[r];
 df=del u''[r]+(6x+2p+2om t)u'[r]+(4-lam+10om r)u[r];
 D1=2om t/del;D2=D[D1,r]+D1^2;
 flt=del (u''[r]+2D1 u'[r]+D2 u[r])+(6x+2p)(u'[r]+D1 u[r])-6u[r]-df;
 sol=2om t u'[r]+(lam-10-6om r+4om t/del(2x+p+om t))u[r];
 ll=l(l+1);dl[s_]:=(s+l+3)(s-l+2);
 alpha[j_]:=-(2j+10)h/dl[j+1];beta[j_]:=-2p j/dl[j-1];
 aj[j_]:=-((4b j+10b+2p(1+4/ll))h+2p(j+1)alpha[j]+(2j+8)h beta[j])/(2j+5);
 hh=del w''[r]+(-2x+2p)w'[r]-(ll-2)w[r];
 dr=del D[w[r],{r,6}]+(6x+2p)D[w[r],{r,5}]+(6-ll)D[w[r],{r,4}];
 zt=r+I a y;hz=zt^2w''[r]-2zt w'[r];
 integrand=-2D[hz,{r,2}]+4D[hz,r]/zt-4hz/zt^2;
 {Together[tf-df],Together[flt-sol],Factor[aj[#]+2b h]&/@{-l-3,l-2},Together[D[hh,{r,4}]-dr],Together[integrand+2zt^2D[w[r],{r,4}]],Table[Integrate[(1-y^2)^(l-2)(1+y)^4,{y,-1,1}],{l,2,3}]}]
