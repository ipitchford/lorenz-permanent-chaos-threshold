#include "fast.hpp"
const I rl=rat(240578,10000),rh=rat(240580,10000),R=hull(rl,rh),r0=rat(240579,10000);
const I X0=6.10838796,Y0=4.79264157,K=.319816595,M0=.5914,det=1+K*M0;
V sec(I x,I y,I r){return {x,y,r-1,r};}
V coord(I s,I u,I r){return sec(X0+s+M0*u,Y0-K*s+u,r);}
V su(V x){return {(x[0]-M0*x[1])/det,(K*x[0]+x[1])/det,0,x[3]};}
V pos(V x){return su(x-V{X0,Y0,0,0});}
V ds={1,-K,0,0},du={M0,1,0,0},dr={0,0,1,1};
V refl(V x){return {-x[0],-x[1],x[2],x[3]};}
I lam(I r){return (root(81+40*r)-11)/2;}
J quot(J a,J b){return {a.f/b.f,(1/b.f)*(a.d-(a.f/b.f)*b.d)};}
pair<V,V> start(I r){
 constexpr int n=32;
 J L(lam(r),V{10/(2*lam(r)+11),0,0,0});
 J x[n+1],y[n+1],z[n+1];
 x[1]=J(1);
 y[1]=J(1)+rat(1,10)*L;
 for(int i=2;i<=n;i++){
   J xz,xy;
   for(int j=1;j<i;j++){
    xz=xz+x[j]*z[i-j];xy=xy+x[j]*y[i-j];
   }
   x[i]=quot(I(-10)*xz,((i-1)*L)*((i+1)*L+J(11)));
   y[i]=(J(1)+(I(i)/10)*L)*x[i];
   z[i]=quot(xy,i*L+J(b));
 }
 J a,c,d;
 for(int i=1;i<=n;i++){a=a+x[i];c=c+y[i];d=d+z[i];}
 I e=sym(2e-19);
 return {{a.f+e,c.f+e,d.f+e,r},{a.d[0]+e,c.d[0]+e,d.d[0]+e,1}};
}
struct Tip{V q,dq,A,dA;I t1,t2;};
Tip tip(I r){
 auto [launch,dl]=start(r);
 auto h=solve(launch,true);
 V q=refl(h.x),dq=refl(h.D*dl);
 auto g=solve(q);
 return {q,dq,pos(g.x),su(g.D*dq),h.t,g.t};
}
void subset(I x,I domain){good(x);check(domain.l<=x.l&&x.h<=domain.h,"not enclosed");}
I sub(I x,I domain){subset(x,domain);return x;}
