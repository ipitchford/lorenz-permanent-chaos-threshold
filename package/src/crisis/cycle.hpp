#include "iv.hpp"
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
void crossing(){
 I s=sym(.00075),u=sym(.00045);
 auto H=solve(coord(s,u,R));
 auto a=su(H.D*ds),c=su(H.D*du),d=su(H.D*dr);
 auto h=solve(coord(0,0,r0));
 V center=pos(h.x);
 cout<<"R "<<R<<"\np-period "<<H.t<<" box "<<coord(s,u,R)<<"\nDS "<<a<<"\nDU "<<c<<"\nDR "<<d<<"\ncenter "<<center<<endl;
 I slope=sym(.001),speed(1.9,2.6);
 V image=center+s*a+u*c+(R-r0)*d;
 I outside=center[1]+s*a[1]+(R-r0)*d[1];
 I L=c[1]-slope*c[0];
 I m=(slope*a[0]-a[1])/L;
 I v=(speed+slope*d[0]-d[1])/L;
 cout<<"S range "<<image[0]<<" U other terms "<<outside<<" expansion "<<L<<"\ntransform slopes "<<m<<" speed "<<v<<endl;
 check(image[0].mag()<s.h&&(outside+(c[1]-1)*u.h).l>0&&(outside-(c[1]-1)*u.h).h<0,"sides");
 check(L.l>1&&m.mag()<slope.h&&v.l>speed.l&&v.h<speed.h,"transform");
 check((a[0]+c[0]*slope).mag()<1,"graph contraction");
 I pU=outside/(1-c[1]),pS=image[0];
 V p=coord(pS,pU,R);
 cout<<"p enclosure "<<p<<" eigenvalues "<<(a[0]+c[0]*slope)<<" "<<L<<endl;
 auto w=tip(R),mid=tip(r0);
 V A=mid.A+(R-r0)*w.dA;
 cout<<"q "<<w.q<<"\nq_r "<<w.dq<<"\nA "<<A<<"\nA_r "<<w.dA<<"\n";
 subset(A[0],s);subset(A[1],u);
 I D=w.dA[1]-slope*w.dA[0]-speed;
 cout<<"displacement derivative "<<D<<endl;
 check(D.h<0,"parameter");
 I g0=sym((I(center[1].mag())+slope.h*I(center[0].mag())).h)/(L-1);
 I tightlo=rat(240579003875,10000000000LL),tighthi=rat(240579003885,10000000000LL);
 for(I r:{rl,rh,tightlo,tighthi}){
   auto t=tip(r);
   I gap=t.A[1]-g0-slope*t.A[0]-speed*(r-r0);
   cout<<"r "<<r<<" q "<<t.q<<"\nPq "<<t.A<<" gap (coarse) "<<gap<<endl;
   if(r.l==rl.l||r.l==rh.l){check(r.l==rl.l?gap.l>0:gap.h<0,"end sign");continue;}
   // Center stable graph by three forward returns from A and a tiny residual bound.
   V z=t.A;
   for(int i=0;i<3;i++){
    subset(z[0],s);subset(z[1],u);
    z=pos(solve(coord(z[0],z[1],r)).x);
   }
   subset(z[0],s);subset(z[1],u);
   V k=pos(solve(coord(z[0],z[1],r)).x)-z;
   I G=(k[1]-slope*k[0])/(L-1);
   I original=G/(L*L*L);
   cout<<"refined gap "<<original<<endl;
   check(r.l==tightlo.l?original.l>0:original.h<0,"tight sign");
 }
 cout<<"gamma "<<lam(hull(tightlo,tighthi))/b<<endl;
}
