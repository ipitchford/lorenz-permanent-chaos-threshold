#include "tools.hpp"
#include "shape.h"
#include <cfenv>
#include <limits>
#include <sys/resource.h>
double cpu(){return double(clock())/CLOCKS_PER_SEC;}
struct Range{
 I x;bool init=false;
 void add(I v){good(v);x=init?hull(x,v):v;init=true;}
};
struct Curve{I x,m,g;};
Curve curve(I y,I r){
 I d=r-r0,v=y+.601*d;
 check(v.l>=-6.25&&v.h<=6,"spline range");
 Range x,m,g;
 for(int j=max(0,int((v.l+6.25)*8)-1);j<=min(97,int((v.h+6.25)*8)+1);j++){
   double l=j/8.-6.25;
   I s=inter(v,I(l,l+.125)); if(s.h<s.l)continue;
   I t=(s-l)*8;
   I p[3],q[3];
   for(int k=0;k<3;k++){
    I a=A[j][2*k],b1=A[j][2*k+1],c=A[j+1][2*k],d1=A[j+1][2*k+1];
    I e=8*(c-a),f=3*e-2*b1-d1,h=b1+d1-2*e;
    p[k]=a+(s-l)*(b1+t*(f+t*h)); q[k]=b1+t*(2*f+3*t*h);
   }
   I slope=q[0]+d*(q[1]+d*q[2]);
   x.add(p[0]+d*(p[1]+d*p[2]));m.add(slope);g.add(p[1]+2*d*p[2]+.601*slope);
 }
 check(x.init,"curve");return {x.x,m.x,g.x};
}
double lower(double y){return y< -4?.87:.545;}
const double high=2.4;
struct Test{
 int calls=0,leaves=0,centers=0;
 Range m,d,off,u,v,z,aa,bb,cc,du1,dv,dz,times;
 double startcpu=cpu();
 void print(){
   cout<<"calls "<<calls<<" leaves "<<leaves<<" centers "<<centers<<" m "<<m.x<<" d "<<d.x<<" off "<<off.x<<" T "<<times.x<<" CPU "<<cpu()-startcpu<<endl;
   if(aa.init)cout<<"u v z "<<u.x<<" "<<v.x<<" "<<z.x<<" A B C "<<aa.x<<" "<<bb.x<<" "<<cc.x<<" du dv dz "<<du1.x<<" "<<dv.x<<" "<<dz.x<<endl;
 }
 void enter(I y,I o,I r){
   auto c=curve(y,r);
   auto ini=sec(c.x+o,y,r);
   check(field(ini)[2].l> -150&&(ini[0]-y).l>0&&field(ini)[2].h< -10&&c.m.l>.545&&c.m.h<high,"entry id");
   auto h=solve(ini,false,.3125);
   I l=lam(r),a=1+l/10,b1=1-(11+l)/10,k=1/(a-b1);
   auto eig=[&](V w)->V{return {k*(w[1]-b1*w[0]),k*(a*w[0]-w[1]),w[2],w[3]};};
   V w=eig(h.x),F=eig(field(h.x));
   check(w[0].mag()<1&&w[2].l>8&&w[2].h<10.9&&w[1].mag()<(.021*w[2]).l,"patch");
   check((y.l!=left||w[0].h<-.1)&&(y.h!=right||w[0].l>.1),"patch sides");
   for(double m0:{.545,high}){
    V D=eig(h.D*V{m0,1,0,0});
    I a0=F[0]*D[2]-F[2]*D[0],b0=(F[1]*D[2]-F[2]*D[1])/a0,c0=(F[0]*D[1]-F[1]*D[0])/a0;
    check(a0.l>51&&b0.mag()<.24&&c0.mag()<.075,"area");
    check(D[0].l>1.5&&(D[1]/D[0]).mag()<.25&&(D[2]/D[0]).mag()<.9,"vector");
    aa.add(a0);bb.add(b0);cc.add(c0);du1.add(D[0]);dv.add(D[1]/D[0]);dz.add(D[2]/D[0]);
   }
   u.add(w[0]);v.add(w[1]);z.add(w[2]);
 }
 double width=.004,left=-1.165,right=-.475;
 void regular(I y,I o,I r){
    auto c=curve(y,r); I x=c.x+o;
    check(field(sec(x,y,r))[2].l> -150&&(x-y).l>0&&field(sec(x,y,r))[2].h<-10,"source id");
    check(c.m.l>lower(y.l)&&c.m.h<high,"input cone");
    auto h=solve(sec(x,y,r),false,0,1./64,true);
    double sg=y.h<=left?-1:1;
    check((sg*(h.x[0]-h.x[1])).l>0&&field(h.x)[2].h< -10&&h.t.l>.5,"destination");
    I mu,exp;
    bool first=true;
    for(double a:{lower(y.h),high}){
      V D=h.D*V{a,1,0,0};
      check(D[1].l>1.001,"expansion");
      V w=h.W*V{a,1,0,0}; I v=-w[1]/w[0];
      check(v.l>lower((sg*h.x[1]).l)&&v.h<high,"slope");
      if(first){mu=v;exp=D[1];first=false;}
      else{mu=hull(mu,v);exp=hull(exp,D[1]);}
    }
    if(y.l==-4||y.h==-4)check((-h.x[1]).h<3,"left cutover");
    auto q=curve(sg*h.x[1],r); I err=sg*h.x[0]-q.x;
    if(err.mag()>=width){
     centers++;
     I xc=curve(y.mid(),r.mid()).x+o.mid();
     auto center=solve(sec(xc,y.mid(),r.mid()));
     err=sg*center.x[0]-curve(sg*center.x[1],r.mid()).x;
     V F=field(h.x);V w=(sg/F[2])*(h.W[1]+q.m*h.W[0]+(F[0]-q.m*F[1])*h.W[3]);
     err=err+sym((I(w[0].mag())*o.rad()+I((w[1]+w[0]*c.m).mag())*y.rad()+I((w[2]+w[3]+w[0]*c.g-q.g).mag())*r.rad()).h);
     check(err.mag()<width,"offset");
    }
    d.add(exp);m.add(mu);off.add(err);times.add(h.t);
 }
 void exitface(I Z,I V0,I r,bool boundary=false,int side=0){
   I l=lam(r),a=1+l/10,b1=1-(11+l)/10;
   // Face v variation is one common generator. Independent interval errors
   // enclose the center and slope residual for the entire parameter box.
   double vc0=V0.mid(),b0=b1.mid(),rv=V0.rad();
   I vb=I(b0)*rv;
   Zono initial({1+I(vc0),a+b1*vc0+sym((vb.rad()+I(b1.rad())*rv).h),Z,r});
   initial.g.push_back({rv,vb.mid(),0,0});
   auto h=solve({1+V0,a+b1*V0,Z,r},true,0,1./64,true,&initial);
   V g=h.D*V{1,b1,0,0},f=h.D*V{0,0,1,0};
   V y=f+sym(.075)*g;
   check(h.t.l>.5&&field(h.x)[2].h< -10&&(h.x[0]-h.x[1]).l>0,"exit id");
   if(boundary){
     auto q=curve(h.x[1],r);
     I err=h.x[0]-q.x;
     if(err.mag()>=width){
       centers++;
       I zc=Z.mid(),vc=side?side*.021*zc:I(V0.mid()),rc=r.mid(),lc=lam(rc);
       auto center=solve({1+vc,1+lc/10+(1-(11+lc)/10)*vc,zc,rc},true);
       err=center.x[0]-curve(center.x[1],rc).x;
       V F=field(h.x);V w=(I(1)/F[2])*(h.W[1]+q.m*h.W[0]+(F[0]-q.m*F[1])*h.W[3]);
       I gv=w[0]+b1*w[1],gr=w[3]+w[1]*(1-V0)/(2*l+11)-q.g;
       err=err+sym((I(gv.mag())*(V0-vc).mag()+I(w[2].mag())*Z.rad()+I(gr.mag())*r.rad()).h);
     }
     check(err.mag()<width,"face offset");off.add(err);
   }else{
     check(y[1].l>.22,"exit expansion");
     V W=h.W*V{0,0,1,0}+sym(.075)*(h.W*V{1,b1,0,0}); I p=-W[1]/W[0];
     check(p.l>lower(h.x[1].l)&&p.h<high,"exit cone");
     m.add(p);d.add(y[1]);times.add(h.t);
   }
 }
 void box(int type,I y,I o,I r,int n=0){
  if(type==2&&o.l>(.021*y).h)return;
  if(type==2&&o.h<-(.021*y).h)return;
  calls++;
  try{
    if(type==0)regular(y,o,r);
    if(type==1)enter(y,o,r);
    if(type==2)exitface(y,o,r);
    if(type==3||type==4)exitface(y,(type==3?1:-1)*.021*y,r,true,type==3?1:-1);
    if(type==5)exitface(y,o,r,true);
    leaves++;return;
  }catch(const runtime_error&err){
    if(n>=28||calls>250000){cout<<"fail "<<type<<" "<<err.what()<<" "<<y<<" "<<o<<" "<<r<<endl;throw;}
  }
  double a=y.rad(),b1=o.rad()*(type==2?1.35:type>=2?9:.25),c=r.rad()*(type==2?.2:type>=2?.38:(y.l>3?.55:.27));
  if(c>max(a,b1)){
    box(type,y,o,I(r.l,r.mid()),n+1);box(type,y,o,I(r.mid(),r.h),n+1);
  }else if(b1>a){
    box(type,y,I(o.l,o.mid()),r,n+1);box(type,y,I(o.mid(),o.h),r,n+1);
  }else{
    box(type,I(y.l,y.mid()),o,r,n+1);box(type,I(y.mid(),y.h),o,r,n+1);
  }
 }
};
