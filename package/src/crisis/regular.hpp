#include "local.hpp"
#include "spline.h"
pair<I,I> curve(I y){
 check(y.l>=-6.125&&y.h<=4.875,"spline range");
 I x,m;bool first=true;
 for(int j=max(0,(int)((y.l+6.125)*32)-1);j<=min(351,(int)((y.h+6.125)*32)+1);j++){
   double l=j/32.-6.125;
   I s=inter(y,I(l,l+1./32));
   if(s.h<s.l)continue;
   I t=(s-l)*32;
   I a=coeff[j][0],b=coeff[j][1],c=coeff[j+1][0],d=coeff[j+1][1];
   I e=32*(c-a),f=3*e-2*b-d,g=b+d-2*e;
   I v=a+(s-l)*(b+t*(f+t*g)),w=b+t*(2*f+3*t*g);
   if(first){x=v;m=w;first=false;}else{x=hull(x,v);m=hull(m,w);}
 }
 check(!first,"spline");return {x,m};
}
struct Pilot{
 int calls=0,leaves=0,centers=0,depth=0;
 Range m,d,T,offset;
 double minSl=10;
 double floor=1.01; // required expansion; run.cpp sets the value D_P of each band
 double startTime=double(clock())/CLOCKS_PER_SEC;
 void box(I o,I y,int n){
   check(n<=28,"regular depth");
   calls++;
   try{
    I x=curve(y).first+o;
    check((x-y).l>0&&field(sec(x,y,R))[2].h<-10,"source id");
    auto gp0=curve(y).second;
    check(gp0.l>(x.l<-.45?.9:.56)&&gp0.h<1.6,"input cone");
    auto h=solve(sec(x,y,R),false,0,1./64,true);
    double sg=y.h<-.80?-1:1;
    check((sg*(h.x[0]-h.x[1])).l>0&&field(h.x)[2].h< -10&&h.t.l>.5,"destination");
    I mu,exp;
    bool first=true;
    for(double a:{x.h<-.45?dn(.9):dn(.56),up(1.60)}){
      V D=h.D*V{a,1,0,0};
      check(D[1].l>floor,"expansion");
      I v=D[0]/D[1];
      double low=(sg*h.x[0]).l<-.45?.9:.56;
      check(v.l>low+.002&&v.h<1.598,"slope");
      if(first){mu=v;exp=D[1];first=false;}
      else{mu=hull(mu,v);exp=hull(exp,D[1]);}
    }
    auto [g,gp]=curve(sg*h.x[1]);
    I off=sg*h.x[0]-g;
    if(off.mag()>=.00147){
     centers++;
     I xc=curve(y.mid()).first+o.mid();
     auto center=solve(sec(xc,y.mid(),r0));
     off=sg*center.x[0]-curve(sg*center.x[1]).first;
     V A=h.D[0]-gp*h.D[1];
     off=off+sym((I(A[0].mag())*o.rad()+I((A[1]+A[0]*curve(y).second).mag())*y.rad()+I((A[2]+A[3]).mag())*(R-r0).mag()).h);
     check(off.mag()<.00147,"offset");
    }
    d.add(exp);m.add(mu);offset.add(off);T.add(h.t);
    minSl=min(minSl,mu.l-((sg*h.x[0]).l<-.45?.9:.56));
    leaves++;depth=max(n,depth);return;
   }catch(const runtime_error&err){
    if(n==28){cout<<"failed "<<err.what()<<" "<<o<<" "<<y<<endl;throw;}
   }
   if(o.rad()*.4>y.rad()){
    box(I(o.l,o.mid()),y,n+1);box(I(o.mid(),o.h),y,n+1);
   }else{
    box(o,I(y.l,y.mid()),n+1);box(o,I(y.mid(),y.h),n+1);
   }
 }
 void print(I y){
  cout<<"y "<<y<<" calls "<<calls<<" + "<<centers<<" leaves "<<leaves<<" depth "<<depth<<" slope "<<m.x<<" lower_margin "<<minSl<<" expansion "<<d.x<<" T "<<T.x<<" offset "<<offset.x<<" CPU "<<double(clock())/CLOCKS_PER_SEC-startTime<<endl;
 }
};
// A submersion cannot have an internal extremum on the exit triangle.
struct Boundary{
 int calls=0,leaves=0,centers=0;
 Range offset;
 void line(I t,int side,int n=0){
  check(n<25,"boundary depth");calls++;
  I f=rat(22,1000)*side;
  I z=side?t:I(6.5),v=side?f*t:t;
  try{
   auto h=solve(phys(1,v,z),true);
   auto [a,p]=curve(h.x[1]);
   I off=h.x[0]-a;
   if(off.mag()>=.00145){
    centers++;
    I B=1-(11+lam(r0))/10;
    I A=1+lam(r0)/10;
    auto c=solve({I(1)+v.mid(),A+B*v.mid(),z.mid(),r0},true);
    off=c.x[0]-curve(c.x[1]).first;
    V l=h.D[0]-p*h.D[1];
    I gv=l[0]+bm*l[1],gr=l[3]+l[1]*(1-v)/(2*lambda+11);
    off=off+sym((I(gv.mag())*v.rad()+I(l[2].mag())*z.rad()+I(gr.mag())*(R-r0).mag()).h);
   }
   if(off.mag()<.00145){offset.add(off);leaves++;return;}
  }catch(const runtime_error&err){if(n==24)throw;}
  line(I(t.l,t.mid()),side,n+1);line(I(t.mid(),t.h),side,n+1);
 }
 void run(){
  for(int s:{1,-1,0})line(s?I(0,6.5):sym(up(.143)),s);
  cout<<"exit boundary "<<calls<<" + "<<centers<<" leaves "<<leaves<<" offset "<<offset.x<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
};
