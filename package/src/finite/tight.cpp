#include "one.hpp"
#include "../crisis/spline.h"
#include <cfenv>
#include <limits>
#include <sys/resource.h>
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
struct Stats{
 int leaves=0,calls=0;
 double logL=0,logB=0,slope=0,cap=0,var=0;
 void test(const Hit&h,V ini,I length,I d,I sensitivity,bool enter=false){
   I L=exponential(h.growth.L),B=exponential(h.growth.B);
   I v=L*length,W=norm(field(ini))*length;
   I E=B*(matbound(ini)*length*length + 2*h.t*v*W);
   I G=E;
   if(!enter){
     V F=field(h.x);
     I q=-F[2];check(q.l>10,"flux");
     I end=matbound(h.x);
     G=E/(d*d*q)+v/(d*q)*(end+14)*2*norm(F)/q+2*end/q;
   }
   good(G);good(sensitivity);
   logL=max(logL,h.growth.L.h);logB=max(logB,h.growth.B.h);
   var=max(var,G.h);slope=max(slope,sensitivity.mag());cap=max(cap,d.h);
 }
 void reg(I y,I o,int n=0){
   calls++;
   try{
     auto w=sec(curve(y).first+o,y,R);
     auto h=solve(w,false,0,1./64,true);
     V v=h.D*V{I(w[0].h<-.45?dn(.90):dn(.56),up(1.6)),1,0,0};
     // Linear hull on endpoint slopes reduces interval widening.
     v[1]=hull((h.D*V{w[0].h<-.45?dn(.90):dn(.56),1,0,0})[1],(h.D*V{up(1.6),1,0,0})[1]);
     check(v[1].l>1&&h.D[1][0].mag()<.42*v[1].l&&y.rad()<.01&&o.rad()<.002,"d regular");
     test(h,w,1.89,v[1],h.D[1][0]/v[1]);
     leaves++;return;
   }catch(const runtime_error&e){
    if(n>=28){cout<<e.what()<<" "<<y<<" "<<o<<endl;throw;}
   }
   if(y.rad()>.01||y.rad()>o.rad()*.32){
     reg(I(y.l,y.mid()),o,n+1);reg(I(y.mid(),y.h),o,n+1);
   }else{
     reg(y,I(o.l,o.mid()),n+1);reg(y,I(o.mid(),o.h),n+1);
   }
 }
 void face(I z,I v,int n=0){
   if(v.l>(rat(22,1000)*z).h||v.h<-(rat(22,1000)*z).h)return;
   calls++;
   try{
     I l=lam(R),a=1+l/10,b1=1-(11+l)/10;
     V w={1+v,a+b1*v,z,R};
     double vc=v.mid(),b0=b1.mid(),rv=v.rad();
     I vb=I(b0)*rv;
     Zono input({1+I(vc),a+b1*vc+sym((vb.rad()+I(b1.rad())*rv).h),z,R});
     input.g.push_back({rv,vb.mid(),0,0});
     auto h=solve(w,true,0,1./64,true,&input);
     V g=h.D*V{1,b1,0,0},f=h.D*V{0,0,1,0};
     I d=f[1]+sym(up(.04))*g[1];
     check(d.l>.29&&g[1].mag()<.5*d.l,"d face");
     test(h,w,1.01,d,g[1]/d);
     leaves++;return;
   }catch(const runtime_error&e){if(n>=27){cout<<e.what()<<" "<<z<<" "<<v<<endl;throw;}}
   if(z.rad()>v.rad()*1.5){
     face(I(z.l,z.mid()),v,n+1);face(I(z.mid(),z.h),v,n+1);
   }else{
     face(z,I(v.l,v.mid()),n+1);face(z,I(v.mid(),v.h),n+1);
   }
 }
 void print(){
  cout<<"leaves "<<leaves<<" calls "<<calls<<" sup L,B "<<logL<<" "<<logB<<" sensitivity "<<slope<<" Dmax "<<cap<<" bound "<<var<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
};
int main(){
 try{
   cout<<setprecision(16);
   static_assert(numeric_limits<double>::is_iec559&&sizeof(double)==8);
   volatile double tiny=0x1p-1022;
   check(fegetround()==FE_TONEAREST&&tiny*.5>0&&dn(1.)<1.&&up(-1.)> -1.,"IEEE mode");
   Stats ent;
   for(int i=-10;i<10;i++)for(int j=-8;j<8;j++){
    I x=rat(24363,10000)+hull(rat(i,250),rat(i+1,250));
    I y=rat(-80134336,100000000)+hull(rat(3*j,800),rat(3*(j+1),800));
    V w=sec(x,y,R);auto h=solve(w,false,.375);
    ent.test(h,w,1.89,1,0,true);ent.leaves++;
   }
   cout<<"entry ";ent.print();
   check(ent.var<5260,"entry bound");
   Stats f;f.face(I(0,6.5),sym(up(.143)));cout<<"face ";f.print();
   check(f.var<11121&&f.slope<.37,"face bound");
   const pair<I,double> bands[]={{I(-6.05,-4.),265},{I(-4.,-2.),1140},{I(-2.,-1.),11752},{I(-1.,-.9),24619},{I(-.9,-.8313),73609},{I(-.7714,-.7),73723},{I(-.7,0.),23146},{I(0.,3.),1845},{I(3.,4.795),179}};
   for(auto [y,G]:bands){
    Stats p;p.reg(y,sym(up(.0015)));cout<<"regular "<<y<<" ";p.print();
    check(p.var<G&&p.slope<.42&&p.cap<36,"density bound");
   }
   double curvature=0;
   for(int i=0;i<352;i++){
     I a=coeff[i][0],b1=coeff[i][1],c=coeff[i+1][0],d=coeff[i+1][1];
     I e=32*(c-a),f1=3*e-2*b1-d,h=b1+d-2*e;
     curvature=max(curvature,(32*(2*f1+I(0,6)*h)).mag());
   }
   check(curvature<1,"curvature");
   cout<<"curvature "<<curvature<<" done"<<endl;
 }catch(const exception&e){cerr<<"FAILED "<<e.what()<<endl;return 1;}
}
