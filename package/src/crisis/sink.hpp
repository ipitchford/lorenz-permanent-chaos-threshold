#include "caps.hpp"
const I a0=root(b*(r0-1)),Q=a0-Y0,H0=(a0-X0)/Q;
const I slopeSink=rat(65,1000)/Q;
I sizeE(I t){return rat(7,100000)+rat(11,1000)*t;}
I centerH(I t){return H0-slopeSink*t;}
I sinkA(I r){return root(b*(r-1));}
Hit into(I t,I e,I a){
 focus=a;
 return solve({-centerH(t)-e,-1,0,Q*(1-t)});
}
void overlap(){
 I s=sym(.000099),u(dn(.0048),up(.0057));
 I da=sinkA(R)-a0;
 I t=(u-K*s-da)/Q;
 // h - H0 after cancelling a0-X0-H0 Q
 I e=((1-H0)*da-(1+H0*K)*s+(H0-M0)*u)/(Q*(1-t))+slopeSink*t;
 I D=.0048+I(-.00031,.00031);
 I next=I(-.00031,.00031)+I(1.019,1.039)*I(0,.00511);
 cout<<"overlap "<<t<<" e "<<e<<" allowed "<<sizeE(t)<<" next "<<next<<" boundary "<<D<<endl;
 check(next.h<.0057&&t.l>.0015&&e.mag()<sizeE(t).l,"overlap");
}
struct SinkStats{
 int calls=0,leaves=0;
 Range ratio,err,T;
 void band(I t,int n=0){
   calls++;
   check(n<24,"focus depth");
   try{
    auto h=into(t,sym(sizeE(t).h),sinkA(R)),c=into(t.mid(),0,sinkA(R));
    V ht=h.D*V{slopeSink,0,0,-Q},he=h.D*V{-1,0,0,0};
    I dd=1+c.x[1]+sym(t.rad())*ht[1]+sym(sizeE(t).h)*he[1];
    auto der=[&](V v,I dt){return (v[0]-h.x[0]/h.x[1]*v[1])/h.x[1]+slopeSink*(dt*(-h.x[1])+(1-t)*v[1]);};
    I E=c.x[0]/c.x[1]-centerH(t.mid()+(I(1)-t.mid())*(1+c.x[1]))+sym(t.rad())*der(ht,1)+sym(sizeE(t).h)*der(he,0);
    if(dd.l>.002*t.h&&dd.h<.08*t.l&&E.mag()<sizeE(t).l&&h.t.l>.5&&h.t.h<.9){
     ratio.add(dd/t);err.add(E/sizeE(t));T.add(h.t);leaves++;return;
    }
    if(n>=23)cout<<"failed band "<<t<<" dd "<<dd/t<<" err "<<E/sizeE(t)<<endl;
   }catch(const runtime_error&err){if(n>=23)throw;}
   band(I(t.l,t.mid()),n+1);band(I(t.mid(),t.h),n+1);
 }
 void run(){
   scaled=true;
   band(I(dn(.0015),1));
   scaled=false;
   cout<<"sink calls "<<calls<<" leaves "<<leaves<<" relative drift "<<ratio.x<<" relative error "<<err.x<<" time "<<T.x<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
};
