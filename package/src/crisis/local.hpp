#include "cycle.hpp"
const I lambda=lam(R),mu=11+lambda,am=1+lambda/10,bm=1-mu/10,k=1/(am-bm);
V eig(V v){return {k*(v[1]-bm*v[0]),k*(am*v[0]-v[1]),v[2],v[3]};}
V phys(I u,I v,I z){return {u+v,am*u+bm*v,z,R};}
struct Range{
 I x;bool init=false;
 void add(I v){good(v);x=init?hull(x,v):v;init=true;}
};
struct EntryStats{
 Range u,v,z,aa,bb,cc,ds,dv,dz,left,right;
 void box(I x0,I y0,bool low,bool high){
   auto t=solve(sec(x0,y0,R),false,.375);
   V x=eig(t.x),F=eig(field(t.x));
   u.add(x[0]);v.add(x[1]);z.add(x[2]);
   if(low)left.add(x[0]);
   if(high)right.add(x[0]);
   for(double m:{dn(.56),up(1.60)}){
     V D=eig(t.D*V{m,1,0,0});
     I a=F[0]*D[2]-F[2]*D[0];
     aa.add(a);bb.add((F[1]*D[2]-F[2]*D[1])/a);cc.add((F[0]*D[1]-F[1]*D[0])/a);
     ds.add(D[0]);dv.add(D[1]/D[0]);dz.add(D[2]/D[0]);
   }
 }
 void run(){
  for(int i=-10;i<10;i++)for(int j=-8;j<8;j++){
    I x=rat(24363,10000)+hull(rat(i,250),rat(i+1,250));
    I y=rat(-80134336,100000000)+hull(rat(3*j,800),rat(3*(j+1),800));
    box(x,y,j==-8,j==7);
  }
  cout<<"entry 320 boxes\nu "<<u.x<<" v "<<v.x<<" z "<<z.x<<"\nleft "<<left.x<<" right "<<right.x<<"\nA "<<aa.x<<" B/A "<<bb.x<<" C/A "<<cc.x<<"\ndu "<<ds.x<<" dv/du "<<dv.x<<" dz/du "<<dz.x<<endl;
  check(u.x.mag()<.131&&v.x.mag()<.028&&z.x.l>8.4&&z.x.h<8.46,"entry");
  check(left.x.h<-.035&&right.x.l>.035,"ends");
  check(aa.x.l>78&&bb.x.mag()<.16&&cc.x.mag()<.04,"bivectors");
  check(ds.x.l>3&&dv.x.mag()<.2&&dz.x.mag()<.65,"vectors");
 }
};
struct ExitStats{
 int calls=0,leaves=0,depth=0;
 Range m,d,T;
 void box(I v,I z,int n){
   calls++;
   if(v.l>(rat(22,1000)*z.h).h||v.h<-(rat(22,1000)*z.h).h)return;
   check(n<30,"exit depth");
   try{
     Hit h=solve(phys(1,v,z),true);
     auto g=h.D*V{1,bm,0,0},f=h.D*V{0,0,1,0};
     I c=sym(up(.04));
     auto y=f+c*g;
     I slope=y[0]/y[1];
     // permit .56 if physical x >= -.45 on C
     if(h.t.l>.5&&field(h.x)[2].h< -10&&(h.x[0]-h.x[1]).l>0&&h.x[1].l> -6.125&&h.x[1].h<4.875&&y[1].l>.28&&slope.l>(h.x[0].l>-.44999?.56:.9)&&slope.h<1.6){
       m.add(slope);d.add(y[1]);T.add(h.t);
       leaves++;depth=max(n,depth);return;
     }
   }catch(const runtime_error&err){
    if(n>26)throw;
   }
   if(v.rad()*8>z.rad()){
    box(I(v.l,v.mid()),z,n+1);box(I(v.mid(),v.h),z,n+1);
   }else{
    box(v,I(z.l,z.mid()),n+1);box(v,I(z.mid(),z.h),n+1);
   }
 }
 void print(){
  cout<<"exit calls "<<calls<<" leaves "<<leaves<<" depth "<<depth<<" slope "<<m.x<<" derivative "<<d.x<<" T "<<T.x<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
};
