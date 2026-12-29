// Same-kernel consistency and negative tests, not an independent integrator.
#include "sink.hpp"
void agree(I a,I b){
 good(a);good(b);
 if(a.l>b.h||b.l>a.h){cerr<<"disjoint "<<a<<" "<<b<<endl;throw runtime_error("inconsistency");}
}
int main(){
 try{
 int n=0,j=0;
 for(I r:{rl,r0,rh}){
  for(double y:{-6.048,-4.2,-1.,-.8313,-.7714,.1,2.5,4.792}){
   for(double o:{-.0015,0.,.0015}){
    auto p=sec(curve(y).first+o,y,r);
    auto a=solve(p,false,0,1./64,true),d=solve(p,false,0,3./256);
    agree(a.t,d.t);
    for(int i=0;i<2;i++){
     agree(a.x[i],d.x[i]);
     for(int k=0;k<4;k++)agree(a.D[i][k],d.D[i][k]);
    }
    n++;
   }
  }
  for(double t:{.0016,.01,.3,.8,.99,.999}){
   for(double sign:{-1.,0.,1.}){
    I f=sinkA(r),q=Q*(I(1)-t),e=sizeE(t)*sign,h=centerH(t)+e;
    auto p=sec(f-q*h,f-q,r);
    auto d=solve(p);
    scaled=true;
    auto a=into(t,e,f);
    scaled=false;
    agree(a.t,d.t);
    for(int i=0;i<2;i++){
     agree(f+q*a.x[i],d.x[i]);
     agree(a.D[i][0],d.D[i][0]);
     agree(a.x[i]+q*a.D[i][3],-h*d.D[i][0]-d.D[i][1]);
    }
    j++;
   }
  }
 }
 cout<<"ordinary vs compound "<<n<<" points; ordinary vs normalized "<<j<<" points"<<endl;
 auto H=solve(sec(X0,Y0,r0));
 check((H.D[1][0]*.56+H.D[1][1]).h<1.021,"stronger expansion not refuted");
 auto low=tip(rl),high=tip(rh);
 check(low.A[1].h<0&&high.A[1].l>0,"bad origin test");
 cout<<"negative controls: 1.021 fails at the upper end extension, omitting graph motion reverses the coarse endpoint signs"<<endl;
 }catch(const exception&e){cerr<<e.what()<<endl;return 1;}
}
