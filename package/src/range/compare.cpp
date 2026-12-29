#define CAPS
#include "main.cpp"
bool same(I a,I b){good(a);good(b);return a.l<=b.h&&b.l<=a.h;}
void eq(I a,I b){check(same(a,b),"disjoint enclosures");}
int main(){
 try{
 env();
 int n=0,wrong=0;
 for(I r:{rh,rat(244,10),rat(470,19),rat(24741,1000)}){
  auto compare=[&](V x,bool face,const Zono* z,double sg,V input){
   auto a=solve(x,face,0,1./64,true,z),b0=solve(x,face,0,3./256);
   eq(a.t,b0.t);
   check((sg*(a.x[0]-a.x[1])).l>0,"wrong side");
   for(int i=0;i<2;i++){
     eq(a.x[i],b0.x[i]);
     for(int j=0;j<4;j++)eq(a.D[i][j],b0.D[i][j]);
   }
   auto F=field(a.x);
   auto q=curve(sg*a.x[1],r), q0=curve(sg*b0.x[1],r);
   V w=(sg/F[2])*(a.W[1]+q.m*a.W[0]+(F[0]-q.m*F[1])*a.W[3]);
   I test=0;
   for(int i=0;i<4;i++)test=test+w[i]*input[i];
   V y=b0.D*input;
   I direct=sg*(y[0]-q0.m*y[1])-q0.g;
   eq(test-q.g,direct);
   if(!same(test+q.g,direct))wrong++;
   n++;
  };
  for(double y:{-6.,-4.,-1.165,-.475,.75,3.,4.79})for(double o:{-.004,0.,.004}){
   auto c=curve(y,r);
   compare(sec(c.x+o,y,r),false,nullptr,y<-.8?-1:1,V{c.g,0,1,1});
  }
  for(double z:{0.,2.,5.,8.,10.9})for(double k:{-.021,0.,.021}){
    I v=I(k)*z,l=lam(r),a=1+l/10,b1=1-(11+l)/10;
    V x={1+v,a+b1*v,z,r};
    double vc=v.mid(),rv=v.rad(),bm=b1.mid();
    I vb=I(bm)*rv;
    Zono source({1+I(vc),a+b1*vc+sym((vb.rad()+I(b1.rad())*rv).h),z,r});
    source.g.push_back({rv,vb.mid(),0,0});
    compare(x,true,&source,1,V{0,(1-v)/(2*l+11),0,1});
  }
 }
 check(wrong>0,"undetected sign control");
 cout<<"intersections "<<n<<" wrong signs rejected "<<wrong<<endl;
 }catch(const exception&e){cerr<<"FAILED "<<e.what()<<endl;return 1;}
}
