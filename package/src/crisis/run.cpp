#include "sink.hpp"
#include <cfenv>
#include <limits>
#include <sys/resource.h>
int main(){
 try{
  cout<<setprecision(16);
  static_assert(numeric_limits<double>::is_iec559&&sizeof(double)==8);
  volatile double tiny=0x1p-1022;
  check(fegetround()==FE_TONEAREST&&tiny*.5>0&&dn(1.)<1.&&up(-1.)> -1.,"IEEE mode");
  cout<<"Taylor degree "<<N<<endl;
  crossing();caps();overlap();SinkStats sink;sink.run();
  I band(-.8313,-.7714);
  for(int j=0;j<16;j++){
    I y=rat(-80134336,100000000)+hull(rat(3*(j-8),800),rat(3*(j-7),800));
    auto [g,d]=curve(y);I x=g+sym(up(.0015));
    check(x.l>2.39631&&x.h<2.47629&&d.l>.56&&d.h<1.60&&field(sec(x,y,R))[2].h< -10,"join");
  }
  EntryStats entry;entry.run();
  ExitStats exits;
  for(int i=0;i<13;i++)exits.box(sym((rat(22,1000)*((i+1)*.5)).h),I(i*.5,(i+1)*.5),0);
  exits.print();
  Boundary a;a.run();
  const pair<I,double> bands[]={{I(-6.05,-4.),1.038},{I(-4.,-2.),1.071},{I(-2.,-1.),1.588},{I(-1.,-.90),4.097},{I(-.90,band.l),6.116},{I(band.h,-.70),6.025},{I(-.70,0.),1.958},{I(0.,3.),1.074},{I(3.,4.795),1.0102}};
  for(auto [J,least]:bands){
   Pilot p;
   p.floor=up(least);
   p.box(sym(up(.0015)),J,0);
   p.print(J);
  }
  rusage usage{};
  if(getrusage(RUSAGE_SELF,&usage)==0)cout<<"peak RSS (system units) "<<usage.ru_maxrss<<endl;
  cout<<"completed CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
 }catch(const exception&ex){cerr<<"CHECK FAILED: "<<ex.what()<<endl;return 1;}
}
