#include "tools.hpp"
#include <cfenv>
#include <limits>
int main(){
 try{
  cout<<setprecision(16);
  static_assert(numeric_limits<double>::is_iec559&&sizeof(double)==8);
  volatile double tiny=0x1p-1022;
  check(fegetround()==FE_TONEAREST&&tiny*.5>0&&dn(1.)<1.&&up(-1.)> -1.,"IEEE mode");
  for(I r:{rat(24741,1000),I(25),I(26),I(27),I(28)}){
   auto h=tip(r);
   V a=coord(h.A[0],h.A[1],r);
   auto k=solve(a);
   V D=k.D*V{.545,1,0,0};
   auto g=solve({1,1+lam(r)/10,0,r},true);
   V v=g.D*V{0,0,1,0};
   cout<<"r "<<r<<" Ty "<<-h.q[1]<<" Ay "<<a[1]<<" return at A slope "<<D[0]/D[1]<<" d "<<D[1]<<" exit vertex slope "<<v[0]/v[1]<<" out y "<<g.x[1]<<endl;
   if(r.l==28)check((D[0]/D[1]).h<.545||(v[0]/v[1]).l>2.4,"no obstruction");
  }
 }catch(const exception&e){cerr<<"FAILED "<<e.what()<<endl;return 1;}
}
