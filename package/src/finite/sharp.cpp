#include "../range/tools.hpp"
#include <cfenv>
#include <limits>
int main(){
 try{
 cout<<setprecision(16);
 static_assert(numeric_limits<double>::is_iec559&&sizeof(double)==8);
 volatile double tiny=0x1p-1022;
 check(fegetround()==FE_TONEAREST&&tiny*.5>0&&dn(1.)<1.&&up(-1.)> -1.,"IEEE mode");
 auto t=tip(rl);
 V z=t.A;
 I L(1.02774,1.03093);
 for(int i=0;i<=3;i++){
   cout<<"p "<<i<<" "<<z[0]<<" "<<z[1]<<endl;
   check(z[0].mag()<.00075&&z[1].mag()<.00045,"chart");
   if(i<3)z=pos(solve(coord(z[0],z[1],rl)).x);
 }
 auto res=pos(solve(coord(z[0],z[1],rl)).x)-z;
 I gap=(res[1]-sym(up(.001))*res[0])/((L-1)*L*L*L);
 cout<<"D "<<gap<<endl;
 check(gap.l>up(.0001629)&&gap.h<dn(.0001834),"gap");
 I l=lam(rl),a=1+l/10,b1=1-(11+l)/10,k=1/(a-b1);
 // At w=1 the series launch is very close to u=1.
 auto launch=start(rl).first;
 I u=k*(launch[1]-b1*launch[0]),v=k*(a*launch[0]-launch[1]);
 cout<<"launch "<<u<<" "<<v<<" "<<launch[2]<<endl;
 check(u.l>up(.99874)&&u.h<dn(.99876)&&v.l>0&&v.h<dn(.0022)&&launch[2].l>up(.08605)&&launch[2].h<dn(.08606),"launch");
 I Z(.080,.095),V0=sym(.0022);
 auto h=solve({1+V0,a+b1*V0,Z,rl},true,0,1./64,true);
 auto g=h.D*V{1,b1,0,0},f=h.D*V{0,0,1,0};
 V w=f+sym(up(.04))*g;
 cout<<"tip area slope "<<w[0]/w[1]<<" derivative "<<w[1]<<endl;
 check(w[1].l>up(.344)&&w[1].h<dn(.385),"derivative at the tip");
 auto bnd=solve(t.q+V{sym(.0004),sym(.00025),0,0});
 V gr=su(bnd.D*V{w[0]/w[1],1,0,0});
 I cap=gr[1]+sym(.01)*gr[0];
 cout<<"cap gradient "<<cap<<endl;
 check(cap.l>up(1.214)&&cap.h<dn(1.316),"cap gradient");
 }catch(const exception&e){cerr<<"FAILED "<<e.what()<<endl;return 1;}
}
