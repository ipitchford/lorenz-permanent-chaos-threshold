#include "sweep.cpp"
I ymin(I r){return -6.07-.61*(r-r0);}
I ymax(I r){return 4.81+.75*(r-r0);}
I umax(I r){return (.85/det)*(r-r0);}
void env(){
 cout<<setprecision(16);
 static_assert(numeric_limits<double>::is_iec559&&sizeof(double)==8);
 volatile double tiny=0x1p-1022;
 check(fegetround()==FE_TONEAREST&&tiny*.5>0&&dn(1.)<1.&&up(-1.)> -1.,"IEEE mode");
}
void run(int j,int end){
 I r=hull(rat(24058+j,1000),rat(24058+end,1000));
 cout<<"SLAB "<<j<<" "<<end<<" "<<r<<endl;
 Test a;
 for(int t:{1,0,2,3,4,5}){
   vector<I> bands;
   if(t==0)bands={I(ymin(r).l,-4),I(-4,-2),I(-2,a.left),I(a.right,0),I(0,3),I(3,ymax(r).h)};
   if(t==1)bands={I(a.left,a.right)};
   if(t==2||t==3||t==4)bands={I(0,10.9)};
   if(t==5)bands={I(10.9)};
   for(I y:bands){
    Test p;
    I o=t<2?sym(p.width):t==3||t==4?I(0):sym((I(.021)*10.9).h);
    p.box(t,y,o,r);
    cout<<"band "<<t<<" "<<y<<" ";p.print();
   }
 }
 rusage usage{};
 check(!getrusage(RUSAGE_SELF,&usage),"resources");
 cout<<"COVER "<<j<<" "<<end<<" CPU "<<cpu()-a.startcpu<<" peakRSS "<<usage.ru_maxrss<<endl;
}
#ifndef CAPS
int main(int argc,char **argv){
 try{
 env();
 check(argc==4,"bounds");
 int i=atoi(argv[1]),j=atoi(argv[2]),k=atoi(argv[3]);
 check(0<=i&&i<j&&j<=683&&k>0&&k<=100,"range");
 for(;i<j;i+=k)run(i,min(i+k,j));
 }catch(const exception&e){cerr<<"FAILED "<<e.what()<<endl;return 1;}
}
#endif
