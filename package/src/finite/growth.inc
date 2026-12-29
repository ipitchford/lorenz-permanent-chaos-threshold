// Euclidean logarithmic norms of DX and -41/3 Id - DX^t.
// The symmetric part has yz entry zero. Certify strict positivity
// of the two final pivots and of the first Schur complement.
double major(V w,bool exterior){
 I e=exterior?-1:1, p=exterior?-rat(41,3):I(0);
 I a=p-10*e,d=p-e,f=p-b*e,g=(10+w[3]-w[2])*.5,h=w[1]*.5;
 int lo=0,hi=256;
 auto ok=[&](int n){
   I u=n*.25;
   return u.l>d.h&&u.l>f.h&&(u-a-g*g/(u-d)-h*h/(u-f)).l>0;
 };
 check(ok(hi),"growth limit");
 while(hi-lo>1){
   int m=(hi+lo)/2;
   if(ok(m))hi=m;else lo=m;
 }
 return hi*.25;
}
I norm(V v){I t=0;for(int i=0;i<3;i++)t=t+I(v[i].mag())*v[i].mag();return root(I(t.h)+I(1.e-90));}
I matbound(V w){
 return 25+I((w[3]-w[2]).mag())+2*I(w[0].mag())+I(w[1].mag());
}
struct Growth{
 I L=0,B=0;
 void add(V w,double h){L=L+h*major(w,false);B=B+h*major(w,true);}
};
I exponential(I x){
 check(x.h<80,"growth");I u=1/(1-x*0x1p-24);
 for(int j=0;j<24;j++)u=u*u;
 return u;
}
