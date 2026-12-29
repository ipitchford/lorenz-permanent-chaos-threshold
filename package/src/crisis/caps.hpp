#include "regular.hpp"
void caps(){
 I s=sym(.002),u=sym(.005),slope=sym(.01);
 auto H=solve(coord(s,u,R));
 auto a=su(H.D*ds),c=su(H.D*du),d=su(H.D*dr);
 auto center=pos(solve(coord(0,0,r0)).x);
 V image=center+s*a+u*c+(R-r0)*d;
 I outside=center[1]+s*a[1]+(R-r0)*d[1];
 I L=c[1]-slope*c[0];
 I m=(slope*a[0]-a[1])/L;
 cout<<"wide S "<<image[0]<<" U other "<<outside<<" normal "<<L<<" m "<<m<<" radial dS "<<a[0]+slope*c[0]<<endl;
 check(image[0].mag()<.00075&&(outside+(c[1]-1)*u.h).l>0&&(outside-(c[1]-1)*u.h).h<0,"wide sides");
 check(image[0].mag()<.000099&&L.l>1.019&&L.h<1.039&&m.mag()<slope.h,"wide transform");
 I g=sym(.00031); // narrow graph at 0 and wide slope
 for(int side:{1,-1}){
   I y=side==1?I(4.791,4.795):I(-6.05,-6.046);
   I off=sym(up(.0015));
   auto cap=[&](I y){
     V w=sec(curve(y).first+off,y,R);
     V point=sec(curve(y.mid()).first,y.mid(),r0);
     V p=pos(point); M D=eye();
     if(side==-1){
       point=refl(point);
       w=refl(w);
       p=pos(solve(point).x);
       D=solve(w).D;
     }
     V ax=su(D*V{1,0,0,0}),ay=su(D*V{0,1,0,0}),ar=su(D*dr);
     V bound=p+off*ax+sym(y.rad())*(ay+curve(y).second*ax)+(R-r0)*ar;
     V v=ay+I(dn(.56),up(1.60))*ax;
     I norm=v[1]-slope*v[0];
     cout<<"side "<<side<<" y "<<y<<" s,u "<<bound[0]<<" "<<bound[1]<<" grad "<<norm<<endl;
     check(norm.l>0,"caps transversality");
     subset(bound[0],s);subset(bound[1],u);
     return side*(g-bound[1]);
   };
   cap(y);
   check(cap(y.l).l>0&&cap(y.h).h<0,"cap sides");
 }
}
