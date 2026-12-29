#define CAPS
#include "main.cpp"
// The exact rational 24.0579 is the origin of d. Everything else
// defining the family, apart from rational endpoints, is binary64.
I cut0(I r){return -.80134-.055*(r-r0);}
struct Ends {
 Range Htip,Htop,ty,ay,cuterr,shortJump,longY,edge;
 int leaves=0,nt=0;
 void top(I s,I r,int n=0){
  try{
   auto h=solve(coord(s,umax(r),r));
   auto p=pos(solve(coord(s.mid(),umax(r.mid()),r.mid())).x);
   I gs=su(h.D*ds)[1],gr=su(h.D*(dr+(.85/det)*du))[1]-.85/det;
   I d=p[1]-umax(r.mid())+sym((I(gs.mag())*s.rad()+I(gr.mag())*r.rad()).h);
   check(d.h< -1.e-6,"top");Htop.add(d);nt++;return;
  }catch(const runtime_error&e){
   if(n>=24){cout<<"failure "<<e.what()<<" s "<<s<<" r "<<r<<endl;throw;}
  }
  if(s.rad()>r.rad()){top(I(s.l,s.mid()),r,n+1);top(I(s.mid(),s.h),r,n+1);}
  else{top(s,I(r.l,r.mid()),n+1);top(s,I(r.mid(),r.h),n+1);}
 }
 void ends(I r,int n=0){
  I S;
  try{
   I at3=curve(3,r).x+sym(.004);
   check(pos(sec(at3,3,r))[1].h<-.5,"at 3");
   // Bound s for all intersections of the top line with the ribbon
   // by bracketing it in the offset coordinate.
   S=.078*(r-r0)+sym((.0045+.012*(r-r0)).h);
   for(int i:{-1,1}){
    auto w=coord(i<0?S.l:S.h,umax(r),r);
    check(w[1].l>4&&w[1].h<ymax(r).l,"top band");
    check((i*(w[0]-curve(w[1],r).x)).l>.004,"top sides");
   }
   auto m=tip(r.mid()),h=tip(r);
   V t=refl(m.q+(r-r.mid())*h.dq);
   auto a=m.A+(r-r.mid())*h.dA;
   V x=coord(a[0],a[1],r);
   I g=m.A[1]-umax(r.mid())+(r-r.mid())*(h.dA[1]-.85/det);
   check(t[1].l>ymin(r).h&&t[1].h< -6&&x[1].l>4&&x[1].h<ymax(r).l,"tip ends");
   check(g.h< -1.e-5,"tip gap");
   ty.add(t[1]);ay.add(x[1]);Htip.add(g);
   leaves++;
  }catch(const runtime_error&e){
   if(n>=24){cout<<"failure "<<e.what()<<" r "<<r<<" S "<<S<<endl;throw;}
   ends(I(r.l,r.mid()),n+1);ends(I(r.mid(),r.h),n+1);return;
  }
  top(S,r);
 }
 void sample(int type,int sign,I r,I o,int n=0){
   I y=type==0?(sign<0?I(-1.165):I(-.475)):
       type==1?cut0(r)+sign*.020:
       type==2?cut0(r)+sign*.085:
       (sign<0?I(-2.25):I(.61));
   I x=curve(y,r).x+o;
   try{
    if(type<2){
     auto w=solve(sec(x,y,r),false,.3125).x;
     I l=lam(r),a=1+l/10,b1=1-(11+l)/10,k=1/(a-b1);
     I u=k*(w[1]-b1*w[0]),v=k*(a*w[0]-w[1]);
     I d=sign*u-.6*I(v.mag());
     check(d.l>0,"exit sense");
     (type?cuterr:edge).add(d);
    }else{
     auto h=solve(sec(x,y,r));
     check((sign*(h.x[0]-h.x[1])).l>0,"side");
     if(type==2){
       I j=sign*h.x[1]+6.;
       check(j.l>1.8,"short jump");shortJump.add(j);
     }else{
       I z=sign*h.x[1];
       check(z.l>-.75,"long jump");longY.add(z);
     }
    }
    leaves++;return;
   }catch(const runtime_error&e){
    if(n>=24){cout<<"failure "<<e.what()<<" r "<<r<<" y "<<y<<" o "<<o<<endl;throw;}
   }
   if(o.rad()>r.rad()*.5){
     sample(type,sign,r,I(o.l,o.mid()),n+1);sample(type,sign,r,I(o.mid(),o.h),n+1);
   }else{
     sample(type,sign,I(r.l,r.mid()),o,n+1);sample(type,sign,I(r.mid(),r.h),o,n+1);
   }
 }
};
int main(int argc,char **argv){
 try{
  env();check(argc==3,"bounds");
  int i=atoi(argv[1]),j=atoi(argv[2]);
  check(0<=i&&i<j&&j<=683,"bounds");
  for(;i<j;i+=40){
   double t=cpu();int h=min(j,i+40);
   I r=hull(rat(24058+i,1000),rat(24058+h,1000));
   Ends p;p.ends(r);
   cout<<"cap "<<i<<" "<<h<<" tip "<<p.Htip.x<<" upper "<<p.Htop.x<<" T "<<p.ty.x<<" A "<<p.ay.x<<" leaves "<<p.leaves<<" "<<p.nt<<" CPU "<<cpu()-t<<endl;
   for(int k=0;k<4;k++)for(int s:{-1,1})p.sample(k,s,r,sym(.004));
   cout<<"TEST "<<i<<" "<<h<<" edge "<<p.edge.x<<" cut "<<p.cuterr.x<<" jump "<<p.shortJump.x<<" away "<<p.longY.x<<" leaves "<<p.leaves<<" CPU "<<cpu()-t<<endl;
  }
 }catch(const exception&e){cerr<<e.what()<<endl;return 1;}
}
