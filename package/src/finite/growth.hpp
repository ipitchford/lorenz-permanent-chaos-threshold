#pragma once
#include <cmath>
#include <cstring>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <array>
#include <stdexcept>
#include <iostream>
#include <iomanip>
#include <ctime>
#include <vector>
using namespace std;
void check(bool c,const char *s){if(!c)throw runtime_error(s);}
double up(double a){
    uint64_t b;
    memcpy(&b,&a,8);
    if(a==0) return 0x1p-1074;
    if(!isfinite(a))throw runtime_error("nonfinite arithmetic");
    b+=a>0?1:-1; memcpy(&a,&b,8);
    return a;
}
double dn(double a){return -up(-a);}
struct I{
 double l,h;
 I(double x=0):l(x),h(x){}
 I(double a,double b):l(a),h(b){}
 double mid()const{return (l+h)*.5;}
 double mag()const{return max(-l,h);}
 double rad(double x)const{return up(max(x-l,h-x));}
 double rad()const{return rad(mid());}
};
ostream& operator<<(ostream&o,I a){return o<<'['<<a.l<<','<<a.h<<']';}
void good(I a){check(a.l<=a.h&&a.mag()<1e80,"invalid or overflow");}
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
I inter(I a,I b){return {max(a.l,b.l),min(a.h,b.h)};}
I sym(double d){return {-d,d};}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
 double x=a.l*b.l,y=a.h*b.h,z=a.l*b.h,w=a.h*b.l;
 return {dn(min(min(x,y),min(z,w))),up(max(max(x,y),max(z,w)))};
}
I operator/(I a,I b){
 check(b.l>0||b.h<0,"divisor");
 return a*I(dn(1/b.h),up(1/b.l));
}
I root(I a){check(a.l>0,"sqrt");return {dn(sqrt(a.l)),up(sqrt(a.h))};}
I rat(long long a,long long b){return I(double(a))/double(b);}
I dec(double a){return {dn(a),up(a)};}
using V=array<I,4>;
using M=array<V,4>;
ostream& operator<<(ostream&o,const V&v){for(auto x:v)o<<x<<' ';return o;}
ostream& operator<<(ostream&o,const M&m){for(auto v:m)o<<v<<'\n';return o;}
V operator+(const V&a,const V&b){V w;for(int i=0;i<4;i++)w[i]=a[i]+b[i];return w;}
V operator-(const V&a,const V&b){V w;for(int i=0;i<4;i++)w[i]=a[i]-b[i];return w;}
V operator*(I c,const V&a){V w;for(int i=0;i<4;i++)w[i]=c*a[i];return w;}
V operator*(const M&a,const V&b){V v;for(int i=0;i<4;i++)for(int j=0;j<4;j++)v[i]=v[i]+a[i][j]*b[j];return v;}
M operator*(const M&a,const M&b){M v;for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<4;k++)v[i][j]=v[i][j]+a[i][k]*b[k][j];return v;}
M eye(){M m;for(int i=0;i<4;i++)m[i][i]=1;return m;}
const I b=rat(8,3);
bool scaled=false;
I focus;
V field(const V&v){
 auto [x,y,z,r]=v;
 if(scaled)return {10*(y-x),x-y-(focus+r*x)*z,focus*(x+y)+r*x*y-b*z,0};
 return {10*(y-x),x*(r-z)-y,x*y-b*z,0};
}
// Derivatives of a product by convolution, including sensitivity to r.
struct J{
 I f; V d;
 J(I x=0):f(x){}
 J(I x,V v):f(x),d(v){}
};
J operator+(const J&a,const J&b){return {a.f+b.f,a.d+b.d};}
J operator-(const J&a,const J&b){return {a.f-b.f,a.d-b.d};}
J operator*(const J&a,const J&b){return {a.f*b.f,a.f*b.d+b.f*a.d};}
J operator*(I k,const J&a){return {k*a.f,k*a.d};}
using JV=array<J,4>;
JV idj(V x){JV j;for(int i=0;i<4;i++)j[i]={x[i],eye()[i]};return j;}
template<class T>using Vec=array<T,4>;
#ifdef RECHECK
constexpr int N=20;
#else
constexpr int N=12;
#endif
template<class T>using Series=array<Vec<T>,N+1>;
template<class T>void series(Series<T>&a,const Vec<T>&v,double h,int n){
 a[0]=v;
 for(int k=0;k<n;k++){
   T xz=scaled?a[k][0]*a[0][2]:a[k][0]*(a[0][3]-a[0][2]),xy=a[k][0]*a[0][1];
   for(int j=1;j<=k;j++){
    if(scaled)xz=xz+a[k-j][0]*a[j][2];else xz=xz-a[k-j][0]*a[j][2];
    xy=xy+a[k-j][0]*a[j][1];
   }
   if(scaled){
    xz=a[k][0]-focus*a[k][2]-a[0][3]*xz;
    xy=focus*(a[k][0]+a[k][1])+a[0][3]*xy;
   }
   I t=I(h)/(k+1);
   a[k+1]={ (10*t)*(a[k][1]-a[k][0]),t*(xz-a[k][1]),t*(xy-b*a[k][2]),T(I(0))};
 }
}
template<class T>Vec<T> eval(const Series<T>&a,I t){
 Vec<T>w=a[N];
 for(int k=N-1;k>=0;k--)for(int i=0;i<3;i++)w[i]=a[k][i]+t*w[i];
 w[3]=a[0][3];return w;
}
V vals(const JV&a){return {a[0].f,a[1].f,a[2].f,a[3].f};}
M deriv(const JV&a){return {a[0].d,a[1].d,a[2].d,a[3].d};}
// Shared generators. Each column has its own scalar, |scalar|<=1.
// New independent interval radii are appended after each step.
struct Zono{
 using Col=array<double,4>;
 Col c{};
 vector<Col> g;
 Zono(){}
 Zono(V v){
  for(int i=0;i<4;i++){c[i]=v[i].mid();Col e{};e[i]=v[i].rad(c[i]);g.push_back(e);}
 }
 V box()const{
  V w;
  for(auto &a:g)for(int i=0;i<4;i++)w[i].h=up(w[i].h+abs(a[i]));
  for(int i=0;i<4;i++){w[i]=I(c[i])+sym(w[i].h);good(w[i]);}
  return w;
 }
 V center()const{return {c[0],c[1],c[2],c[3]};}
 void step(const M&L,V y){ // y encloses new center, L encloses linear part
#ifdef RECHECK
  // Enclose each generator directly. No dot-product allowance used here.
  double e[4];
  for(int i=0;i<4;i++){c[i]=y[i].mid();e[i]=y[i].rad(c[i]);}
  for(auto &a:g){
    V b=L*V{a[0],a[1],a[2],a[3]};
    for(int i=0;i<4;i++){
       a[i]=b[i].mid();
       e[i]=up(e[i]+b[i].rad(a[i]));
    }
  }
  for(int i=0;i<4;i++){Col w{};w[i]=e[i];g.push_back(w);}
#else
  double A[4][4],E[4][4],s[4]={},e[4];
  for(int i=0;i<4;i++){
    c[i]=y[i].mid();e[i]=y[i].rad(c[i]);
    for(int j=0;j<4;j++){A[i][j]=L[i][j].mid();E[i][j]=L[i][j].rad(A[i][j]);}
  }
  for(auto &a:g){
   Col w{};
   for(int j=0;j<4;j++)s[j]=up(s[j]+abs(a[j]));
   for(int i=0;i<4;i++)for(int j=0;j<4;j++)w[i]+=A[i][j]*a[j];
   a=w;
  }
  for(int i=0;i<4;i++){
   for(int j=0;j<4;j++)
    e[i]=up(e[i]+up(s[j]*up(E[i][j]+up(abs(A[i][j])*0x1p-48))));
   Col a{};a[i]=up(e[i]+1e-290);g.push_back(a);
  }
#endif
 }
};
V cross(V a,V b){
 return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0],0};
}
M compound(const M&L,V F){
 V c[4];
 for(int j=0;j<4;j++)for(int i=0;i<4;i++)c[j][i]=L[i][j];
 V t[4]={cross(c[1],c[2]),cross(c[2],c[0]),cross(c[0],c[1]),cross(L*F,c[3])};
 M w;
 for(int j=0;j<4;j++)for(int i=0;i<3;i++)w[i][j]=t[j][i];
 w[3][3]=1;
 return w;
}
struct Flow{
 Zono x,v[4];
 double time=0;
 bool wedge;
 Flow(V a,bool use):x(a),wedge(use){
  for(int i=0;i<4;i++){
   V d=eye()[i];
   if(use){d=cross(field(a),d);if(i==3)d[3]=1;}
   v[i]=Zono(d);
  }
 }
 M mat()const{
   M D;for(int j=0;j<4;j++){
    auto w=v[j].box();for(int i=0;i<4;i++)D[i][j]=w[i];
   }return D;
 }
};
struct Step{
 double h;
 Series<J> a; Series<I> p;
 V tube;
 Step(const Flow&o,double size){
  auto w=o.x.box();
  h=size;
#ifdef RECHECK
  h=min(h,3./256);
#endif
  for(;;h*=.5){
   check(h>=0x1p-14,"step too small");
   tube=w;
   bool ok=false;
   for(int n=0;n<10;n++){
     V z=w+I(0,h)*field(tube);ok=true;
     for(int i=0;i<3;i++){
       if(z[i].l<=tube[i].l||z[i].h>=tube[i].h)ok=false;
       tube[i]=hull(z[i],tube[i])+sym(up(z[i].rad()*.15+1e-13));
     }
     if(ok)break;
   }
   if(!ok)continue;
   // The successful inclusion is in the pre-inflation box.
   double L=max({20.,((tube[3]-tube[2]).mag()+I(1)+2*I(tube[0].mag())).h,
               (I(tube[0].mag())+I(tube[1].mag())+b).h});
   if(scaled){
     auto [x,y,z,q]=tube;
     L=max({20.,(I((1-q*z).mag())+1+I((focus+q*x).mag())+I((x*z).mag())).h,
        (I((focus+q*y).mag())+I((focus+q*x).mag())+b+I((x*y).mag())).h});
   }
   if(h*L<=2)break;
  }
  Series<J> rem;
  series(rem,idj(tube),h,N);
  series(a,idj(w),h,N-1);
  series(p,o.x.center(),h,N-1);
  for(int i=0;i<3;i++){
    p[N][i]=rem[N][i].f;
    a[N][i]=rem[N][i];
    double m=0;for(auto d:a[N][i].d)m=up(m+d.mag());
    a[N][i].d.fill(sym(up(8*m))); // exp(2)<8
    good(p[N][i]);good(a[N][i].d[0]);
  }
 }
 void advance(Flow&o){
  M L=deriv(eval(a,1));
  auto center=eval(p,1);
  if(o.wedge){auto W=compound(L,field(o.x.box()));o.x.step(L,center);L=W;}else o.x.step(L,center);
  for(auto &j:o.v)j.step(L,L*j.center());
  o.time+=h;
 }
};
#include "growth.inc"
struct Hit{V x;M D;I t;M W{}; Growth growth{};};
I height(V x){return scaled?x[2]:x[2]-x[3]+1;}
Hit solve(V ini,bool launch=false,double end=0,double size=1./64,bool wedge=false,const Zono* initial=nullptr){
 Flow o(ini,wedge);if(initial)o.x=*initial;check(!wedge||(!scaled&&end==0),"wedge fixed time");
 Hit H; Growth growth;
 bool have=false,rose=false;
 int orient=0;
 while(o.time<(end>0?end:8)){
    Step s(o,end>0?min(size,end-o.time):size);
    growth.add(s.tube,s.h);
    if(end>0){
      if(o.time==0)check(field(s.tube)[2].h<0,"initial orientation");
      else check(height(s.tube).h<0,"intervening hit");
    }
    if(end==0 && height(s.tube).l<=0&&height(s.tube).h>=0){
      // All zeros covered. Apart from the initial hit, a downward
      // zero is accepted only after a certified positive step end.
      for(int j=0;j<4;j++){
        I t(.25*j,.25*(j+1));
        V w=vals(eval(s.a,t));
        I z=height(w);
        if(z.l>0||z.h<0)continue;
        I f=field(w)[2];check(f.l>0||f.h<0,"ambiguous section");
        if(f.l>0){check(!have,"rise while at event");orient=1;continue;}
        if(!rose){
          check(!launch&&orient<=0&&o.time==0&&j==0,"early negative crossing");
          orient=-1;continue;
        }
        for(int k=0;k<6;k++){
          I m=t.mid();
          I u=m-height(vals(eval(s.a,m)))/(s.h*f);
          t=inter(t,u);
          if(t.l>t.h)break;
          f=field(vals(eval(s.a,t)))[2];check(f.h<0,"lost orientation");
        }
        if(t.l>t.h)continue;
        auto y=eval(s.a,t);
        V x=vals(y),F=field(x);
        M D,W{};
        if(wedge){
          W=compound(deriv(y),field(o.x.box()))*o.mat();
          for(int k=0;k<4;k++){
            D[0][k]=(W[1][k]+F[0]*W[3][k])/F[2];
            D[1][k]=(F[1]*W[3][k]-W[0][k])/F[2];
          }
          D[3]=W[3];
        }else{
        D=deriv(y)*o.mat();
        for(int i=0;i<2;i++)for(int k=0;k<4;k++)
          D[i][k]=D[i][k]-(F[i]/F[2])*(D[2][k]-(scaled?I(0):D[3][k]));
        }
        D[2]=scaled?V{}:D[3];x[2]=scaled?I(0):ini[3]-1;x[3]=ini[3];
        I et=o.time+s.h*t;
        if(!have){H={x,D,et,W};have=true;}
        else{
          H.t=hull(H.t,et);
          for(int i=0;i<4;i++){
           H.x[i]=hull(H.x[i],x[i]);
           for(int k=0;k<4;k++){H.D[i][k]=hull(H.D[i][k],D[i][k]);H.W[i][k]=hull(H.W[i][k],W[i][k]);}
          }
        }
      }
    }
    s.advance(o);
    I z=height(o.x.box());
    if(end==0&&z.l>0)rose=true;
    if(end==0&&have&&z.h<0){H.growth=growth;return H;}
 }
 check(end>0&&end==o.time,"no hit");return {o.x.box(),o.mat(),end,{},growth};
}
