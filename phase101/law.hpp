// Independent finite volume experiment in y=x/delta, tau=t/delta.
#include <vector>
#include <fstream>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <stdexcept>
using namespace std;
struct U { double a,q; };
U operator+(U x,U y){return {x.a+y.a,x.q+y.q};}
U operator-(U x,U y){return {x.a-y.a,x.q-y.q};}
U operator*(double h,U x){return {h*x.a,h*x.q};}
struct Material {double k,b,e;};
double ramp(double t){
    t=clamp(t,0.,1.);
    return t*t*t*(10+t*(-15+6*t));
}
Material mat(double y,int path,Material l,Material r){
    double t=y+.5;
    double f=ramp(path==0?t:2*t-(path<0));
    double g=ramp(path==0?t:2*t-(path>0));
    // Codes 100..200: fraction of pressure drop before wall transition.
    if(path>=100){
        double beta=(path-100)*.01;
        f=ramp(2*t-.5);
        g=beta*ramp(4*t)+(1-beta)*ramp(4*t-3);
    }
    return {l.k+(r.k-l.k)*f,l.b+(r.b-l.b)*f,l.e+(r.e-l.e)*g};
}
struct Law {double pi,p,c;};
Law law(double a,Material m){
    if(!(a>0)){cerr<<a<<" "<<m.k<<endl;throw runtime_error("area");}
    double x=a/m.b,x2=x*x,x4=x2*x2,z=x4*x4*x2,w=1/(x*sqrt(x));
    return {a*m.k*(10./11*z-3*w),m.k*(z-w)+m.e,sqrt(m.k*(10*z+1.5*w))};
}
double mc(double a,double b){
    return a*b<=0?0:copysign(min({2*abs(a),2*abs(b),.5*abs(a+b)}),a);
}
