// Read-only forecast. Include after law.hpp and codec.hpp.
namespace forecast {
struct I {
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double x,double y):l(x),h(y){}
};
I pad(double l,double h){
    double r=8*numeric_limits<double>::epsilon()*(1+max(abs(l),abs(h)));
    return {l-r,h+r};
}
I operator+(I a,I b){return pad(a.l+b.l,a.h+b.h);}
I operator-(I a,I b){return pad(a.l-b.h,a.h-b.l);}
I operator*(I a,I b){
    double v[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return pad(*min_element(v,v+4),*max_element(v,v+4));
}
I operator/(I a,I b){
    if(!(b.l>0))throw runtime_error("denominator");
    return a*pad(1/b.h,1/b.l);
}
I root(I x){
    if(!(x.l>0))throw runtime_error("root");
    return pad(sqrt(x.l),sqrt(x.h));
}
I mag(I x){return {max({0.,x.l,-x.h}),max(-x.l,x.h)};}
I limit(I a,I b){return pad(mc(a.l,b.l),mc(a.h,b.h));}
struct Z {I a,q;};
Z operator+(Z a,Z b){return {a.a+b.a,a.q+b.q};}
Z operator-(Z a,Z b){return {a.a-b.a,a.q-b.q};}
Z operator*(I x,Z b){return {x*b.a,x*b.q};}
struct Tube {I pi,c;};
Tube tube(I a,Material m){
    I x=a/m.b,y=x*x,z=y*y,d=z*z*y,w=1/(x*root(x));
    return {a*m.k*(I(10./11)*d-3*w),root(m.k*(10*d+1.5*w))};
}
I read(const Mixed& x,int i,bool center){
    if(i<3)return x.x[i];
    float y=x.y[i-3];
    double e=.5*max(double(nextafterf(y,INFINITY))-y,double(y)-nextafterf(y,-INFINITY));
    return I(center?x.sum/5:0)+pad(y-e,y+e);
}
I next(const Packet& A,const Packet& Q,bool center,U ghost,Material m,
       double t,double h,int T,double amp,double release){
    Mixed a=load<Mixed>(A),q=load<Mixed>(Q);
    Z u[7],v[5],sl[6]{},f[6];
    for(int j=0;j<7;j++)u[j]={read(a,j,center),read(q,j,center)};
    auto stage=[&](Z* x,int first,int last,double time,Z* out){
        double phase=fmod(time,T)/T;
        auto pulse=[](double y){return ramp(6*y)*ramp(6-6*y);};
        double dp=amp*pulse((phase-.1)/.25)-release*pulse((phase-.35)/.55);
        auto pressure=[&](int j){
            double r=ramp(j/8.);
            return -.4*((195-100)*.01*r)+dp*r;
        };
        for(int j=max(1,first-1);j<=last+1;j++){
            Z d=x[j]-x[j-1],e=x[j+1]-x[j];
            sl[j]={limit(d.a,e.a),limit(d.q,e.q)};
        }
        for(int j=first;j<=last+1;j++){
            Z l=j?x[j-1]+.5*sl[j-1]:Z{ghost.a,ghost.q},r=x[j]-.5*sl[j];
            auto L=tube(l.a,m),R=tube(r.a,m);
            I b=l.q/l.a,c=r.q/r.a,g=mag(b)+L.c,k=mag(c)+R.c;
            I speed{max(g.l,k.l),max(g.h,k.h)};
            f[j]=.5*(Z{l.q+r.q,l.q*b+r.q*c+L.pi+R.pi}-speed*(r-l));
        }
        for(int j=first;j<=last;j++){
            Z d=f[j]-f[j+1];
            d.q=d.q-x[j].a*(I(pressure(j+1))-pressure(j));
            out[j]=x[j]+I(32*h)*d;
        }
    };
    stage(u,0,4,t,v);
    Z w[3];stage(v,2,2,t+h,w);
    Z z=.5*(u[2]+w[2]);
    return z.q/z.a-tube(z.a,m).c;
}
}
