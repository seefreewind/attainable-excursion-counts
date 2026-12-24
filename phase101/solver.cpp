#include "law.hpp"
#include "codec.hpp"
#include <ctime>
#include <sstream>
int main() try {
    int n,T;char kind;double A,q,k,b,kr,br,amp,release;
    if(!(cin>>n>>kind>>A>>q>>k>>b>>kr>>br>>T>>amp>>release))return 2;
    int width,subticks;double cfl,tau;
    cin>>width>>subticks>>cfl>>tau;
    U left{A,q},right{.68368721,q};
    Material l{k,b,0},r{kr,br,-.4};
    vector<U> u(n),v(n),w(n),s(n),f(n+1),rhs(n);
    vector<double> wt(n/4),base(n+1),shape(n+1);
    vector<Material> m(n+1);
    for(int i=0;i<=n;i++){
        double y=double(i)/n-.5;
        m[i]=mat(y,195,l,r);base[i]=m[i].e;shape[i]=ramp(4*y+2);
        if(i<n)u[i]=y<0?left:right;
        if(i && i<=n/4)wt[i-1]=shape[i]-shape[i-1];
    }
    if(n!=32 || width!=8 || subticks!=1)return 3;
    bool full=kind=='F'||kind=='H';
    array<Packet,8> packet{};
    auto transfer=[&](){
        for(int j=0;j<4;j++){
            encode(packet[2*j],u.data()+8*j,&U::a,kind);
            encode(packet[2*j+1],u.data()+8*j,&U::q,kind);
        }
        for(int j=0;j<4;j++){
            decode(packet[2*j],u.data()+8*j,&U::a,kind);
            decode(packet[2*j+1],u.data()+8*j,&U::q,kind);
        }
    };
    auto signal=[&](){return u[2].q/u[2].a-law(u[2].a,l).c;};
    double prev=signal(),last=0,zero=-1;
    long double maxmass=0;
    cerr<<setprecision(17);
    long long limited=0,steps=0;
    double amin=min(A,right.a),t=0;
    auto check=[&](const vector<U>& a){
        for(auto z:a){
            if(!(z.a>0 && isfinite(z.a) && isfinite(z.q)))throw runtime_error("state");
            amin=min(amin,z.a);
        }
    };
    auto spatial=[&](const vector<U>& a,double time){
        double phase=fmod(time,T)/T;
        auto pulse=[](double y){return ramp(6*y)*ramp(6-6*y);};
        double dp=amp*pulse((phase-.1)/.25)-release*pulse((phase-.35)/.55);
        for(int i=0;i<=n;i++)m[i].e=base[i]+dp*shape[i];
        for(int i=1;i<n-1;i++){
            U d=a[i]-a[i-1],e=a[i+1]-a[i];
            s[i]={mc(d.a,e.a),mc(d.q,e.q)};
        }
        double speed=0;
        for(int i=0;i<=n;i++){
            U L=i?a[i-1]+.5*s[i-1]:left,R=i<n?a[i]-.5*s[i]:right;
            Law P=law(L.a,m[i]),Q=law(R.a,m[i]);
            double vl=L.q/L.a,vr=R.q/R.a,c=max(abs(vl)+P.c,abs(vr)+Q.c);
            speed=max(speed,c);
            f[i]=.5*(U{L.q+R.q,L.q*vl+R.q*vr+P.pi+Q.pi}-c*(R-L));
        }
        for(int i=0;i<n;i++){
            U z=f[i]-f[i+1];
            auto P=law(a[i].a,m[i]),Q=law(a[i].a,m[i+1]);
            z.q+=Q.pi-P.pi-a[i].a*(Q.p-P.p);
            rhs[i]=n*z;
        }
        return cfl/(n*speed);
    };
    ostringstream log;log<<setprecision(17)<<"t,V,I,M,U,inlet,outlet,minA,mass,steps,net,damping\n";
    long double net=0;
    double cpu=0;long double damping=0;
    for(int tick=1;tick<=30*T*subticks;tick++){
        double target=tick%subticks==0?(tick/subticks)*.1:tick*(.1/subticks);
        auto begin=clock();
        while(t<target){
            double dt=min(target-t,spatial(u,t)),balance=f[0].a-f[n].a;
            if(!(t+dt>t)||steps>3000000)throw runtime_error("step");
            for(int i=0;i<n;i++)v[i]=u[i]+dt*rhs[i];
            check(v);spatial(v,t+dt);
            net+=.5*dt*(balance+f[0].a-f[n].a);
            for(int i=0;i<n;i++)w[i]=v[i]+dt*rhs[i];
            check(w);
            for(int i=0;i<n;i++)u[i]=.5*(u[i]+w[i]);
            if(!full){transfer();check(u);}
            double now=signal();
            if(now==0){if(zero<0)zero=t+dt;}
            else{
                if(now*prev<0){
                    double root=zero>=0?zero:last-(t+dt-last)*prev/(now-prev);
                    cerr<<"E "<<root<<" "<<(now>0?1:-1)<<"\n";
                }
                zero=-1;prev=now;last=t+dt;
            }
            long double vol=0;
            for(auto z:u)vol+=z.a/n;
            maxmass=max(maxmass,abs(vol-.5L*(A+right.a)-net));
            t+=dt;steps++;
        }
        cpu+=double(clock()-begin)/CLOCKS_PER_SEC;
        if(tick%subticks)continue;
        spatial(u,t);double V=0,I=0,M=0,mean=0;
        for(int i=0;i<n;i++){
            V+=u[i].a/n;I+=u[i].q/n;
            if(i<n/4){M+=wt[i]*u[i].a;mean+=4*u[i].a/n;}
        }
        log<<t<<","<<V<<","<<I<<","<<M<<","<<mean<<","<<f[0].a<<","<<f[n].a<<","<<amin<<","<<V-.5*(A+right.a)-net<<","<<steps<<","<<net<<","<<damping<<"\n";
    }
    cout<<log.str();cerr<<"M "<<cpu<<" "<<double(maxmass)<<" "<<amin<<" "<<steps<<"\n";
} catch(exception& e){cerr<<e.what()<<"\n";return 1;}
