#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
struct Linear { double x[4],mean,slope; };
struct Mixed { double x[3],sum; float y[4]; };
struct Scaled { double x[3],sum,scale; int16_t y[4]; };
using Packet=array<unsigned char,48>;
static_assert(sizeof(Linear)==48 && sizeof(Mixed)==48 && sizeof(Scaled)==48);
static_assert(numeric_limits<float>::is_iec559 && numeric_limits<double>::is_iec559);
template<class T> void store(Packet& p,const T& v){memcpy(p.data(),&v,sizeof v);}
template<class T> T load(const Packet& p){T v;memcpy(&v,p.data(),sizeof v);return v;}
void encode(Packet& out,const U* u,double U::*field,char mode){
    double x[8];
    for(int j=0;j<8;j++)x[j]=u[j].*field;
    if(mode=='L'){
        Linear a{};
        for(int j=0;j<4;j++){
            a.x[j]=x[j];a.mean+=.25*x[j+4];a.slope+=(j-1.5)*x[j+4]/5;
        }
        store(out,a);return;
    }
    double sum=0;
    for(int j=3;j<8;j++)sum+=x[j];
    if(mode=='Q'){
        Scaled a{};a.sum=sum;copy_n(x,3,a.x);
        for(int j=3;j<8;j++)a.scale=max(a.scale,abs(x[j]-sum/5));
        for(int j=0;j<4;j++)a.y[j]=a.scale?lround((x[j+3]-sum/5)/a.scale*32767):0;
        store(out,a);
    }else{
        Mixed a{};a.sum=sum;copy_n(x,3,a.x);
        for(int j=0;j<4;j++)a.y[j]=float(x[j+3]-(mode=='C'?sum/5:0));
        store(out,a);
    }
}
void decode(const Packet& in,U* u,double U::*field,char mode){
    if(mode=='L'){
        auto a=load<Linear>(in);
        for(int j=0;j<4;j++){
            u[j].*field=a.x[j];u[j+4].*field=a.mean+(j-1.5)*a.slope;
        }
        return;
    }
    double total;
    if(mode=='Q'){
        auto a=load<Scaled>(in);total=a.sum;
        for(int j=0;j<3;j++)u[j].*field=a.x[j];
        for(int j=0;j<4;j++)u[j+3].*field=total/5+a.scale*(a.y[j]/32767.);
    }else{
        auto a=load<Mixed>(in);total=a.sum;
        for(int j=0;j<3;j++)u[j].*field=a.x[j];
        for(int j=0;j<4;j++)u[j+3].*field=(mode=='C'?total/5:0)+a.y[j];
    }
    double partial=0;
    for(int j=3;j<7;j++)partial+=u[j].*field;
    u[7].*field=total-partial;
}
