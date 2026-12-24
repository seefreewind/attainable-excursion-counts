from pathlib import Path
def read(path):return Path(path).read_text()
def splice(s,a,b,code):
    i=s.index(a)
    return s[:i]+code+s[s.index(b,i):]
s=read('../phase107/predict.hpp')
s=splice(s,'I read(','I next(','''
struct Short {double x[3],sum; int16_t y[4];};
static_assert(sizeof(Short)==40);
Short encode16(const U* u,double U::*field,double step){
    Short z{};
    for(int j=0;j<3;j++)z.x[j]=u[j].*field;
    for(int j=3;j<8;j++)z.sum+=u[j].*field;
    for(int j=0;j<4;j++){
        long v=lround((u[3+j].*field-z.sum/5)/step);
        if(v<-32768 || v>32767)throw runtime_error("overflow");
        z.y[j]=v;
    }
    return z;
}
I read(const Short& z,int j,double step){
    if(j<3)return z.x[j];
    double y=z.y[j-3]*step;
    return I(z.sum/5)+pad(y-step/2,y+step/2);
}
''')
s=splice(s,'I next(','U ghost','I next(Short a,Short q,double step,')
s=splice(s,'    Mixed a=','    Z u[7]','').replace(',center)',',step)')
Path('tmp/predict.hpp').write_text(s)
exec(read('../phase107/build.py'))
src=splice(src,'            auto predict=', '            for(int i=0;i<n;i++)v[i]', '''
            double rec[10]={start};
            for(int k=0;k<4;k++){
                double step=ldexp(1.,-8-2*k);
                auto pa=forecast::encode16(u.data(),&U::a,step);
                auto pq=forecast::encode16(u.data(),&U::q,step);
                auto box=forecast::next(pa,pq,step,left,l,t,dt,T,amp,release);
                rec[2+2*k]=box.l;rec[3+2*k]=box.h;
            }
''')
src=splice(src,'            double rec[]={','            stream.write','            rec[1]=now;\n')
Path('tmp/solver.cpp').write_text(src)
d=read('../phase106/direction.py')
Path('tmp/queue108.py').write_text('import numpy as np\n'+d[d.index('def ranges'):d.index('def ramp_check')])
