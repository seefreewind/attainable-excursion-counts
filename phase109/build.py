from pathlib import Path
exec(Path('../phase108/build.py').read_text())
s=read('tmp/predict.hpp')
s=s.replace('I next(','''struct Report { I endpoint,rate; };
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
Report next(''').replace('    auto stage=', '    Z inc[2];\n    auto stage=')
s=s.replace('            out[j]=','            if(j==2)inc[first/2]=I(32*h)*d;\n            out[j]=')
s=s.replace('    return z.q/z.a-tube(z.a,m).c;', '''
    // Quadratic control points U, (U+V)/2, Unew.
    Z mid=.5*(u[2]+v[2]);
    I A=hull(u[2].a,hull(mid.a,z.a)), Q=hull(u[2].q,hull(mid.q,z.q));
    I da=hull(inc[0].a,inc[1].a),dq=hull(inc[0].q,inc[1].q);
    I x=A/m.b,y=x*x,r=y*y,d=r*r*y,inv=1/(x*root(x));
    I cp=m.k*(100*d-2.25*inv)/(2*A*tube(A,m).c);
    return {z.q/z.a-tube(z.a,m).c,dq/A-(Q/(A*A)+cp)*da};
''')
Path('tmp/predict.hpp').write_text(s)
src=read('tmp/solver.cpp').replace('double rec[10]={start};','U origin=u[2],B=dt*rhs[2]; double rec[12]={start};')
src=src.replace('k<4;k++','k<2;k++').replace('-8-2*k','-10-2*k')
src=src.replace('rec[2+2*k]=box.l;rec[3+2*k]=box.h;', '''
                rec[2+4*k]=box.endpoint.l;rec[3+4*k]=box.endpoint.h;
                rec[4+4*k]=box.rate.l;rec[5+4*k]=box.rate.h;''')
src=src.replace('            rec[1]=now;', '''
            rec[1]=now;
            // Independent point checks via the realized stage states.
            rec[10]=INFINITY; rec[11]=-INFINITY;
            U C=dt*rhs[2];
            for(int j=0;j<=16;j++){
                double a=j/16.;
                U state=origin+(a-.5*a*a)*B+(.5*a*a)*C;
                U vel=(1-a)*B+a*C;
                double A=state.a, x=A/l.b;
                double cp=l.k*(100*pow(x,10)-2.25*pow(x,-1.5))/(2*A*law(A,l).c);
                double rate=(vel.q-state.q/A*vel.a)/A-cp*vel.a;
                if(!isfinite(rate))throw runtime_error("dense");
                rec[10]=min(rec[10],rate); rec[11]=max(rec[11],rate);
            }''')
Path('tmp/solver.cpp').write_text(src)
# Additional controls. Use the historical centred float decoder unchanged.
s=read('tmp/predict.hpp')
base=read('../phase107/predict.hpp')
decoder=base[base.index('I read('):base.index('I next(')]
s=s.replace('Report next(Short a,Short q,',decoder+'template<class Code> Report next(Code a,Code q,')
Path('tmp/predict.hpp').write_text(s)
src=src.replace('rec[12]', 'rec[20]').replace('rec[10]','rec[18]').replace('rec[11]','rec[19]').replace('k<2;k++','k<3;k++')
src=src.replace('            for(int i=0;i<n;i++)v[i]', '''
            Packet PA,PQ;
            encode(PA,u.data(),&U::a,'C');encode(PQ,u.data(),&U::q,'C');
            auto Cbox=forecast::next(load<Mixed>(PA),load<Mixed>(PQ),1.,left,l,t,dt,T,amp,release);
            rec[14]=Cbox.endpoint.l;rec[15]=Cbox.endpoint.h;
            rec[16]=Cbox.rate.l;rec[17]=Cbox.rate.h;
            for(int i=0;i<n;i++)v[i]''')
Path('tmp/solver.cpp').write_text(src)
