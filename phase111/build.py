from pathlib import Path
exec(Path('../phase109/build.py').read_text())
s=read('tmp/predict.hpp').replace('I endpoint,rate;', 'I endpoint,rate; Z B,C;').replace('cp)*da};','cp)*da,inc[0],inc[1]};')
Path('tmp/predict.hpp').write_text(s)
src=splice(src,'            const double start=','            for(int i=0;i<n;i++)v[i]', '''
            U origin=u[2],B=dt*rhs[2];
            double step=ldexp(1.,-atoi(argv[1]));
            auto pa=forecast::encode16(u.data(),&U::a,step);
            auto pq=forecast::encode16(u.data(),&U::q,step);
            auto box=forecast::next(pa,pq,step,left,l,t,dt,T,amp,release);
''')
src=splice(src,'            rec[1]=now;', '            stream.write', '''
            U C=dt*rhs[2];
            double rec[]={origin.a,origin.q,B.a,B.q,C.a,C.q,box.endpoint.l,box.endpoint.h,
                box.rate.l,box.rate.h,box.B.a.l,box.B.a.h,box.B.q.l,box.B.q.h,
                box.C.a.l,box.C.a.h,box.C.q.l,box.C.q.h,now};
''')
Path('tmp/solver.cpp').write_text(src)
Path('tmp/solver.cpp').write_text(src.replace('int main()', 'int main(int argc,char** argv)'))
