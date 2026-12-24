from pathlib import Path
src=Path('../phase101/solver.cpp').read_text()
def before(anchor,code):
    global src
    assert src.count(anchor)==1
    src=src.replace(anchor,code+'\n'+anchor)
before('int main()', '#include "predict.hpp"')
before('    int width', '    if(kind!=\'F\')return 4; ofstream stream("steps.bin",ios::binary);')
before('            for(int i=0;i<n;i++)v[i]', '''
            const double start=signal();
            auto predict=[&](char mode){
                Packet pa,pq;
                encode(pa,u.data(),&U::a,mode);
                encode(pq,u.data(),&U::q,mode);
                return forecast::next(pa,pq,mode=='C',left,l,t,dt,T,amp,release);
            };
            auto C=predict('C'),P=predict('P');
            U one=u[2]+dt*rhs[2];
            double euler=one.q/one.a-law(one.a,l).c;''')
before('            if(now==0)', '''
            double rec[]={t,t+dt,start,now,euler,C.l,C.h,P.l,P.h};
            stream.write(reinterpret_cast<char*>(rec),sizeof rec);
            if(!stream)throw runtime_error("write");''')
Path('tmp/solver.cpp').write_text(src)
