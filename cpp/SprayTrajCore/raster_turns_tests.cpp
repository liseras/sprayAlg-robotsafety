// cl /std:c++17 /utf-8 /EHsc raster_turns_tests.cpp
#include "raster_turns.inl"
#include <iostream>
using namespace newgeom;

int main() {
    std::vector<Pt> p;
    auto add=[&](int x,int y){ p.push_back({double(x),double(y),0,0,0,-1,150,1,0,0}); };
    for(int x=0;x<=600;x+=20) add(x,0);
    for(int y=20;y<120;y+=20) add(600,y);
    for(int x=600;x>=0;x-=20) add(x,120);
    Options opt;
    opt.pstep=14; opt.gain=.55; opt.fall=130;
    int failed=0;
    auto require=[&](bool ok, const char* name) {
        std::cout<<(ok?"PASS ":"FAIL ")<<name<<"\n";
        if(!ok) ++failed;
    };
    auto run=[&](std::vector<Pt>& pts,ChordCheckFn check=nullptr){
        Stats st;
        std::string log;
        return buildRasterTurns(pts,opt,check,nullptr,&log,&st) && st.ok;
    };
    auto path=p;
    require(run(path) && path.front().x==0 && path.back().x==0 &&
        path.front().y==0 && path.back().y==120,"parallel rows retain endpoints");
    auto blocked=p;
    require(!run(blocked,[](const Pt&,const Pt&,bool,void*){return false;}) &&
        blocked.size()==p.size(),"clearance rejection without commit");
    auto mixed=p; mixed[4].speed=100;
    require(!run(mixed),"mixed speed rejected");
    auto hole=p; hole[10].spray=0;
    require(!run(hole),"no bridging shuttered row");
    auto change=p;
    for(int i=31;i<=35;++i) change[i].spray=0;
    for(size_t i=36;i<change.size();++i) change[i].face=1;
    bool ok=run(change);
    int transitions=0;
    for(size_t i=1;i<change.size();++i) if(change[i].spray!=change[i-1].spray){
        auto& q=change[i].spray?change[i]:change[i-1];
        ok=ok && std::abs(q.x-600)<1e-5 && std::abs(q.y-(transitions?120:0))<1e-5;
        ++transitions;
    }
    require(ok && transitions==2,"transfer keeps both gun anchors");
    return failed;
}
