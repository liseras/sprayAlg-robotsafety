// 连续开枪的往复行。自动模式备选，保留经过检查的跨面关枪空移。
#pragma once
#include "new_geom.inl"
namespace newgeom {
inline bool buildRasterTurns(std::vector<Pt>& in, const Options& opt, ChordCheckFn check,
                             void* ctx, std::string* log, Stats* stats) {
    using namespace detail;
    auto reject = [&](const char* why) {
        stats->ok = false;
        stats->failNote = why;
        return false;
    };
    if (in.size() < 10 || opt.fanWidth <= 0) return reject("往复行不足");
    for (auto& p : in)
        if (p.speed != in.front().speed) return reject("非连续工艺");
    constexpr double pi = 3.141592653589793;
    struct Row { size_t a,b; Vec3 dir; double length; };
    std::vector<Row> lines, rows;
    double longest = 0;
    Vec3 mainDir{};
    for (size_t a = 0; a+1 < in.size();) {
        size_t b = a+1;
        Vec3 u = norm(pos(in[b])-pos(in[a]));
        while (b+1 < in.size() && dot(u,norm(pos(in[b+1])-pos(in[b]))) > 0.99985) ++b;
        auto delta = pos(in[b])-pos(in[a]);
        double L = len(delta);
        if (L > longest) { longest=L; mainDir=norm(delta); }
        lines.push_back({a,b,norm(delta),L});
        a=b;
    }
    // 取平行的喷涂行，允许首尾各有一条垂直的侧面行。短的横向连接段不是扫描行。
    for (const auto& l : lines) {
        if (l.length < std::max(4*opt.pstep,0.3*longest)) continue;
        if (std::fabs(dot(l.dir,mainDir)) > 0.98 || l.a==0 || l.b+1==in.size()) rows.push_back(l);
    }
    if (rows.size()<2 || rows.front().a!=0 || rows.back().b+1!=in.size())
        return reject("无法识别首末扫描行");
    std::vector<Piece> pieces;
    std::vector<std::pair<double,double>> centers;
    struct Blend { double start,end; Pt from,to; };
    std::vector<Blend> blends;
    // 仅跨面空移允许离开原中心线。两端喷涂收尾点锁定，关枪后直行至相切圆弧。
    struct Gap { double begin,end; size_t first,last; };
    std::vector<Gap> gaps;
    Vec3 cursor=pos(in.front());
    for (size_t k=1; k<rows.size(); ++k) {
        auto& a=rows[k-1]; auto& b=rows[k];
        Vec3 x=pos(in[a.b]), y=pos(in[b.a]);
        if(!in[a.a].spray || !in[a.b].spray || !in[b.a].spray || !in[b.b].spray)
            return reject("扫描行端点关枪");
        for(size_t i=a.a;i<=a.b;++i) if(!in[i].spray) return reject("扫描行内关枪");
        if(k+1==rows.size()) for(size_t i=b.a;i<=b.b;++i) if(!in[i].spray) return reject("末行内关枪");
        bool transfer=a.b+1<b.a && !in[a.b+1].spray;
        for(size_t i=a.b+1;i<b.a;++i) if((in[i].spray==0)!=transfer) return reject("多重开关枪");
        if(transfer && (in[a.b].face==in[b.a].face || dot(a.dir,b.dir)>-0.995))
            return reject("非平行换面空移");
        Piece arc;
        if (dot(a.dir,b.dir)<-0.995) {
            // 两行的中分方向作切线，按实测横向间距定半径，弯顶与原换行带对齐。
            Vec3 u=norm(a.dir-b.dir);
            double far=0;
            for (size_t j=a.b; j<=b.a; ++j) far=std::max(far,dot(pos(in[j])-x,u));
            double offset=dot(y-x,u);
            double radius=0.5*len(y-x-u*offset);
            if (radius<opt.pstep) return reject("相邻行过近");
            double trim = far-std::max(radius-opt.fanWidth*0.25,radius*0.65);
            if(transfer) {
                const double lead=std::max(3*opt.pstep,opt.fall+1.5*opt.pstep-pi*radius*0.5);
                trim=std::max(0.,offset)+lead;
            }
            Vec3 p=x+a.dir*(trim/dot(a.dir,u));
            Vec3 q=y+b.dir*((trim-offset)/dot(b.dir,u));
            Vec3 center=(p+q)*0.5;
            arc=makeArc(center,p-center,cross(p-center,u),len(p-center),pi);
        } else if (std::fabs(dot(a.dir,b.dir))<0.1 && in[a.a].face!=in[b.b].face) {
            // 相邻垂直面，若原路线在两切线交点外侧绕行，以外侧相切弧连接。
            Vec3 u=a.dir, v=b.dir, w=norm(cross(u,v));
            double h=dot(y-x,w);
            Vec3 origin=x+u*(dot(y-x,cross(v,w))/dot(u,cross(v,w)))+w*(0.5*h);
            double extent=0;
            for (size_t j=a.b; j<=b.a; ++j) extent=std::max(extent,dot(origin-pos(in[j]),v));
            if (extent<opt.fanWidth*0.5) return reject("垂直面无绕行空间");
            double radius=std::min(0.5*extent,opt.Rnom);
            Vec3 center=origin+(u-v)*(radius/(1+dot(u,v)));
            arc=makeArc(center,cross(w,u),w*(-1.0),radius,2*pi-std::acos(dot(u,v)));
        } else return reject("扫描行方向不匹配");
        Vec3 p=arc.eval(0), q=arc.eval(arc.len);
        if (dot(p-cursor,a.dir)<2*opt.pstep) return reject("相邻弯重叠");
        pieces.push_back(makeLine(cursor,p));
        double start=piecesLen(pieces);
        pieces.push_back(arc);
        centers.emplace_back(start+arc.len*0.5,1.0);
        blends.push_back({start,start+arc.len,in[a.a+(a.b-a.a)/2],in[b.a+(b.b-b.a)/2]});
        if(transfer) gaps.push_back({start-len(p-x),start+arc.len+len(q-y),a.b,b.a});
        cursor=q;
    }
    if (dot(pos(in.back())-cursor,rows.back().dir)<2*opt.pstep) return reject("末行过短");
    pieces.push_back(makeLine(cursor,pos(in.back())));
    // 以跨面关枪位置为端点，分别积分各工艺段的包络，避免锚点吸附把直线弦拉长。
    linkgeom::SampleOut samples;
    std::vector<double> bounds{0.0};
    for(const auto& g:gaps) {
        bounds.push_back(g.begin);
        bounds.push_back(g.end);
    }
    bounds.push_back(piecesLen(pieces));
    for(size_t run=1;run<bounds.size();++run) {
        const double from=bounds[run-1], to=bounds[run];
        std::vector<Piece> local;
        std::vector<std::pair<double,double>> turns;
        double base=0;
        for(const Piece& p:pieces) {
            double lo=std::max(0.,from-base), hi=std::min(p.len,to-base);
            if(hi-lo>1e-6) {
                if(p.kind==1) {
                    if(lo>1e-6 || hi<p.len-1e-6) return reject("开关位于弯内");
                    local.push_back(p);
                    turns.emplace_back(base+0.5*p.len-from,1.);
                } else local.push_back(makeLine(p.eval(lo),p.eval(hi)));
            }
            base+=p.len;
        }
        linkgeom::SampleOut part;
        if (!linkgeom::sampleEnvelope(local,turns,opt,part) || part.viol)
            return reject("工艺区间包络采样失败");
        for(size_t i=run==1?0:1;i<part.sv.size();++i) {
            samples.sv.push_back(from+part.sv[i]);
            samples.pv.push_back(part.pv[i]);
        }
    }

    // 时间等间隔。按点号平滑枪轴速度，避免直线/圆弧接头的姿态速度阶跃。
    std::vector<Vec3> axes(samples.sv.size(),axisOf(in.front()));
    size_t prev=0;
    for(size_t j=0;j<blends.size();++j) {
        const auto& b=blends[j];
        auto indexAt=[&](double s) {
            return size_t(std::lower_bound(samples.sv.begin(),samples.sv.end(),s)-samples.sv.begin());
        };
        size_t mid=indexAt(centers[j].first);
        size_t limit=j+1<blends.size()?indexAt(0.5*(centers[j].first+centers[j+1].first)):samples.sv.size()-1;
        Vec3 v=axisOf(b.to);
        if(j+1==blends.size()) v=axisOf(in.back());
        size_t width=std::min({mid-prev,limit-mid,size_t(std::ceil(0.5*(indexAt(b.end)-indexAt(b.start))+105.0/opt.pstep))});
        if(!width) return reject("过渡点数不足");
        std::fill(axes.begin()+prev,axes.begin()+mid-width,axes[prev]);
        for(size_t i=mid-width;i<=limit;++i) {
            double u=std::min(1.,double(i-(mid-width))/(2*width));
            axes[i]=slerpAxis(axes[prev],v,u*u*(3.-2.*u));
        }
        prev=limit;
    }
    std::vector<Pt> out;
    size_t k=0;
    for (size_t i=0;i<samples.sv.size();++i) {
        double s=samples.sv[i];
        while (k+1<blends.size() && s>blends[k].end) ++k;
        const Blend& b=blends[k];
        double t=std::clamp((s-b.start)/(b.end-b.start),0.,1.);
        Pt p=t<=0.5?b.from:b.to;
        if (t>0 && t<1 && b.from.face!=b.to.face) { p.kind=1; p.face=-1; }
        for(const auto& gap:gaps) {
            if(s>gap.begin+1e-6 && s<gap.end-1e-6) {p.spray=0;p.kind=0;p.face=-1;}
            if(std::fabs(s-gap.begin)<1e-6) p=in[gap.first];
            if(std::fabs(s-gap.end)<1e-6) p=in[gap.last];
        }
        Vec3 ax=axes[i];
        auto xyz=samples.pv[i];
        p.x=xyz.x; p.y=xyz.y; p.z=xyz.z;
        p.i=ax.x; p.j=ax.y; p.k=ax.z;
        if(i==0) p=in.front();
        if(i+1==samples.sv.size()) p=in.back();
        if(i>0) {
            if (len(pos(p)-pos(out.back()))<opt.minChord) return reject("弦过短");
            if (angleDeg(axisOf(out.back()),axisOf(p))>3) return reject("枪轴步过大");
            if (check && !check(out.back(),p,p.spray && out.back().spray,ctx)) return reject("换行净空不足");
            if (i>1 && pathTurn(out[i-2],out[i-1],p)>opt.sharpDeg) return reject("换行转角过大");
        }
        out.push_back(p);
    }
    double dev=0;
    for (auto& p : in) if(p.spray) dev=std::max(dev,minDistToPolyline(out,pos(p)));
    appendf(log,"[往复行] %zu 行，中心线最大偏离 %.3fmm\n",rows.size(),dev);
    if (dev>opt.fanWidth/2) return reject("换行超出半喷幅");
    stats->ok=true;
    stats->tailApplied=opt.tailDecel;
    in.swap(out);
    return true;
}
} // namespace newgeom
