// Sparse sufficient statistics. All matching is within an autosome.
// Context comes from the immediately adjacent GRCh38 reference bases in the Atlas.
#pragma once
#include <array>
#include <cmath>
#include <map>
#include <tuple>

namespace rankcells {
using RKey=tuple<int,int,int,int,string,string>; // cohort, k, rank, AF band, context, ALT
struct Cell {
    long n=0,high=0,splice_n=0,other_n=0,seen=0;
    double score=0,logf=0,unused=0,splice=0;
    void add(const Alt &x,double ph,double u,double sp,const vector<Alt>&other) {
        ++n;score+=ph;high+=(ph>=10);logf+=log2(x.f);unused+=u;
        if(isfinite(sp)){++splice_n;splice+=abs(sp);}
        // A shared report means "present in catalogue B at a shared position".
        // An unrepresented position or an invalid record never counts as a zero.
        if(!other.empty()){
            ++other_n;
            seen+=any_of(other.begin(),other.end(),[&](const Alt&v){return v.b==x.b;});
        }
    }
};
map<RKey,array<Cell,2>> rankstats;
// Within-position contrast at K=2, aggregated separately for the two possible
// orderings of each pair of bases. No site can occur in both orders.
using PairKey=tuple<int,int,int,string,string>; // source, geometric AF band, ratio band, triplet, sorted bases
struct Paired {
    long n=0,high=0,both_splice=0;
    double delta=0,splice=0,ratio=0;
};
map<PairKey,array<Paired,2>> pairs;
void pair_at_site(int c,const string&ctx,const vector<Alt>&x,const map<string,double>&avi,const map<string,double>&sp){
    const auto &l=x[0],&r=x[1]; double ratio=r.f/l.f;
    if(ratio<.5)return;
    const int order=l.b<r.b?0:1;
    int f=(int)floor(2.*(log2(l.f)+log2(r.f)));
    auto &v=pairs[{c,f,ratio>=.8?1:0,ctx,min(l.b,r.b)+max(l.b,r.b)}][order];
    ++v.n;v.ratio+=ratio;
    v.delta+=avi.at(r.b)-avi.at(l.b);
    v.high+=int(avi.at(r.b)>=10)-int(avi.at(l.b)>=10);
    if(sp.count(l.b)&&sp.count(r.b)){
        v.both_splice++;v.splice+=abs(sp.at(r.b))-abs(sp.at(l.b));
    }
}
using AKey=tuple<int,int,int,string,string>; // source, source AF band, threshold index, context, original base
struct Anchor {
    long total=0,any=0,both=0,one=0,pick=0;
    double diff=0,selected=0;
};
map<AKey,Anchor> anchorstats;
const vector<double> edges={.01,.05,.10,.20,.30,.40,.50,.60,.70,.80,.90,.95,.99};
const vector<double> limits={0.,.0001,.001};
bool tied(const vector<Alt>&v){
    for(size_t i=1;i<v.size();i++)if(v[i].f==v[i-1].f)return true;
    return false;
}
bool same_order(const vector<Alt>&a,const vector<Alt>&b){
    if(a.size()!=b.size()||a.empty()||tied(a)||tied(b))return false;
    for(size_t i=0;i<a.size();++i)if(a[i].b!=b[i].b)return false;
    return true;
}
void anchor(int c,const string&ctx,const vector<Alt>&x,const vector<Alt>&y,const map<string,double>&avi){
    if(x.size()!=1||y.empty())return;
    const auto &a=x[0];if(a.f<.01||a.f>=.99)return;
    int band=upper_bound(edges.begin(),edges.end(),a.f)-edges.begin()-1;
    double fa=0;map<string,double> candidates;
    for(auto &p:avi)if(p.first!=a.b)candidates[p.first]=0;
    for(auto&v:y)if(v.b==a.b)fa=v.f;else candidates.at(v.b)=v.f;
    if(fa<.0001)return;
    auto &l=*candidates.begin(),&r=*candidates.rbegin();
    const double s=avi.at(a.b),sl=avi.at(l.first),sr=avi.at(r.first);
    double range=max({s,sl,sr})-min({s,sl,sr});
    // Benefit of choosing lexicographically first candidate instead of second.
    double d=range>0?(abs(sr-s)-abs(sl-s))/range:0;
    for(size_t i=0;i<limits.size();++i){
        auto &h=anchorstats[{c,band,(int)i,ctx,a.b}];h.total++;
        bool left=l.second>0 && l.second>=limits[i],right=r.second>0 && r.second>=limits[i];
        h.any+=(left||right);h.both+=(left&&right);
        if(left!=right){
            ++h.one;h.pick+=left;h.diff+=d;h.selected+=(left?d:-d);
        }
    }
}
void observe(const string &chrom,const string&ctx,const vector<Alt>&g,const vector<Alt>&a,
             const map<string,double>&avi,const map<string,double>&sp){
    if(chrom=="chrX"||chrom=="chrY"||chrom=="chrM"||(g.empty()&&a.empty()))return;
    if(ctx.size()!=3||ctx.find_first_not_of("ACGT")!=string::npos){qc["rank_missing_flank"]++;return;}
    if(avi.size()!=3||any_of(avi.begin(),avi.end(),[](const auto&p){return !isfinite(p.second);})){
        qc["rank_incomplete_triad"]++;return;
    }
    const bool concordant=same_order(g,a);
    for(int c=0;c<2;c++){
        const vector<Alt> &x=c?a:g,&y=c?g:a;
        if(x.empty()||tied(x))continue;
        int k=x.size();
        double unused=0;
        if(k==2)for(const auto &v:avi)if(v.first!=x[0].b&&v.first!=x[1].b)unused=v.second;
        for(int j=0;j<k;j++){
            const auto &v=x[j];
            const int fine=(int)floor(4.*log2(v.f));
            auto &h=rankstats[{c,k,j+1,fine,ctx,v.b}];
            auto sk=sp.find(v.b);double sv=sk==sp.end()?NAN:sk->second;
            h[0].add(v,avi.at(v.b),unused,sv,y);
            if(concordant)h[1].add(v,avi.at(v.b),unused,sv,y);
        }
        if(k==2)pair_at_site(c,ctx,x,avi,sp);
        anchor(c,ctx,x,y,avi);
    }
}
void write_cells(const string &d,const string&chrom){
    ofstream out(d+"/rank_cells.tsv"),anc(d+"/anchor_cells.tsv");
    out<<"chrom\tcohort\tk\trank\tband\tcontext\talt\tshared_order\tn\tsum_score\thigh\tsum_log2af\tsum_unused\tsplice_n\tsum_splice\tother_n\tseen\n"<<setprecision(15);
    for(auto &row:rankstats){
        auto &[co,k,r,b,ctx,alt]=row.first;
        for(int j=0;j<2;j++){
            auto &s=row.second[j];if(!s.n)continue;
            out<<chrom<<'\t'<<(co?"allofus":"gnomad")<<'\t'<<k<<'\t'<<r<<'\t'<<b<<'\t'<<ctx<<'\t'<<alt<<'\t'<<j<<'\t'<<s.n<<'\t'<<s.score<<'\t'<<s.high<<'\t'<<s.logf<<'\t'<<s.unused<<'\t'<<s.splice_n<<'\t'<<s.splice<<'\t'<<s.other_n<<'\t'<<s.seen<<'\n';
        }
    }
    anc<<"chrom\tsource\tband\tcutoff\tcontext\tanchor\ttotal\tany_extra\tboth\tone\tpick\tdiff\tselected\n"<<setprecision(15);
    for(auto &row:anchorstats){
        auto &[co,b,i,ctx,alt]=row.first;auto &h=row.second;
        anc<<chrom<<'\t'<<(co?"allofus":"gnomad")<<'\t'<<b<<'\t'<<limits[i]<<'\t'<<ctx<<'\t'<<alt<<'\t'<<h.total<<'\t'<<h.any<<'\t'<<h.both<<'\t'<<h.one<<'\t'<<h.pick<<'\t'<<h.diff<<'\t'<<h.selected<<'\n';
    }
    ofstream within(d+"/same_cells.tsv");
    within<<"chrom\tcohort\tband\tratio_bin\tcontext\tbases\torder_idx\tn\tdelta\thigh\tboth_splice\tsplice\tratio\n"<<setprecision(15);
    for(auto &row:pairs){
        auto &[co,b,t,ctx,bases]=row.first;
        for(int j=0;j<2;j++){
            auto &v=row.second[j];if(!v.n)continue;
            within<<chrom<<'\t'<<(co?"allofus":"gnomad")<<'\t'<<b<<'\t'<<t<<'\t'<<ctx<<'\t'<<bases<<'\t'<<j<<'\t'<<v.n<<'\t'<<v.delta<<'\t'<<v.high<<'\t'<<v.both_splice<<'\t'<<v.splice<<'\t'<<v.ratio<<'\n';
        }
    }
    within.close();if(!within)throw runtime_error("Cannot write within-site cells");
    out.close();anc.close();if(!out||!anc)throw runtime_error("Rank-cell write failed");
}
}
